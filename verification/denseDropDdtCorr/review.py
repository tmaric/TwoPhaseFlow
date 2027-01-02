"""Review existing evidence only. No path in this file can launch a solver."""
import csv
import hashlib
import math
from pathlib import Path
import sys
from prepare import N, DT, STEPS, OUTER, INNER, PIMPLE, with_correctors

# Measured once on the frozen NewU template with setAlphaField v2512.
INITIAL_VOLUME = {32: 0.01377942046692934, 48: 0.01397343424218111, 64: 0.01404666472617781,
                  96: 0.01409656652187502, 128: 0.01411443177921637}


def require(test, reason):
    if not test:
        raise ValueError(reason)


def verify(root, name):
    lines = (root/name).read_text().splitlines()
    require(bool(lines), "empty checksum file")
    for line in lines:
        digest, filename = line.split("  ", 1)
        require(hashlib.sha256((root/filename).read_bytes()).hexdigest() == digest,
                f"checksum mismatch for {filename}")


def measure(path):
    with path.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    require(len(rows) == STEPS+1, f"found {len(rows)} samples, expected {STEPS+1}")
    data = []
    for i, row in enumerate(rows):
        point = {k: float(v) for k, v in row.items() if k != "L1end" or i == STEPS}
        require(all(math.isfinite(x) for x in point.values()), f"nonfinite sample {i}")
        require(abs(point["time"] - i*DT) < 1e-10, f"unexpected time at step {i}")
        require(point["volume"] > 0 and point["area"] > 0 and point["mass"] > 0,
                f"invalid drop at step {i}")
        point["p"] = math.sqrt(sum(point[k]**2 for k in ("px", "py", "pz")))
        data.append(point)
    start, first, last = data[0], data[1], data[-1]
    require(start["p"] > 0 and abs(start["volume"] - INITIAL_VOLUME[N]) < 1e-8,
            "unexpected initial state")
    require(last["L1end"] >= 0, "missing final alpha error")
    # The paper notebook normalizes with the first output sample. Report it
    # separately from drift relative to the actual initial state.
    return start, {
        "massRel": (last["mass"]-start["mass"])/start["mass"],
        "volumeRel": (last["volume"]-start["volume"])/start["volume"],
        "momentumRel": (last["p"]-start["p"])/start["p"],
        "areaDelta0_m2": abs(last["area"]-start["area"]),
        "areaDeltaFirst_m2": abs(last["area"]-first["area"]),
        "L1_m3": last["L1end"],
        "L1_over_V0": last["L1end"]/start["volume"],
        "absZDrift_m": abs(last["z"]-start["z"]-1.0),
        "peakSpeed_m_per_s": max(r["maxSpeed"] for r in data),
        "minAlpha": min(r["minAlpha"] for r in data),
        "maxAlpha": max(r["maxAlpha"] for r in data),
    }


def consistency(log, passes=OUTER):
    """Check all requested outer iterations of each Euler step before the reset."""
    rows = []
    for line in log:
        if not line.startswith("rhoConsistency "):
            continue
        fields = dict(pair.split("=", 1) for pair in line.split()[1:])
        step, outer = int(fields["step"]), int(fields["outer"])
        require((step, outer) == (len(rows)//passes+1, len(rows)%passes+1),
                f"unexpected density sample at step {step}, outer {outer}")
        error, low, high = (float(fields[k]) for k in ("maxAbs", "minRho", "maxRho"))
        require(all(math.isfinite(x) for x in (error, low, high)) and error >= 0 and low <= high,
                f"invalid density sample at step {step}, outer {outer}")
        rows.append((step, outer, error, low, high))
    require(len(rows) == passes*STEPS, f"found {len(rows)} density samples, expected {passes*STEPS}")
    return rows


def pressure_counts(log, outer=OUTER, inner=INNER):
    """Verify each pressure block and total PCG work, excluding startup pcorr."""
    blocks = []
    for line in log:
        if line.startswith("rhoConsistency "):
            blocks.append([])
        elif "Solving for p_rgh," in line:
            require(blocks and line.startswith("DICPCG:"), "unexpected pressure solver")
            blocks[-1].append(int(line.rsplit("No Iterations ", 1)[1]))
    require(len(blocks) == outer*STEPS and all(len(b) == inner for b in blocks),
            "incorrect pressure corrector count")
    return len(blocks)*inner, sum(map(sum, blocks))


def review(root):
    verify(root, "manifest.sha256")
    verify(root, "frozen.sha256")
    shared = (root/"mode").exists() and (root/"mode").read_text().strip() == "shared-flux"
    if PIMPLE != "3x5":
        expected = with_correctors((root/"study/fvSolution.3x5").read_text(), PIMPLE)
        require((root/"initial/system/fvSolution").read_text() == expected, "PIMPLE mismatch")
    pairs = {}
    failed = False
    for line in (root/"cases.tsv").read_text().splitlines():
        solver, state = line.split()
        case = root/f"{solver}-{state}"
        try:
            require(case.exists(), "not started")
            require((case/"native.exit").is_file(), "in progress or interrupted")
            require((case/"native.exit").read_text().strip() == "0", "solver/launcher failed")
            verify(case, "result.sha256")
            log = (case/"log.solver").read_text().splitlines()
            require(f"denseDrop ddtCorr={state}" in log, "wrong or missing switch")
            require("End" in log, "missing solver termination record")
            if N in (96,128):
                ranks = {96:32, 128:64}[N]
                require(f"denseDrop grid={N} ranks={ranks}" in log, "wrong parallel decomposition")
                require((case/"0.1/alpha.water").is_file(), "missing reconstructed final field")
            initial, metrics = measure(case/"metrics.tsv")
            if shared:
                samples = consistency(log)
                if PIMPLE != "3x5":
                    metrics["pressureSolves"], metrics["pcgIterations"] = pressure_counts(log)
                metrics.update(
                    rhoMaxAbs=max(row[2] for row in samples),
                    rhoMin=min(row[3] for row in samples),
                    rhoMax=max(row[4] for row in samples),
                    negativeIterations=sum(row[3] < 0 for row in samples),
                )
            pairs.setdefault(solver, {})[state] = (initial, metrics)
            if len(pairs) == 1 and len(pairs[solver]) == 1:
                print("case", *metrics, sep="\t")
            print(case.name, *(f"{v:.10g}" for v in metrics.values()), sep="\t")
            if metrics["minAlpha"] < -1e-8 or metrics["maxAlpha"] > 1+1e-8:
                print(case.name, "alpha outside tolerance, inspect before interpretation", file=sys.stderr)
                failed = True
        except (OSError, ValueError, TypeError, KeyError, ArithmeticError) as err:
            print(case.name, err, file=sys.stderr)
            failed = True
    for solver, pair in pairs.items():
        if set(pair) != {"on", "off"}:
            failed = True
            continue
        if pair["on"][0] != pair["off"][0]:
            print(solver, "initial states differ", file=sys.stderr)
            failed = True
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(review(Path(sys.argv[1])))
