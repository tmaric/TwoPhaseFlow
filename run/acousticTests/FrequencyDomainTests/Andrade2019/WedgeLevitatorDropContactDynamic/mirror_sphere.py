#!/usr/bin/env python3
"""Exact verification of the weak-field sessile drop (sessile_reference.py).

A liquid hemisphere of radius a = 1 mm sits on the rigid reflector y = 0 of a
one-degree wedge, r <= 4a, 0 <= y <= 4a, with uniform cells h = a/N (axis at
r = 1e-5 m as in caseParams.sh). Gravity is off, the contact angle is a
constant 90 degrees, and the exact total pressure of the mirrored sphere in
the standing wave P0 cos(k y) is imposed on the open boundaries (outer, top),
so the hemisphere sees the field of the exact solution. interFALFlow runs
with this case's fvSchemes and fvSolution.

For each N the study runs P0 = 0 (control: the drift of the discrete
hemisphere) and the amplitudes giving the requested eps_2. A coded function
object writes the liquid moments M_l = int alpha r^l P_l dV (l = 2, 4, 6;
solid harmonics, wedge sums x 360) every step. The static deformation is the
mean of M_l(t) - M_l(0) over the last 40 % of the run minus that of the
control, compared with dM_l of sessile_reference.py.

The static shape does not depend on the liquid viscosity; a viscous liquid
(--nu-drop, default 1e-4 m^2/s) lets the shape oscillation excited by the
switch-on decay within the run. Runs the binaries found in PATH.
"""
import argparse, hashlib, json, math, os, re, shutil, subprocess, time
from pathlib import Path
import numpy as np
import sessile_reference as ref

HERE = Path(__file__).resolve().parent
A = ref.A
X0 = 1e-5                     # axis radius (caseParams.sh AXIS_RADIUS)
EXTENT = 4*A                  # r and y extent of the domain
THETA = math.radians(0.5)
WEDGE = 360.0                 # wedge sums -> full axisymmetric integrals


def header(name, kind="dictionary"):
    return f"FoamFile {{ version 2.0; format ascii; class {kind}; object {name}; }}\n"


def values(x):
    return "nonuniform List<scalar>\n" + str(len(x)) + "\n(\n" + \
        "\n".join(f"{v:.17g}" for v in x) + "\n)"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(argv, case, log):
    with (case/log).open("w") as f:
        r = subprocess.run(list(map(str, argv)), cwd=case, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode:
        raise RuntimeError(f"Exit {r.returncode}: {case/log}")


def patch_centres(case):
    """Type and face centres of every boundary patch."""
    root = case/"constant/polyMesh"
    def body(name):
        t = (root/name).read_text()
        return re.search(r"\n\s*(\d+)\s*\n\s*\(\s*\n(.*?)\n\s*\)\s*\n", t, re.S)[2]
    pts = np.fromstring(body("points").replace("(", " ").replace(")", " "), sep=" ").reshape(-1, 3)
    faces = [np.fromstring(f, sep=" ", dtype=int) for f in re.findall(r"\d+\(([^)]+)\)", body("faces"))]
    out = {}
    for name, raw in re.findall(r"(\w+)\s*\{([^{}]*)\}", (root/"boundary").read_text()):
        if "nFaces" in raw:
            n = int(re.search(r"nFaces\s+(\d+)", raw)[1])
            st = int(re.search(r"startFace\s+(\d+)", raw)[1])
            typ = re.search(r"type\s+(\w+)", raw)[1]
            out[name] = (typ, np.array([pts[faces[i]].mean(axis=0)
                                        for i in range(st, st + n)]).reshape(-1, 3))
    return out


MOMENTS_FO = r"""
    // Every step: liquid volume, moments M_l = sum(alpha V r^l P_l) for
    // l = 2, 4, 6 (solid harmonics about the origin on the reflector, axis
    // y) and max |U|. Coded, because libfieldFunctionObjects loads the VoF
    // tables a second time and the solver then aborts at exit.
    liquidMoments
    {
        type            coded;
        libs            ("libutilityFunctionObjects.so");
        name            liquidMoments;
        writeControl    timeStep;
        writeInterval   1;
        codeInclude
        #{
            #include "PstreamReduceOps.H"
        #};
        codeWrite
        #{
            const volScalarField& alpha =
                mesh().lookupObject<volScalarField>("alpha.water");
            const volVectorField& U = mesh().lookupObject<volVectorField>("U");
            const scalarField& V = mesh().V();
            const vectorField& C = mesh().C();
            scalar Vl = 0, M2 = 0, M4 = 0, M6 = 0, Umax = 0;
            forAll(alpha, celli)
            {
                const scalar w = alpha[celli]*V[celli];
                const scalar y2 = sqr(C[celli].y());
                const scalar r2 = magSqr(C[celli]);
                Vl += w;
                M2 += w*(3*y2 - r2)/2;
                M4 += w*(35*sqr(y2) - 30*y2*r2 + 3*sqr(r2))/8;
                M6 += w*(231*pow3(y2) - 315*sqr(y2)*r2 + 105*y2*sqr(r2) - 5*pow3(r2))/16;
                Umax = max(Umax, mag(U[celli]));
            }
            reduce(Vl, sumOp<scalar>());
            reduce(M2, sumOp<scalar>());
            reduce(M4, sumOp<scalar>());
            reduce(M6, sumOp<scalar>());
            reduce(Umax, maxOp<scalar>());
            if (!Pstream::master())
            {
                return true;
            }
            const fileName dir
            (
                mesh().time().globalPath()/functionObject::outputPrefix/"liquidMoments"
            );
            mkDir(dir);
            const fileName file(dir/"moments.dat");
            if (!exists(file))
            {
                OFstream header(file);
                header << "# time\tVl\tM2\tM4\tM6\tUmax" << nl;
            }
            OFstream os(file, IOstreamOption(), IOstreamOption::APPEND);
            os.precision(15);
            os  << mesh().time().value() << tab << Vl << tab << M2 << tab << M4
                << tab << M6 << tab << Umax << nl;
        #};
    }
"""


def prepare(dest, n, P0, nu_drop, end_time, ranks, max_dt):
    for d in ("0", "constant", "system"):
        (dest/d).mkdir(parents=True)
    nr = ny = round(EXTENT/A*n)
    c, s_ = math.cos(THETA), math.sin(THETA)
    v = [(X0*c, 0, -X0*s_), (EXTENT*c, 0, -EXTENT*s_), (EXTENT*c, EXTENT, -EXTENT*s_),
         (X0*c, EXTENT, -X0*s_), (X0*c, 0, X0*s_), (EXTENT*c, 0, EXTENT*s_),
         (EXTENT*c, EXTENT, EXTENT*s_), (X0*c, EXTENT, X0*s_)]
    (dest/"system/blockMeshDict").write_text(header("blockMeshDict") + "scale 1;\nvertices (\n" +
        "\n".join("({:.17g} {:.17g} {:.17g})".format(*p) for p in v) +
        f"\n);\nblocks (hex (0 1 2 3 4 5 6 7) ({nr} {ny} 1) simpleGrading (1 1 1));\nedges ();\n" +
        """boundary (
 front { type wedge; faces ((0 3 2 1)); }
 back { type wedge; faces ((4 5 6 7)); }
 axis { type symmetryPlane; faces ((0 4 7 3)); }
 reflector1 { type wall; faces ((0 1 5 4)); }
 outer { type patch; faces ((1 2 6 5)); }
 top { type patch; faces ((3 7 6 2)); }
);
""")
    (dest/"system/controlDict").write_text(header("controlDict") + f"""
application interFALFlow;
libs ("libtwoPhaseProperties.so");
startFrom startTime; startTime 0; stopAt endTime; endTime {end_time:.17g};
deltaT 1e-6; writeControl adjustableRunTime; writeInterval {end_time/4:.17g};
purgeWrite 0; writeFormat ascii; writePrecision 12; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable no;
adjustTimeStep on; maxCo 0.2; maxAlphaCo 0.2; maxDeltaT {max_dt:.17g}; maxCapillaryNum 200;
functions
{{
{MOMENTS_FO}
}}
""")
    for f in ("fvSchemes", "fvSolution"):
        shutil.copy(HERE/"system"/f, dest/"system"/f)
    (dest/"system/decomposeParDict").write_text(header("decomposeParDict") +
        f"numberOfSubdomains {ranks};\nmethod scotch;\n")
    (dest/"system/setAlphaFieldDict").write_text(header("setAlphaFieldDict") +
        f"field alpha.water;\ntype ellipsoid;\neffectiveRadius {A:.17g};\n"
        f"horizontalLongAxis {A:.17g};\norigin (1e-8 0 1e-8);\n")
    w, k, _ = ref.wavenumbers()
    (dest/"constant/transportProperties").write_text(header("transportProperties") + f"""
phases (water air);
water {{ transportModel Newtonian; nu nu [0 2 -1 0 0 0 0] {nu_drop:.17g}; rho rho [1 -3 0 0 0 0 0] {ref.RHOL}; }}
air {{ transportModel Newtonian; nu nu [0 2 -1 0 0 0 0] 1.51e-5; rho rho [1 -3 0 0 0 0 0] {ref.RHOG}; }}
sigma sigma [1 0 -2 0 0 0 0] {ref.SIGMA};
surfaceForces
{{
    sigma {ref.SIGMA};
    surfaceTensionForceModel RDF;
    accelerationForceModel gravity;
    deltaFunctionModel alphaCSF;
}}
soundSpeed {ref.CG}; f {ref.F}; rhol {ref.RHOL}; rhog {ref.RHOG}; cg {ref.CG}; cl {ref.CL};
kg {1/(ref.RHOG*ref.CG**2):.17g}; kl {1/(ref.RHOL*ref.CL**2):.17g}; k {k:.17g};
// no PML: the exact total pressure is imposed on the open boundaries
L 1e-3; PMLType rectangle; PMLMax (100 100 100); PMLMin (-100 -100 -100);
sigmaMax 0; sigmaMaxVector (0 0 0); po 3;
acousticForce
{{
    model           interfaceTraction;
}}
""")
    (dest/"constant/g").write_text(header("g", "uniformDimensionedVectorField") +
        "dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n")
    (dest/"constant/turbulenceProperties").write_text(header("turbulenceProperties") +
        "simulationType laminar;\n")
    run(["blockMesh"], dest, "log.blockMesh")
    run(["checkMesh"], dest, "log.checkMesh")
    patches = patch_centres(dest)
    open_patches = ("outer", "top")
    scalar0 = "0"
    fields = {
        "alpha.water": ("volScalarField", "[0 0 0 0 0 0 0]", scalar0, {
            "reflector1": "type constantAlphaContactAngle; theta0 90; limit gradient; value uniform 0;",
            "open": "type inletOutlet; inletValue uniform 0; value uniform 0;"}),
        "U": ("volVectorField", "[0 1 -1 0 0 0 0]", "(0 0 0)", {
            "reflector1": "type noSlip;",
            "open": "type pressureInletOutletVelocity; value uniform (0 0 0);"}),
        "p_rgh": ("volScalarField", "[1 -1 -2 0 0 0 0]", scalar0, {
            "reflector1": "type fixedFluxPressure; value uniform 0;",
            "open": "type fixedValue; value uniform 0;"}),
        "pa": ("volScalarField", "[1 -1 -2 0 0 0 0]", scalar0, {
            "reflector1": "type zeroGradient;", "open": "type zeroGradient;"}),
        "Pre": ("volScalarField", "[1 -1 -2 0 0 0 0]", scalar0, {
            "reflector1": "type zeroGradient;", "open": "exact"}),
        "Pim": ("volScalarField", "[1 -1 -2 0 0 0 0]", scalar0, {
            "reflector1": "type zeroGradient;", "open": "exact"}),
        "sigma": ("volTensorField", "[0 0 -1 0 0 0 0]", "(0 0 0 0 0 0 0 0 0)", {
            "reflector1": "type calculated; value uniform (0 0 0 0 0 0 0 0 0);",
            "open": "type calculated; value uniform (0 0 0 0 0 0 0 0 0);"}),
    }
    for nm, (kind, dim, zero, bcs) in fields.items():
        body = header(nm, kind) + f"dimensions {dim};\ninternalField uniform {zero};\nboundaryField {{\n"
        for patch, (typ, centres) in patches.items():
            if typ in ("wedge", "symmetryPlane"):
                e = f"type {typ};"
            else:
                e = bcs["open" if patch in open_patches else patch]
                if e == "exact":
                    p = ref.pressure(centres, P0)
                    e = "type fixedValue; value " + values(p.real if nm == "Pre" else p.imag) + ";"
            body += f"{patch} {{ {e} }}\n"
        (dest/"0"/nm).write_text(body + "}\n")
    run(["setAlphaField"], dest, "log.setAlphaField")
    return dict(h=(EXTENT - X0)/nr, nr=nr, ny=ny, cells=nr*ny)


def solve(case, exe, ranks):
    t0 = time.monotonic()
    if ranks > 1:
        run(["decomposePar"], case, "log.decomposePar")
        run(["mpirun", "-np", ranks, exe, "-parallel"], case, "log.solver")
    else:
        run([exe], case, "log.solver")
    seconds = time.monotonic() - t0
    text = (case/"log.solver").read_text()
    if not re.search(r"^End$", text, re.M):
        raise RuntimeError("solver did not finish")
    if "FOAM FATAL" in text:
        raise RuntimeError("fatal error in log")
    return seconds


def moments(case, end_time):
    d = np.loadtxt(case/"postProcessing/liquidMoments/moments.dat", comments="#")
    _, i = np.unique(d[::-1, 0], return_index=True)
    d = d[::-1][i]
    t = d[:, 0]
    dM = {l: WEDGE*(d[:, j] - d[0, j]) for l, j in ((2, 2), (4, 3), (6, 4))}
    late = t >= 0.6*end_time
    return dict(t=t, dM=dM, late=late, volumeChange=float(abs(d[-1, 1]/d[0, 1] - 1)),
                Umax=float(d[late, 5].max()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--sizes", default="10,20", help="cells per radius N")
    ap.add_argument("--eps2", default="0.02,0.04", help="target eps_2 per run (0 control is added)")
    ap.add_argument("--nu-drop", type=float, default=1e-4)
    ap.add_argument("--end-time", type=float, default=0.04)
    ap.add_argument("--ranks", type=int, default=1)
    ap.add_argument("--max-delta-t", type=float, default=1e-5,
                    help="below sqrt((rhol + rhog) h^3/(2 pi sigma)), 5.9e-6 s at N = 40")
    args = ap.parse_args()
    out = args.output.resolve(); out.mkdir(parents=True, exist_ok=False)
    exe = Path(shutil.which("interFALFlow")).resolve()
    tools = {t: Path(shutil.which(t)).resolve() for t in ("setAlphaField", "blockMesh")}
    def git(*a):
        r = subprocess.run(["git", *a], cwd=HERE, capture_output=True, text=True)
        return r.stdout.strip() if r.returncode == 0 else None
    check = ref.self_check()
    targets = [0.0] + [float(e) for e in args.eps2.split(",")]
    amplitudes = {e: (ref.amplitude_for(e) if e > 0 else 0.0) for e in targets}
    (out/"settings.json").write_text(json.dumps(dict(
        vars(args), output=str(out), amplitudes=amplitudes, referenceCheck=check,
        solver=str(exe), sha256={"interFALFlow": sha(exe), **{t: sha(p) for t, p in tools.items()}},
        scripts={p.name: sha(p) for p in (HERE/"mirror_sphere.py", HERE/"sessile_reference.py",
                                          HERE/"system/fvSchemes", HERE/"system/fvSolution")},
        revision=git("rev-parse", "HEAD"), caseStatus=git("status", "--porcelain", "."),
        OpenFOAM=os.environ.get("WM_PROJECT_VERSION")), indent=2))
    results = []
    for n in map(int, args.sizes.split(",")):
        control = None
        for e in targets:
            case = out/f"N{n}-eps{e:g}"
            entry = dict(N=n, eps2Target=e, P0=amplitudes[e])
            try:
                entry.update(prepare(case, n, amplitudes[e], args.nu_drop, args.end_time, args.ranks,
                                     args.max_delta_t))
                entry["seconds"] = solve(case, exe, args.ranks)
                m = moments(case, args.end_time)
                entry.update(volumeChange=m["volumeChange"], UmaxLate=m["Umax"])
                mean = {l: float(m["dM"][l][m["late"]].mean()) for l in m["dM"]}
                spread = {l: float(m["dM"][l][m["late"]].std()) for l in m["dM"]}
                entry.update(dMmean=mean, dMstd=spread, completed=True)
                if e == 0:
                    control = mean
                elif control is not None:
                    d = ref.deformation(amplitudes[e])
                    meas = {l: mean[l] - control[l] for l in mean}
                    entry["measured_dM"] = meas
                    entry["reference_dM"] = {l: d["dM"][l] for l in meas}
                    entry["ratio"] = {l: meas[l]/d["dM"][l] for l in meas}
                    entry["controlOverSignal"] = {l: spread[l]/abs(d["dM"][l]) for l in meas}
            except Exception as ex:
                entry.update(completed=False, error=str(ex))
            results.append(entry); print(json.dumps(entry), flush=True)
            (out/"results.json").write_text(json.dumps(results, indent=2, allow_nan=False))
    failures = sum(not r["completed"] for r in results)
    print("MIRROR_SPHERE_COMPLETED", f"failures={failures}", flush=True)
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
