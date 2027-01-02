"""Materialize the pinned solver and NewU case without modifying either checkout."""
from pathlib import Path
import os
import re
import shutil
import subprocess as sp
import sys

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
PAPER = "6461266aa379d85e42efd8edb3393fa6fd923ad1"
FIX = "aa52a1dad05db5c642e0e8fb2f32a6626ce7c208"
CASE = "run/rhoVoF/translatingDropletInQuiescentFluid3D"
SOLVERS = {"interFlow": "interFlow.C", "interIsoRhoFoam": "interIsoRhoFoam.cpp"}
# Staging writes this file into the frozen study before any case setup.
RESOLUTION = HERE/"resolution"
N = int(RESOLUTION.read_text()) if RESOLUTION.is_file() else 32
if N not in (32, 48, 64, 96, 128):
    raise ValueError(f"unsupported resolution {N}")
MPI_GRID = {96: (4,4,2), 128: (4,4,4)}
STEPS = 10*N
DT = 0.1/STEPS
SCHEME = "upwind"
PIMPLE_FILE = HERE/"pimple"
PIMPLE = PIMPLE_FILE.read_text().strip() if PIMPLE_FILE.is_file() else "3x5"
if PIMPLE not in ("3x5", "2x2", "3x2") or (PIMPLE != "3x5" and N != 64):
    raise ValueError(f"unsupported N={N}, PIMPLE={PIMPLE}")
OUTER, INNER = map(int, PIMPLE.split("x"))


def with_correctors(text, setting):
    """Change only the active 3x5 counts in the frozen N64 dictionary."""
    if setting not in ("2x2", "3x2"):
        raise ValueError(setting)
    for key, old, new in zip(("nOuterCorrectors", "nCorrectors"), "35", setting.split("x")):
        pattern = rf"(?m)^(\s*{key}\s+){old}(\s*;)"
        text, count = re.subn(pattern, lambda m: m[1]+new+m[2], text)
        if count != 1:
            raise ValueError(f"expected exactly one {key} {old}")
    return text


def git(*args):
    return sp.check_output(["git", "-C", REPO, *args])


def once(file, old, new):
    data = file.read_text()
    if data.count(old) != 1:
        raise ValueError(f"{file}: expected one occurrence of {old!r}")
    file.write_text(data.replace(old, new))


def parallel_projection(folder):
    # v2512 CorrectPhi imposes a reference at cell 0 on every rank.
    # Preserve the serial single gauge in the static-mesh startup projection.
    impl = Path(os.environ["WM_PROJECT_DIR"])/"src/finiteVolume/cfdTools/general/CorrectPhi/CorrectPhi.C"
    source = impl.read_text()
    body = source.split("template<class RAUfType, class DivUType>", 1)[1]
    body = body.split("template<class RAUfType, class DivRhoUType>", 1)[0].strip()
    if body.count("pcorrEqn.setReference(0, 0);") != 1 or not body.endswith("}"):
        raise ValueError("unexpected OpenFOAM CorrectPhi implementation")
    body = body.replace("void Foam::CorrectPhi", "void denseDropProject")
    body = body.replace("pcorrEqn.setReference(0, 0);",
                        "pcorrEqn.setReference(Pstream::master() ? 0 : -1, 0);")
    banner = source[:source.index('#include')]
    (folder/"denseDropProject.H").write_text(
        banner+"namespace Foam {\ntemplate<class RAUfType, class DivUType>\n"+body+"\n}\n")
    once(folder/"interIsoRhoFoam.cpp", '#include "CorrectPhi.H"',
         '#include "CorrectPhi.H"\n#include "denseDropProject.H"')
    once(folder/"initCorrectPhi.H", '#include "correctPhi.H"', (folder/"correctPhi.H").read_text())
    once(folder/"initCorrectPhi.H", 'CorrectPhi\n(', 'denseDropProject\n(')
    once(folder/"initCorrectPhi.H", 'CorrectPhi\n    (', 'denseDropProject\n    (')


def sources(root, shared=False, parallel=False):
    root.mkdir()
    with sp.Popen(["git", "-C", REPO, "archive", PAPER, "src/VoF",
                   "src/surfaceForces", *["solver/"+s for s in SOLVERS]],
                  stdout=sp.PIPE) as archive:
        sp.run(["tar", "-xf", "-", "-C", root], stdin=archive.stdout, check=True)
        if archive.wait():
            raise RuntimeError("git archive failed")
    header = "solver/interIsoRhoFoam/processorBC.H"
    (root/header).write_bytes(git("show", FIX+":"+header))
    if shared:
        # Keep the original VoF library and all other paper sources pinned.
        for filename in ("computeRhof.H", "interIsoRhoFoam.cpp"):
            path = Path("solver/interIsoRhoFoam") / filename
            shutil.copyfile(REPO/path, root/path)
    if parallel:
        parallel_projection(root/"solver/interIsoRhoFoam")
    for solver, name in SOLVERS.items():
        folder = root/"solver"/solver
        main = folder/name
        shutil.copyfile(HERE/("parallelMetrics.H" if parallel else "metrics.H"), folder/"denseDropMetrics.H")
        once(main, '#include "postProcess.H"',
             'argList::addBoolOption("noDdtCorr", "Omit the transient face flux correction");\n'
             '    #include "postProcess.H"')
        once(main, "while (runTime.run())",
             'const bool useDdtCorr = !args.found("noDdtCorr");\n'
             '    Info << "denseDrop ddtCorr=" << (useDdtCorr ? "on" : "off") << endl;\n'
             '    #include "denseDropMetrics.H"\n    while (runTime.run())')
        once(main, "runTime.write();", "runTime.write();\n        observe();")
        term = ("fvc::flux(HbyA)\n"
                "      + MRF.zeroFilter(fvc::interpolate(rho*rAU())*fvc::ddtCorr(U, phi, Uf))")
        once(folder/"pEqn.H", term, "useDdtCorr\n      ? "+term+"\n      : fvc::flux(HbyA)")


def materialize(root, n=N):
    if n not in (32, 48, 64, 96, 128):
        raise ValueError(f"unsupported resolution {n}")
    root.mkdir()
    dt = 0.1/(10*n)
    values = dict(resolution=n, end_time="0.1", delta_t=1/(10*n), CFL_num="0.1",
                  write_interval="0.002", fluxSchemes=SCHEME, timeSchemes="Euler",
                  x_centre="0.500007", y_centre="0.500007", z_centre="0.500007",
                  radius="0.150001", x_velocity=0, y_velocity=0, z_velocity=10,
                  rho_droplet="1e6", rho_ambient="1.0", nu_droplet="0.0",
                  nu_ambient="0.0", surface_tension_coefficient="0.0")
    files = ("0.org/U 0.org/alpha.water 0.org/p_rgh constant/g constant/turbulenceProperties "
             "constant/transportProperties.template system/blockMeshDict.template "
             "system/controlDict.template system/fvSchemes.template system/fvSolution "
             "system/setAlphaFieldDict.template system/setFieldsDict.template "
             "system/setExprFieldsDict.template")
    for f in files.split():
        text = git("show", f"{PAPER}:{CASE}/NewU-templateCase/{f}").decode()
        out = root/f.replace("0.org/", "0/").replace(".template", "")
        out.parent.mkdir(exist_ok=True)
        if out.name == "controlDict":
            # Use in-solver observers in place of coded and visualization objects.
            text = text.split("// --- Function objects")[0]
            text, count = re.subn(r'deltaT\s+#calc\s+"[^"]+";', f"deltaT {dt};", text)
            if count != 1:
                raise ValueError("unexpected controlDict")
        if out.name == "blockMeshDict":
            text = re.sub(r'#calc "int\(@!resolution!@\*([12])\)"',
                          lambda m: str(n*int(m[1])), text)
        if out.name == "fvSolution":
            text = re.sub(r"/\*\s*PIMPLE\b.*?\*/", "", text, flags=re.S)
        text = re.sub(r"@!(\w+)!@", lambda m: str(values[m[1]]), text)
        if "@!" in text or (out.name == "controlDict" and '#include "FO' in text):
            raise ValueError(f"unresolved entry in {f}")
        out.write_text(text)
    if n in MPI_GRID:
        a, b, c = MPI_GRID[n]
        (root/"system/decomposeParDict").write_text(
            "FoamFile\n{\n    version 2.0;\n    format ascii;\n"
            "    class dictionary;\n    object decomposeParDict;\n}\n"
            f"numberOfSubdomains {a*b*c};\nmethod simple;\n"
            f"simpleCoeffs {{ n ({a} {b} {c}); delta 0; }}\n"
        )


if __name__ == "__main__":
    action, path, *args = sys.argv[1:]
    if args and (len(args) != 1 or action != "case"):
        sys.exit("Only case preparation accepts a resolution")
    if action == "case":
        materialize(Path(path), int(args[0]) if args else N)
    elif action in ("paper", "sources", "shared-flux", "shared-mpi"):
        sources(Path(path), shared=action in ("shared-flux", "shared-mpi"), parallel=action == "shared-mpi")
    else:
        sys.exit("Unknown preparation mode")
