"""Preparation and bookkeeping checks. Never run flow solvers or sbatch."""
import csv
import os
from pathlib import Path
import subprocess as sp
import tempfile
import unittest

import prepare
from pin_rank import target_cpu
import review


class TestStudy(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_isolated_change(self):
        sources = self.root/"src"
        prepare.sources(sources)
        for solver in prepare.SOLVERS:
            f = f"solver/{solver}/pEqn.H"
            data = (sources/f).read_text()
            self.assertEqual(data.count("fvc::ddtCorr("), 1)
            restored = data.replace("useDdtCorr\n      ? ", "").replace(
                "\n      : fvc::flux(HbyA)", "")
            self.assertEqual(restored, prepare.git("show", prepare.PAPER+":"+f).decode())
        self.assertIn("Pstream::parRun()", (sources/"solver/interIsoRhoFoam/processorBC.H").read_text())

    def test_shared_flux(self):
        old, new = self.root/"old", self.root/"new"
        prepare.sources(old)
        prepare.sources(new, shared=True)
        changed = {f.relative_to(old).as_posix() for f in old.rglob("*")
                   if f.is_file() and f.read_bytes() != (new/f.relative_to(old)).read_bytes()}
        self.assertEqual(changed, {"solver/interIsoRhoFoam/computeRhof.H",
                                   "solver/interIsoRhoFoam/interIsoRhoFoam.cpp"})
        path = "solver/interIsoRhoFoam/computeRhof.H"
        self.assertEqual((old/path).read_text().replace("rhoPhi == rhof*phi;\n", ""),
                         (new/path).read_text())
        folder = new/"solver/interIsoRhoFoam"
        self.assertIn("rhoPhi = advector.getRhoPhi", (folder/"alphaEqn.H").read_text())
        main = (folder/"interIsoRhoFoam.cpp").read_text()
        self.assertLess(main.index("rhoEqn.solve();"), main.index("rhoConsistency step="))
        self.assertLess(main.index("rhoConsistency step="), main.index("// Reset the density"))

    def test_density_samples(self):
        log = [f"rhoConsistency step={i//3+1} outer={i%3+1} maxAbs=1e-9 minRho=1 maxRho=1e6"
               for i in range(3*prepare.STEPS)]
        self.assertEqual(review.consistency(log)[-1], (320, 3, 1e-9, 1, 1e6))
        for bad in (log[:-1], log[1:], [log[0]]+log, [log[0].replace('1e-9', 'nan')]+log[1:]):
            with self.assertRaises(ValueError):
                review.consistency(bad)

    def test_plan(self):
        cases = (prepare.HERE/"cases.tsv").read_text().splitlines(True)
        (self.root/"revision").write_text("0123456789\n")
        (self.root/"study").mkdir()
        (self.root/"study/resolution").write_text("64\n")
        for mode, subset, last in [("paper", cases, 3), ("shared-flux", cases[2:], 1),
                                   ("shared-flux", cases, None)]:
            (self.root/"mode").write_text(mode+"\n")
            (self.root/"cases.tsv").write_text("".join(subset))
            for filename in ("manifest.sha256", "frozen.sha256"):
                (self.root/filename).write_bytes(sp.check_output(
                    ["sha256sum", "revision", "mode", "cases.tsv"], cwd=self.root))
            result = sp.run(["bash", prepare.HERE/"submit.sh", "plan"], cwd=self.root,
                            capture_output=True, text=True)
            if last is None:
                self.assertNotEqual(result.returncode, 0)
            else:
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn(f"--array=0-{last} ", result.stdout)
                self.assertIn("--job-name=tpf-ddt64-01234567", result.stdout)
            self.assertFalse((self.root/"submit.intent").exists())

    def test_refinements(self):
        for n in (48, 64, 96, 128):
            case = self.root/str(n)
            prepare.materialize(case, n)
            self.assertIn(f"{n} {n} {2*n}", (case/"system/blockMeshDict").read_text())
            self.assertIn(f"deltaT {0.1/(10*n)};", (case/"system/controlDict").read_text())
            self.assertIn(f"sqrt(3)*1/{n}", (case/"system/setExprFieldsDict").read_text())
            if n>64:
                ranks = {96:32, 128:64}[n]
                decomp = (case/"system/decomposeParDict").read_text()
                self.assertIn(f"numberOfSubdomains {ranks};", decomp)
                self.assertIn("delta 0;", decomp)
        with self.assertRaises(ValueError):
            prepare.materialize(self.root/"invalid", 0)

    @unittest.skipUnless(os.environ.get("WM_PROJECT_DIR"), "requires OpenFOAM v2512")
    def test_projection(self):
        dst = self.root/"src"
        prepare.sources(dst, shared=True, parallel=True)
        folder = dst/"solver/interIsoRhoFoam"
        self.assertIn("pcorrEqn.setReference(Pstream::master() ? 0 : -1, 0);",
                      (folder/"denseDropProject.H").read_text())
        self.assertEqual((folder/"initCorrectPhi.H").read_text().count("denseDropProject"), 2)
        self.assertEqual((folder/"denseDropMetrics.H").read_bytes(),
                         (prepare.HERE/"parallelMetrics.H").read_bytes())
        self.assertEqual((folder/"alphaEqn.H").read_bytes(),
                         prepare.git("show", prepare.PAPER+":solver/interIsoRhoFoam/alphaEqn.H"))

    def test_parallel_plans(self):
        (self.root/"study").mkdir()
        (self.root/"revision").write_text("0123456789")
        (self.root/"mode").write_text("shared-flux")
        (self.root/"cases.tsv").write_text("interIsoRhoFoam\ton\ninterIsoRhoFoam\toff\n")
        for n,ranks,wall in [(96,32,"24:00:00"),(128,64,"2-00:00:00")]:
            (self.root/"study/resolution").write_text(str(n))
            for filename in ("manifest.sha256", "frozen.sha256"):
                (self.root/filename).write_bytes(sp.check_output(
                    ["sha256sum", "revision", "mode", "cases.tsv", "study/resolution"], cwd=self.root))
            plan = sp.check_output(["bash", prepare.HERE/"submit.sh", "plan"],
                                   cwd=self.root, text=True)
            for flag in ("--array=0-1", f"--ntasks={ranks}", f"--time={wall}", "--nodes=1"):
                self.assertIn(flag+" ", plan)
            self.assertFalse((self.root/"submit.intent").exists())

    def test_uneven_allocation(self):
        cpus = [94, 95, 119, 120, 121, 128, 129, 130]
        self.assertEqual([target_cpu(cpus, i, 8) for i in range(8)], cpus)
        for mask, rank in ((cpus[:-1], 0), (cpus[:-1]+[119], 1), (cpus, 8)):
            with self.assertRaises(ValueError):
                target_cpu(mask, rank, 8)

    def test_n64_correctors(self):
        path = self.root/"init"
        prepare.materialize(path, 64)
        original = (path/"system/fvSolution").read_text()
        for setting, count in (("2x2", 2), ("3x2", 3)):
            text = prepare.with_correctors(original, setting)
            self.assertEqual(text, original.replace("nCorrectors     5;", "nCorrectors     2;")
                .replace("nOuterCorrectors 3;", f"nOuterCorrectors {count};"))
            log = []
            for j in range(prepare.STEPS*count):
                log.append(f"rhoConsistency step={j//count+1} outer={j%count+1} maxAbs=0 minRho=1 maxRho=1e6")
                log.extend(["DICPCG:  Solving for p_rgh, No Iterations 17"]*2)
            self.assertEqual(len(review.consistency(log, count)), prepare.STEPS*count)
            self.assertEqual(review.pressure_counts(log, count, 2),
                             (prepare.STEPS*count*2, prepare.STEPS*count*34))
            with self.assertRaises(ValueError):
                review.pressure_counts(log[:-1], count, 2)
        for setting in ("3x5","2x1","4x2"):
            with self.assertRaises(ValueError):
                prepare.with_correctors(original, setting)

    def test_batch(self):
        pairs = (prepare.HERE/"cases.tsv").read_text().splitlines()
        self.assertEqual(pairs, [f"{s}\t{v}" for s in prepare.SOLVERS for v in ("on", "off")])
        case = self.root/"init"
        prepare.materialize(case)
        self.assertIn("32 32 64", (case/"system/blockMeshDict").read_text())
        self.assertIn("fluxSchemes upwind;", (case/"system/fvSchemes").read_text())
        self.assertIn("deltaT 0.0003125;", (case/"system/controlDict").read_text())
        self.assertIn("r0 + 2*deltaH", (case/"system/setExprFieldsDict").read_text())

    def test_saved_data(self):
        file = self.root/"metrics.tsv"
        with file.open("w") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow("time volume mass px py pz area z maxSpeed minAlpha maxAlpha L1end".split())
            for i in range(prepare.STEPS+1):
                t = i*prepare.DT
                writer.writerow([t, 0.01377942046692934, 123, 0, 0, 100, 1+t,
                                 0.5+10*t, 10, 0, 1, 0 if i == prepare.STEPS else "NA"])
        _, metrics = review.measure(file)
        self.assertEqual(metrics["absZDrift_m"], 0)
        self.assertEqual(metrics["momentumRel"], 0)
        self.assertAlmostEqual(metrics["areaDelta0_m2"], 0.1)
        self.assertAlmostEqual(metrics["areaDeltaFirst_m2"], 0.1-prepare.DT)
        original = file.read_text()
        for invalid in [original.rsplit("\n", 2)[0], original.replace("0.0\t", "nan\t", 1),
                        original.replace("0.0\t", "0.01\t", 1)]:
            file.write_text(invalid)
            with self.assertRaises(ValueError):
                review.measure(file)


if __name__ == "__main__":
    unittest.main()
