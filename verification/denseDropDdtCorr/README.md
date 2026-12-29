# Dense droplet in ambient gas with and without ddtCorr

Does the transient face-flux correction affect deformation of the moving
drop when mass and momentum use Euler and donor upwind? The first comparison
uses the coarsest grid from [Liu et al. (2024), §4.2 and Table 2](https://doi.org/10.1016/j.compfluid.2024.106375).
Compare on and off **within** each solver. This test cannot attribute the
reported LUST failures to this term or establish a convergence order.

## Fixed inputs

* Start with TwoPhaseFlow `6461266aa379d85e42efd8edb3393fa6fd923ad1`.
  The archived `run/rhoVoF/translatingDropletInQuiescentFluid3D` notebook
  selects `NewU-templateCase`. The two launchers use `interFlow` for the
  cyclic-corrected interIsoFoam comparison and `interIsoRhoFoam -tScheme Euler`
  for auxiliary density transport. Both run serially.
* The archived mesh is periodic, 1 × 1 × 2 m, 32 × 32 × 64 cells. Section 4.2
  describes a unit cube. Retain the executable setup, so the drop travels
  1 m without crossing a periodic boundary. Check this discrepancy before
  claiming an exact reproduction of the published numbers.
* Radius 0.150001 m, center (0.500007, 0.500007, 0.500007) m, densities
  10⁶ and 1 kg/m³, zero viscosity, gravity and surface tension. Use the
  archived order of setAlphaField, setFields and setExprFields. The
  initial 10 m/s velocity along z extends into a shell of thickness
  sqrt(3)/32 m outside the sphere. The remainder is at rest.
* The parameter files and notebook specify Co = 0.1. With 32 cells per
  metre the fixed step is 0.0003125 s, giving 320 steps to 0.1 s. Retain
  plicRDF, three outer and five pressure correctors and the 0.002 s write
  interval. The first run uses Euler and Gauss upwind for both solvers.
* Use OpenFOAM v2512 with double precision and 32-bit labels. This is a
  toolchain change from the original study. The pinned revision omits
  `solver/interIsoRhoFoam/processorBC.H`. Recover just this header from
  `aa52a1dad05db5c642e0e8fb2f32a6626ce7c208`. The exchange it implements
  is guarded by `Pstream::parRun()` and inactive in these serial runs.

The study builds in scratch from Git objects. The source in the checkout
and the detached reference remain untouched. Each solver has one binary.
By default it uses the original face predictor. With `-noDdtCorr` it
omits only the MRF-filtered transient correction to `phiHbyA`. Keep the
pressure equation, pressure flux subtraction, velocity correction, density
and VOF updates unchanged. One initialized input tree is copied four times.
Replace the original coded output and visualization objects with a read-only
observer at initialization and after each step. No extra reconstruction is
called. The logged PLIC area samples the solver's cached polygons, as in
`FObubbleProcessing`, and can lag the written alpha field.

## Reproduce

Run from the root of a full clone of `tmaric/TwoPhaseFlow` on
`development`. Keep separate clones on the workstation and Lichtenberg,
each named `TwoPhaseFlow-density-ratio`. Record the exact study revision.
The following preparation checks do not advance the flow.

```bash
cd verification/denseDropDdtCorr
python3 -B -m unittest -v test_study
# On Lichtenberg, check the module names in environment.sh and the allocation.
squeue -u "$USER" -o "%.16i %.9T %.36j %Z"
sacctmgr -nP show assoc where user="$USER" format=Account
bash stage.sh drop32-01
cd "/work/scratch/$USER/TwoPhaseFlow-density-ratio/drop32-01"
cat revision environment cases.tsv
bash study/submit.sh plan
```

Staging requires a clean checkout and a new campaign directory. It compiles
only the libraries and solvers used here, verifies linkage, initializes the
mesh and freezes input, executable and script checksums. The plan follows
the original Slurm launchers using one four-task array with serial jobs.
Each task requests one CPU, 3600 MiB and 24 hours. Confirm the account on
the target system. Set `SLURM_ACCOUNT` for both plan and submission if the
paper's original allocation is no longer applicable.

The following command **submits all four cases**. Check prior campaigns
first. Do not retry an unresolved intent. Inspect `submit.response`,
`submit.stderr`, the queue and accounting before deciding how to resume.

```bash
bash study/submit.sh submit
squeue -j "$(cat job.id)"
```

After the array finishes, review existing files only.

```bash
sacct -X -n -P -j "$(cat job.id)" \
  -o JobID,State,ExitCode,ElapsedRaw,AllocCPUS,CPUTimeRAW,NodeList,Account > accounting.psv
python3 -B study/review.py . > summary.tsv
cat summary.tsv
```

Check one successful allocation row for each of the four array tasks and
divide their summed CPUTimeRAW by 3600 for allocated CPU-hours. Count failed
attempts separately. Preserve the campaign including the native logs, initial
fields, binaries, revision, environment, manifests, per-step metrics, final
fields and accounting before scratch expires.

## Interpretation

Require zero native and scheduler exit codes, the expected switch in the
log, all time samples, finite values and matching initial states. Inspect
alpha outside [−10⁻⁸, 1+10⁻⁸], mass or momentum drift, speed growth and
early termination before drawing conclusions. A failed launch supplies no
physical evidence. A numerical failure needs its last valid time and log.

Report signed relative changes in liquid volume, total mass and magnitude
of total momentum. Report absolute PLIC area change in m² relative to both
the true initial sample and the first completed step used by the notebook.
Table 2 gives 0.003062 m² for each N = 32 Euler/upwind baseline, with the
mass and momentum errors printed as zero. Check the on cases against this
reference and document any discrepancy before interpreting the off cases.

At 0.1 s the exact translation is 32 cells along z. Compare to the shifted
initial discrete alpha, integrating the absolute difference over volume
(m³) and dividing by initial liquid volume for the dimensionless error.
Report absolute z displacement error in metres. A lower normalized error
and lower centroid error with the switch off, without loss of conservation
or boundedness, support reduced deformation on this grid. Mixed outcomes
or unchanged errors do not establish that conclusion. No independent
replicates or discretization uncertainty estimates are available here.

## Repeat the auxiliary solver with a shared flux

The default `paper` mode above still stages all four archived cases. To test
the effect of removing the face-area overwrite, run the following from the
study directory on Lichtenberg, with a new campaign name.

```bash
bash stage.sh drop32-shared-01 shared-flux
cd "/work/scratch/$USER/TwoPhaseFlow-density-ratio/drop32-shared-01"
cat revision mode cases.tsv
bash study/submit.sh plan
```

This mode stages only the two interIsoRhoFoam runs. It overlays the current
solver main and computeRhof.H on the pinned sources. Keep the extra PLIC
reconstruction in both versions. The auxiliary equation and momentum now
use the mass flux returned by getRhoPhi for the actual advection step.
The only difference between the two new runs is the ddtCorr switch.

Before submitting, compare all `initial/` hashes with the original campaign.
Use the same guarded submission and accounting procedure as above with two
array tasks. The option `-monitorRhoConsistency` logs the maximum absolute
cell difference between transported density and alpha*rho1+(1-alpha)*rho2
in kg/m³, plus the minimum and maximum transported density. It samples the
field passed to the momentum equation, before the end-of-step reset.
The review script requires all 320 x 3 samples in order. Check extrema and
negative iterations before interpreting the final reset-based diagnostics.

## Grid refinement at nominal Co = 0.1

The optional third argument selects N (32 by default, 48 or 64). The
fourth argument names a frozen shared-flux build in the same scratch
directory. For example, after checking the N=32 campaign, stage each pair
from the study directory and inspect the printed plans before submission.

```bash
bash stage.sh drop64-shared-01 shared-flux 64 drop32-shared-01
bash stage.sh drop48-shared-01 shared-flux 48 drop32-shared-01
```

Staging verifies the archived checksums, solver sources, diagnostics and
OpenFOAM libraries before copying the binaries. Each grid has 2 N^3 cells.
Use the frozen `python3 -B study/review.py .` inside each campaign so that
the time and sample checks use its own `study/resolution`. At 0.1 s expect
10 N steps and 30 N pre-reset density samples per case. Compare each final
PLIC area with that grid's own initial area. Keep the first recorded time
step as a separate reference when comparing with the archived notebook.
