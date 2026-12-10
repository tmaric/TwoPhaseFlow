# WedgeLevitatorDynamicDrop case

This case is parameter-driven.  
Edit one file and regenerate all dependent inputs automatically.

## Files and roles

- `caseParams.sh`: single source of truth for drive, PML, and mesh controls.
  - includes `DROP_RADIUS` and `DROP_CENTER_Y` for initial drop size/vertical position (`setAlphaField`).
- `prepareCase`: renders templates using values from `caseParams.sh`.
- `constant/transportProperties.in`: template for `constant/transportProperties`.
- `0.orig/Pim.in`: template for `0.orig/Pim`.
- `Allrun`: full workflow with decomposed MPI run.

## Acoustic coupling and flow boundaries

- `system/fvSchemes`, `acousticInterface`: interface faces carry the flux of
  the PLIC transmission conditions (`flux plicTransmission`, see
  `src/acousticInterface/README.md`). Where the liquid touches a wall or the
  PML, or a fit fails, a face keeps the legacy flux (`fallback legacy`); the
  solver log counts these faces as `legacyFaces` and `boundaryFaces`.
- `constant/transportProperties.in`, `acousticForce`: the radiation force acts
  as a normal traction on the reconstructed interface
  (`model interfaceTraction`).
- `acousticForce`, `netForce momentumFlux`: the net radiation force on the
  drop is the flux of the mean acoustic momentum through `netForceBox`
  (`NET_FORCE_BOX_MIN`, `NET_FORCE_BOX_MAX` in `caseParams.sh`). The box must
  contain the whole drop during the run and lie in cells of one size; with
  `CFMESH_INTERFACE_REFINEMENT=1` set `CFMESH_INTERFACE_BOX_SCALE=2.5` or
  move the box inside the refinement box.
- `surfaceForces`, `zeroNetForce true`: removes the spurious net
  surface-tension force of the drop.
- `system/fvSolution`, `PIMPLE ddtCorrCoeff 0`: switches off the ddtCorr flux
  correction, which damps the bounce and the shape oscillations of the drop.
- `openAir` holds `p_rgh` fixed and lets only air enter (`alpha.water`
  `inletOutlet`). The transducer and reflector walls carry no flux.
- Keep `CFMESH_MAX_CELL_SIZE` at or below a fifth of `DROP_RADIUS`; coarser
  meshes do not resolve the drop.

## Typical usage

1. Load environment (required):
   - `source ~/TwoPhaseFlow/scripts/bashrc`
   - `source ~/openfoam/etc/bashrc`
2. Edit parameters in:
   - `caseParams.sh`
3. Run full case:
   - `./Allrun`

`Allrun` already calls `./prepareCase`, so manual rendering is optional.
`Allrun` uses cfMesh and auto-builds the selected solver if needed.

## Contributor quick check (recommended)

Run these once before first case run:

```bash
source ~/TwoPhaseFlow/scripts/bashrc
source ~/openfoam/etc/bashrc
cd /home/minkowski/TwoPhaseFlow
wmake solver/interFALFlow
```

Then in this case directory:

```bash
./Allrun
```

## MPI run

`Allrun` always runs decomposed MPI:

```bash
./Allrun
```

Set the MPI rank count with `numberOfSubdomains` in
`system/decomposeParDict`.

Log file:
- `log.interFALFlow`
- Drop geometry tracking:
  - `postProcessing/dropGeometry/geometry.dat`
  - columns: `time`, `centerY`, `horizontalAxis`, `verticalAxis`, `xMax`, `yMin`, `yMax`, `weightedVolume`, `selectedCells`
  - plot script:
    - `python3 plotDropGeometry.py`
    - outputs `postProcessing/dropGeometry/dropGeometry.png` and `.pdf`

## Optional: render-only step

Use this when you want to inspect generated files without running the solver:

```bash
./prepareCase
```

This updates:
- `constant/transportProperties`
- `0.orig/Pim`
- `system/setAlphaFieldDict`

## Environment

Run with your OpenFOAM environment loaded:

```bash
source ~/TwoPhaseFlow/scripts/bashrc
source ~/openfoam/etc/bashrc
```

Then execute:

```bash
cd /home/minkowski/TwoPhaseFlow/run/acousticTests/FrequencyDomainTests/Andrade2019/WedgeLevitatorDynamicDrop
./Allrun
```
