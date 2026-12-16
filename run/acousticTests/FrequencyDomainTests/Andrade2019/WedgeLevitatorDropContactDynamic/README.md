# WedgeLevitatorDropContactDynamic case

A 1 mm water drop attached to the reflector of the Andrade 2019 levitator,
deformed by a weak acoustic field without lifting off. The case has two
parts: the levitator run (`Allrun`) and an exact verification of the static
deformation in an idealised setting (`mirror_sphere.py`).

## Levitator run

The workflow is that of `../WedgeLevitatorDynamicDrop` (cfMesh, interface
traction, PLIC transmission flux) with three changes in `caseParams.sh` and
`0.orig/alpha.water`:

- `DROP_CENTER_Y=0`: the initial sphere is centred on the reflector plane,
  which gives a hemisphere attached to `reflector1`;
- `PISTON_U=0.2`: a weak field (the dynamic-drop case levitates the drop with
  1 m/s; the radiation force scales with `PISTON_U^2`);
- `reflector1` uses `dynamicAlphaContactAngle` with `theta0 90`,
  `thetaA 110`, `thetaR 70` and `uTheta 0.01`.

```bash
source ~/openfoam/etc/bashrc
source ~/TwoPhaseFlow/scripts/bashrc
./Allrun
```

`Allrun` renders the inputs from `caseParams.sh` (`prepareCase`), builds the
cfMesh mesh and runs `interFALFlow` decomposed (`numberOfSubdomains` in
`system/decomposeParDict`). `END_TIME` and `WRITE_INTERVAL` override the
control dictionary. The drop geometry is written to
`postProcessing/dropGeometry/geometry.dat` (`plotDropGeometry.py`).

## Exact verification of the static deformation

`sessile_reference.py` gives the exact weak-field shape of a hemisphere on a
rigid reflector at a pressure antinode of a plane standing wave
`P0 cos(k y)`, without gravity and with a 90-degree contact angle. The
hemisphere and its mirror image then form a free sphere in a standing wave:

- the field is the fluid-sphere multipole series for the standing wave (even
  orders only), as in `../../penetrableSpherePML/sphere_reference.py`;
- the normal radiation traction `Prad` (`solver/interFALFlow/radiationTraction.H`)
  on the sphere is expanded in Legendre polynomials, `Prad_l`;
- the linearised Young-Laplace balance gives the surface
  `r = a (1 + sum eps_l P_l(cos theta))` with
  `eps_l = a Prad_l / ((l - 1)(l + 2) sigma)`, `l = 2, 4, ...`, and the change
  of the liquid moments `dM_l = 2 pi a^(l+3) eps_l / (2l + 1)`.

`python3 sessile_reference.py` runs its checks (interface conditions,
incident expansion, homogeneous limit, series truncation, mirror symmetry,
second-order Young-Laplace residual) and prints the reference for
`eps_2 = 0.02` (`P0` about 3.5 kPa).

`mirror_sphere.py` builds and runs the corresponding `interFALFlow` cases:
a one-degree wedge `r, y <= 4a` with uniform cells `h = a/N`, the hemisphere
on `reflector1` (`constantAlphaContactAngle 90`), `g = 0`, the exact total
pressure on the open boundaries and this case's `fvSchemes` and
`fvSolution`. Per `N` it runs a control without field and the amplitudes for
the requested `eps_2`, records the liquid moments every step and compares the
late-time mean change, minus the control, with `dM_l`. A viscous liquid
(`--nu-drop`, default `1e-4 m^2/s`) damps the shape oscillation excited by the
switch-on; the static shape does not depend on the viscosity.

```bash
python3 mirror_sphere.py --output <new directory> --sizes 10,20 --eps2 0.02,0.04
```

The time step must stay below the capillary limit
`sqrt((rhol + rhog) h^3/(2 pi sigma))`. The default `--max-delta-t 1e-5` does
so for `N = 10` and `20`; use `--max-delta-t 5e-6` for `N = 40`.

Results go to `<output>/results.json` (`ratio` = measured over exact `dM_l`)
with the settings, binary and script hashes in `settings.json`.
