# partrac
**partrac** is a **par**ticle **trac**ker that can advect passive (possibly diffusive) particles in time-dependent velocity fields. On top of this, stretching of lines and sheets with automatic refinement/coarsening is possible, which implements the diffusive strip/sheet method (post-processing in the sibling repository `partractools`). It is written in C++. The Python tools for preparing input and plotting output are in [partractools](https://github.com/gautelinga/partractools).

## Input modes
* `structured/lbm/felbm`: Trilinear interpolation of cubically ordered velocity data, typically the output of the Lattice Boltzmann code [FELBM](https://bitbucket.org/ulbm/felbm/).
* `fenics`: Fenics/Dolfin HDF5 meshes and fields. Needs dolfin.
* `triangle/tet`: As `fenics`, faster, without dolfin.
* `trianglefreq/tetfreq`: As `triangle/tet`, a time series given as frequency components.
* `xdmftriangle/xdmftet`: P1 fields in XDMF files.
* `openfoam`: OpenFOAM cases, read in place, with `partrac_params.dat` in the case folder.
* `analytic`: Analytic input.

## Conversion from FELBM output
`python3 -m partractools.parse_xdmf FELBM_OUTPUT/output.xdmf` writes `timestamps.dat` next to `output.xdmf`, the input for **partrac**.

## Compilation
```
cmake -S . -B build
make -C build -j
```
The executables end up in `build/bin/`. Options:
* `-DPARTRAC_ENABLE_DOLFIN=OFF`: no `mode=fenics` (on by default).
* `-DPARTRAC_ENABLE_OPENFOAM=ON`: `mode=openfoam`, against an installed OpenFOAM.
* `-DCMAKE_BUILD_TYPE=Debug`: the default is `Release`.
* `-DPARTRAC_BUILD_<APP>=OFF`: leaves out `INTERPOL`, `FILAMENTS`, `WEIGHTED_WALKERS` or `SPATIAL`.
* `-DPARTRAC_SANITIZE=ON`, `-DPARTRAC_COVERAGE=ON`, `-DPARTRAC_BUILD_DOCS=ON`.

Tests:
```
ctest --test-dir build --output-on-failure
python3 -m pytest -q -n 8 -m "not slow" tests/   # the quick tier
```
`python3 -m pytest tests --mpi` (or `PARTRAC_MPI=1`) adds the multi-rank divfree tests.

## Running
Passive tracers example:
`./build/bin/partrac data_example/plane_poiseuille/expr_params.dat mode=analytic init_mode=uniform_x Nrw=100 Nrw_max=10000 ds_max=0.4 ds_min=0.1 Dm=0 dt=0.01 T=1.0 int_order=1 dump_intv=0.1 stat_intv=0.1`
This creates the folder `data_example/plane_poiseuille/RandomWalkers/Dm0..../` and puts the simulation data into it.

`num_threads` sets the OpenMP threads, which wait passively unless `OMP_WAIT_POLICY` is set.

### Restarting
Give the folder that holds `Checkpoints/`:
```
./build/bin/partrac data_example/plane_poiseuille/expr_params.dat restart_folder=data_example/plane_poiseuille/RandomWalkers/Dm0..../0 T=2.0
```

## Apps
| App                     | What it follows                                                           |
|-------------------------|---------------------------------------------------------------------------|
| `partrac`               | Points, strips and sheets, with refinement, coarsening and injection      |
| `tracers`               | A cloud of points                                                         |
| `tracervectors`         | Points carrying a material line element                                   |
| `tracertensors`         | Points carrying the deformation gradient                                  |
| `static_space_stepper`  | Points, strips and sheets marched in path length along steady streamlines |
| `tracervectors_spatial` | Line elements marched in path length                                      |
| `weighted_walkers`      | Diffusive walkers past an exit plane, resampled by weight                 |
| `filaments`             | Pairs of points and their stretching                                      |
| `interpol`              | Probes the fields at random points, or at points from a file (`points`)   |

The older names (`tracervectors_triangleRK4`, `filaments_felbmRK4`, ...) still run, as their app with the old choices fixed.

`interpol` probes `Nrw` random points in the fluid, or, with `points=<file.h5>`, the N x 3 dataset `points_dataset` there (`points` by default; a dump's `<t>/points` too, probed at `t0`). Its `interpolation.h5part` then holds a row a point in the file's order, with an `inside` column (1, or 0 and the fields NaN for a point outside the fluid or not finite) and an `id` column from an `id` dataset beside the points, if any.

`outside` says what becomes of a particle that cannot take its step: `ignore` leaves it, `mark` sets its c to 2, and the marching apps can `remove` it. `tracers` and `tracertensors` default to `mark`; `reinject` is gone, and a run that used it does not restart.

### Time schemes
Set with `scheme`.
* `explicit`: Euler, or second order with `int_order=2`. Diffusive when `Dm > 0`.
* `RK4`: Fourth-order Runge-Kutta. Ignores `Dm`.
* `RK4cells`: RK4 with the steps cut at cell facets and sub-cell planes (`divfree=true`, upgraded P2 wall cells), `Dm=0`.

## Mesh examples
The mesh examples in `data_example` ship a `generate_up.py` (needs dolfin) rather than the mesh:
```
cd data_example/ppf_triangle_p2 && python3 generate_up.py -dim 1
```
The generators also need [femtools](https://github.com/gautelinga/femtools) and partractools. `ppf_triangle_p2` writes its walls to `boundaries.xdmf`; run it with `dolfin_params_walls.dat` instead of `dolfin_params.dat` to have `wall_upgrade` use them.

## Visualization
A run that dumps (`dump_intv` not 0) keeps `mesh.xdmf` in its folder, indexing every dump so far; open it in ParaView. For runs from older versions, `python3 -m partractools.make_xdmf FOLDER` writes it.

Plotting the position:
`python3 -m partractools.plot_pos FOLDER/RandomWalkers/Dm0..../`

## Parameters
Parameters are given as `key=value` after the input file. `--help` lists an app's parameters, with types and defaults:
```
./build/bin/partrac --help
```
A dolfin case's `dolfin_params.dat` names its elements with `velocity_space`, `pressure_space` and, for a phase field (`include_phi=true`), `phase_field_space`; partrac checks them against the field files.

### Output intervals
`dump_intv`, `stat_intv` and `checkpoint_intv` take a number X (every floor(X/dt) steps from the start, as the other intervals; `0` is off) or a schedule of comma-separated segments in time t:
* `X:U`: every X up to t = U.
* `logN:S:U`, `logN:U`: N times a decade from S (or the previous U) to U.

`dump_intv=0.1:1,log5:100,10`: every 0.1 to t = 1, 5 a decade to 100, then every 10. A schedule's times snap to the nearest step; a schedule also fires at the start, and a restart continues it.

### Crossing records
`cross_n` and `cross_intv` record when each point first passes a set of parallel planes, in `crossings.bin`. `cross_n` is the planes' normal and `cross_intv` their spacing: a number, or a schedule as for `dump_intv`, read as distance. The planes are fixed in space (`cross_origin=x,y,z`, `0,0,0` by default), or measured from each point's own start with `cross_origin=start`. The file's first line names its columns; a schedule's planes are listed in `crossings.bin.levels`.

`cross_filter=true` thins a strip at the planes to about `filter_target` edges, every `filter_intv`. An edge that passed dk planes since the last pass survives with chance p^dk; if the edges that passed none already reach the target, every edge also survives with chance q. A survivor's weight is divided by its chance and included in its records' `weight` and `length`, so the sums at each plane are unbiased. `crossings.bin.filter` logs t, the edges before and after, p and q. `cross_intv` must be a number, not a schedule; `filter`, coarsening and injection are refused.

### Near no-slip walls
`wall_upgrade=true` raises the order of the velocity next to no-slip walls; it is on by default for `xdmftet`, `xdmftriangle` and `openfoam`.

`wall_facets=<file>.xdmf` (not `openfoam`) names the walls: a facet XDMF as meshio writes it, a marker per facet. `wall_markers=3,5,7:106`, required with it, lists the markers of the no-slip walls; other markers (an inlet, an outlet) are not walls. `femtools-cut-facets in.xdmf out.xdmf --markers 7` cuts a full facet file, such as dolfin's facet MeshFunction, down to the walls.

Without `wall_facets`, the walls are where the velocity is at rest: for a time series, in the first stamp with flow, and a later stamp that moves them stops the run; in `openfoam`, in each stamp.

### Initialization modes
Set with `init_mode`. The trailing axes select the direction(s) involved.

| Mode                              | Description                                              | Also reads              |
|-----------------------------------|----------------------------------------------------------|-------------------------|
| `point`                           | Nrw particles at a single point                          | x0, y0, z0              |
| `uniform_[xyz]`                   | Nrw particles spread uniformly along an axis             |                         |
| `strip_[xyz]`                     | Nrw particles along a strip of length La                 | La                      |
| `sheet_[xy,xz,yz]`                | A refined sheet spanning La by Lb                        | La, Lb, ds_init         |
| `ellipsoid_[xy,xz,yz]`            | A refined ellipsoid with semi-axes La and Lb             | La, Lb, x0, y0, z0      |
| `pair_[xyz]`                      | Two particles separated by ds_init, randomly oriented    | ds_init, x0, y0, z0     |
| `pairs_[xyz]_[xyz]`               | Nrw/2 pairs separated by ds_init, randomly oriented      | ds_init                 |
| `points_[xyz]`                    | Nrw particles at random positions, weighted by `init_weight` (`uniform`, `u`, `ux`, `uy`, `uz`) | init_weight; ds_init    |
| `randomgaussianstrip_[xyz]_[xyz]` | A strip of length La with gaussian spread Lb             | La, Lb                  |
| `randomgaussiancircle_[xyz]`      | A circle of diameter La with gaussian spread Lb          | La, Lb                  |
| `file:<file.h5>`                  | Positions read from a file                               | x0, y0, z0, t0          |

## Divergence-free velocity fields
`python/divfree/divfree_clean.py` makes a dolfin HDF5 case divergence-free in every cell, which keeps tracers from stopping at no-slip walls; the result is read with `divfree=true`:
```
python3 python/divfree/divfree_clean.py CASE/dolfin_params.dat --out CLEANED
mpirun -n 8 python3 python/divfree/divfree_clean.py CASE/dolfin_params.dat --out CLEANED
```
It needs `h5py`, `scipy`, `petsc4py` and `mpi4py`; run it under `mpirun` with `OMP_NUM_THREADS=1`.
