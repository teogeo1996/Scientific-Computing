# ABM2 · Gravitational N-body integration

**Theotokis Georgatos** · MSc Astrophysics, University of Sheffield  
Fortran · OpenMP · Python 3

How accurately can a numerical integrator follow stellar orbits? ABM2 integrates Newtonian gravity in three dimensions. A circular binary provides a known trajectory, while a 75-star Plummer model exercises the adaptive timestep and parallel force calculation.

[Original MSc code excerpt](original-excerpt.md) · [Runnable solver](src/ABM2.f90) · [Independent checks](tests/check.py)

## Run locally

Use GNU Fortran with OpenMP, GNU Make and Python 3.8 or later. The checks use only the Python standard library.

```sh
make test
make demo
```

The tests run in temporary directories. The demo replaces `cluster.csv` and `binary.csv` in the working directory. To run just the cluster with four threads, use `OMP_NUM_THREADS=4 ./abm2 cluster` after building. Run `make clean` to remove the executable and both generated files.

## Method

1. Draw positions and velocities from a truncated Plummer model, remove centre-of-mass motion and rescale velocities to give a virial ratio of 0.5. The binary instead starts on an analytic circular orbit.
2. Use three velocity-Verlet steps to initialise the four samples needed by the Adams–Bashforth predictor.
3. Predict positions and velocities, evaluate gravity, apply one fourth-order Adams–Moulton correction and recompute gravity at the corrected positions. Direct summation takes O(N²) work per evaluation. Each OpenMP iteration writes a different body's acceleration.
4. For the cluster, use fractional changes in velocity and acceleration components to adjust the next step by factors of two. Halving interpolates intermediate history samples. Doubling selects alternate samples. This heuristic neither rejects steps nor guarantees a local error bound.

## Data and verification

CSV columns are `step,time,body,x,y,z,vx,vy,vz`. Body IDs start at 1. Each body has mass 1 and G = 1. Group rows by step to recover a snapshot. Cluster snapshots are equally spaced in step count, so use the time column for physical intervals. The program prints relative energy drift at each output.

| Case | Test design | Result with GNU Fortran 14.2 |
|---|---|---|
| Circular binary | 2,048 fixed steps over one period, 17 snapshots | Maximum sampled position or velocity error for body 1 was 3.61 × 10⁻⁸ in code units |
| Plummer cluster | 5,000 adaptive steps, 21 snapshots | Maximum sampled relative energy drift was 1.01 × 10⁻¹⁵ |

Both checks passed with one and two OpenMP threads in optimised and runtime-checked builds. Python independently computes kinetic and pairwise potential energy from the CSV. It also checks the initial virial ratio, time ordering, finite values, centre of mass and total momentum per unit mass. In the binary, each mass orbits at radius 0.5 with angular frequency √2. The test compares the trajectory against the analytic sine and cosine solution.

The cluster example spans only about 0.00056 code time units on the tested build. It is a short regression check. Long-term relaxation, convergence order and close-encounter accuracy remain untested. Gravity is unsoftened and singular at zero separation. There is no collision handling. The seeded Fortran random sequence can vary across compilers.

## Provenance

The original MSc project implemented the Fortran solver, predictor–corrector, adaptive history, Plummer initialisation and OpenMP loops. The linked excerpt preserves the original integration kernel. The runnable edition was refactored with AI assistance for this portfolio. It factors out force and energy routines, replaces the legacy random generator with seeded Fortran intrinsics, uses a short step-limited demonstration in code units, and adds CSV output, the binary fixture, build instructions and Python tests.

This edition writes initial velocities after virial scaling and saves corrected positions with corrected velocities. It also discards obsolete coarse samples after a step reduction. The changed generator and integration history mean this version will not reproduce the original dissertation trajectories exactly.
