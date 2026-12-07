# Particle initialization extraction

Base: master `484d5a8` (parallel verification runs). This base includes the
recording plot script, its calls from plot_tests.sh, and the parallel local queue.

Five existing Ball_group methods delegate to particle_initialization.hpp/.cpp:

- setRadii: constant or lognormal radius assignment.
- setMass: mass from the bulk density or per-particle JKR density.
- sphereInit: intrinsic inertia, zero spin, initial random positions and placement.
- placeBalls: one/two-particle seed layouts and larger-field overlap rejection.
- generate_ball_field: coordinate allocation, material setup, radii, masses,
  pair properties, placement, cached properties and output prefix generation.

The module owns no storage. Public Ball_group signatures and all call sites stay
unchanged. Formulas, random-draw order, diagnostics and initialization order are
preserved. Allocation, JKR material/pair formulas, restart/load paths, pushApart,
spawn_particles and initial force/acceleration setup remain in Ball_group.

## Existing behavior retained

Callers must provide valid positive generation parameters and correctly sized
storage for individual helpers. generate_ball_field must follow the existing
allocation lifecycle (fresh/unallocated state, or the established compatible
preallocation path); it does not gain resize or repeated-JKR-allocation safety.

Mass assignment does not itself refresh the total-mass cache. The one-particle
placement is (0,1e-5,0); two-particle placement uses the existing JKR/non-JKR
spacing and velocities, with the second assignment guarded by genBalls > 1.
Random positions are drawn even when these special seed layouts replace them.
The larger-field placement retains its existing retry/space expansion behavior;
this patch does not introduce a convergence bound or change the radius sampler.

## Tests and validation

VerificationTesting/test_particle_initialization.cpp covers full one/two-particle
initialization, both mass-density paths, intrinsic inertia, cached properties,
JKR pair setup, the genBalls guard, constant/lognormal radii, seeded repeatability,
random-stream consumption, overlap removal and already-separated fields.
These are helper-level tests, not simulation runs or statistical validation of
the radius distribution. They are included in unit_tests.sh.

```sh
# Compile only:
make -C Collider objs/particle_initialization_test
# Run locally:
make -C Collider check-particle-initialization
bash VerificationTesting/unit_tests.sh
```

Preparation includes source-body comparison, shell syntax and default CPU
compilation. Unit tests and physics simulations are not run, as requested.
MPI/GPU/HDF5 configurations are not validated here.
