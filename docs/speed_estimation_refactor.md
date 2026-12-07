# Speed estimation extraction

Base: master `7eb70f9` (potential energy helper extraction).

`Ball_group::calc_v_collapse()` and `Ball_group::getVelMax()` now forward to
`timestep_control` in `Collider/timestep_control.hpp/.cpp`. This puts the speed
estimates alongside timestep selection without introducing another module or
changing public call sites. The module continues to own no storage.

Both implementation bodies retain their arithmetic, traversal, warnings, and
update order. Maximum speed is recomputed from translational particle speeds.
Both branches of `soc` include all particles; a positive value only suppresses
the low-speed warning. Combining maximum speed with collapse speed still occurs
in timestep calibration.

The collapse estimate retains its VDW fall calculation, local starting step of
0.1, step halving after excessive overshoot, shared iteration count across
retries, and 10,000-iteration fallback to 1 cm/s. It does not integrate particle
motion or change the simulation timestep. No force laws or JKR behavior change.

The collapse helper still requires at least one particle with positive mass,
valid radii/material data, and `initial_radius >= h_min`. A radius below `h_min`
can leave the legacy retry loop running without advancing the iteration count;
this extraction documents that precondition rather than changing the algorithm.

## Regression tests

`VerificationTesting/test_speed_estimation.cpp` covers:

- Known vector magnitudes, refreshed maxima, stationary and empty states, and
  all `soc` branches. Distant outward-moving particles remain included.
- Analytic collapse results with a minimum mass that is not the first particle,
  particle reordering, and proportional mass/adhesion scaling.
- Excessive-overshoot retry, zero fall interval, and iteration-limit fallback.
- The existing facade and new module entry points, plus preservation of particle
  motion, timestep, stiffness, and unrelated diagnostics.

The test target is included in `VerificationTesting/unit_tests.sh`:

```bash
# Compile only:
make -C Collider objs/speed_estimation_test

# Run locally:
make -C Collider check-speed-estimation
bash VerificationTesting/unit_tests.sh
```

Preparation checks: extracted bodies compared against the baseline after member
qualification; default CPU executable and new test executable compiled; shell
syntax and patch application checked. Unit tests and physics simulations were
not run. MPI/GPU/HDF5 builds were not compiled.
