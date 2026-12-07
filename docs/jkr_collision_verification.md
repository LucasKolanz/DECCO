# JKR collision verification

`VerificationTesting/run_tests.sh` now includes four additional off-axis
collisions through `run_verification_jobs.py`: quartz and amorphous carbon,
each with `weld="false"` (particles) and `weld="true"` (welded aggregates).
All four explicitly set `JKR="true"` and the material name accepted by DECCO.
They use the existing 15-particle collision inputs, impact parameter 0.5,
duration 0.00008 s, and requested 50 output intervals. The parallel job limit
also applies to these cases.

Run the full suite from the repository root:

```bash
bash VerificationTesting/run_tests.sh -j 4 --attempt-id 1
```

To prepare only the JKR cases, using the same small inputs as the runner:

```bash
python3 VerificationTesting/make_jkr_collision_verification.py \
    --N-collide 15 --tot-time 0.00008 --num-writes 50 --attempt-id 1
```

Add `--run --compute local` to run these cases directly. The generator supports
the same input overrides and Slurm options as the other collision generators.
Results go to `testJobs/jkrCollisionVerification_<attempt_id>/` beneath the
configured data directory, in `quartz_particles`, `quartz_welded`,
`amorphousCarbon_particles`, and `amorphousCarbon_welded`.

`VerificationTesting/plot_tests.sh` uses the existing collision plotter for each
case. Set its `attempt_id` to match the runs, then run:

```bash
bash VerificationTesting/plot_tests.sh
```

Each case gets the same four momentum panels as the other collision tests:
normalized linear/angular momentum magnitudes and normalized vector drifts
from the initial values. Initial characteristic scales are fixed in time.
The existing plotter also produces an energy figure and the requested CSV data.
JKR outputs use the prefix `jkr_collision_<material>_<mode>_validation`.

Configuration checks are in `VerificationTesting/test_verification_jobs.py`,
already covered by `unit_tests.sh`. They check all four combinations, matching
collision settings, CLI seed/speed propagation, and missing-input rejection.
These checks do not establish physical accuracy: contact and momentum drift
still need to be inspected, with tolerances chosen from trusted runs.

Python compilation, shell syntax, and patch whitespace/application were checked.
Unit tests and simulations were not run.
