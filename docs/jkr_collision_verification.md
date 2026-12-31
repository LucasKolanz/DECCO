# Verify JKR collisions with both materials {#decco_jkr_verification}

See @ref decco_verification_guide for test selection and comparison criteria.

Use the two **unwelded CPU** cases, `quartz_particles` and
`amorphousCarbon_particles`. Their jobs set `contactModel` to `wada`,
`attractionModel` to `none` and `weld` to false. The name JKR remains in
test filenames and command-line flags. Do not set `JKR=true` in a job.

See @ref decco_contact_reference for the material table, two-sphere
example and interpretation of the force signs.

## Start with the smallest useful check

| Question | Check from the repository root |
| --- | --- |
| Did the material constants or reduced pair properties change? | `make -C Collider check-jkr-initialization` |
| Does initial force evaluation handle a fresh contact? | `make -C Collider check-initial-forces` |
| Are linear contact and setup energy still consistent with their fixtures? | `make -C Collider check-contact-forces check-potential-energy` |
| Does the timestep use the intended properties? | `make -C Collider check-timestep-control` |
| Do serial and OpenMP builds agree on the short cases? | `python3 VerificationTesting/verify_interactions.py -j 4` |
| Do the job generators and quick-profile checks behave correctly? | `python3 -m unittest discover -s VerificationTesting -p 'test_quick_jkr.py'` and the same command with `test_verification_jobs.py` |

The backend probe uses short integrations. The collision profiles below
also exercise external aggregate loading and trajectory output.

## Select one runner profile

Both JKR profiles add two jobs to the regular verification suite. Choose
unused attempt IDs for the examples below. Use a separate baseline for
each profile and keep the two source aggregates fixed across comparisons.

| Flag with `--data-schema v2` | Particles per body | Duration | Requested output intervals |
| --- | --- | --- | --- |
| `--quick-jkr` | 5 | 20 microseconds | 50 |
| `--include-jkr` | 15 | 80 microseconds | 50 |
| `--skip-jkr` | No JKR cases | Omitted | Omitted |

The default input directories under the data root are
`testData/lognorm_0/N_300/T_1000/` and `testData/lognorm_1/N_300/T_1000/`.
Each needs `input.json` and the selected stage's `simData.csv` and
`constants.csv` files, for example `5_simData.csv` and `5_constants.csv`.
The regular suites also need their own source stages.

Prepare and check the short suite without launching it.

```bash
bash VerificationTesting/run_tests.sh --data-schema v2 --quick-jkr --attempt-id 3801 --prepare-only
```

The following commands **launch simulations**. The first creates a quick
baseline. The second compares a later attempt to that baseline.

```bash
bash VerificationTesting/run_tests.sh -j 4 --data-schema v2 --quick-jkr --attempt-id 3801
bash VerificationTesting/run_tests.sh -j 4 --data-schema v2 --quick-jkr --attempt-id 3802 --compare-to 3801
```

For the longer profile, substitute `--include-jkr` and choose new IDs.
The runner's `-j` limits simultaneous jobs. Each verification job requests
one thread.

## Prepare only the two material cases

The standalone generator can also emit welded configurations. They are
unsupported by the solver. Pass `--particles-only` to match the runner.
This example prepares the full-size JKR inputs without running Collider.

```bash
python3 VerificationTesting/make_jkr_collision_verification.py \
    --particles-only --data-schema v2 --data-format csv \
    --N-collide 15 --tot-time 0.00008 --num-writes 50 --attempt-id 3803
```

Inspect `testJobs/jkrCollisionVerification_3803/` under the configured
data directory. Check the source paths and both material subdirectories
before adding `--run --compute local`. Generating JSON alone does not
establish that a collision took place.

## Read the results

For a completed **whole suite**, generate plots and CSVs with

```bash
bash VerificationTesting/plot_tests.sh --attempt-id 3802 --no-show --output plots_3802
```

The plot wrapper also looks for the other verification suites. For an
isolated material case, call the collision plotter directly with that case
directory. The whole-suite JKR filenames start with `jkr_collision_`.

1. Check completion, particle count, positive radii and masses, and finite
   output. The quick check expects ten particles and a trajectory spanning
   step zero through 20 microseconds.
2. Split the original bodies by particle order. The target occupies the
   first five slots in quick mode and the projectile the next five.
   Both unwelded groups can carry group ID zero.
3. For each saved frame, find the smallest cross-body center separation
   minus the two monomer radii. Quick mode requires a nonnegative initial
   gap and a strictly negative gap in a later frame with at least one
   subsequent frame. A brief impact can fall between saves.
4. Inspect normalized linear and angular momentum drift. Compare energies
   and final structure with a matched baseline. Damping and tangential
   limits can dissipate energy. Agreement between two builds alone does
   not validate the physical coefficients.

See `VerificationTesting/README_verification_jobs.md` for full regressions
and how to launch the optional backend checks.
