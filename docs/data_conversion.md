# Converting one saved DECCO stage

Build from the repository root with `make -C Collider convert`. For HDF5 use
`make -C Collider HDF5_TEST=1 OBJDIR=objs_h5 convert` and the binary in
`Collider/objs_h5`. The converter detects the input schema and format.

```bash
Collider/objs/decco_convert old/300_simData.csv modern v2 csv --skip 100
Collider/objs_h5/decco_convert modern/300_trajectory.csv archive v2 h5
Collider/objs_h5/decco_convert archive/300_data.h5 wide legacy csv
Collider/objs/decco_convert wide/300_simData.csv restored v2 csv --timeline wide/300_timeline.csv
```

Pass a trajectory and a new destination directory under an existing parent.
Keep CSV companions together. Output names use the actual particle count and
preserve RELAX. Use completed, closed datasets. Each invocation converts one
stage. The converter stages output in a sibling directory ending in
`.converting`. A killed process can leave this directory behind.

Legacy trajectories lack step numbers. Use `--skip 100` only when the saved
steps were 0, 100, 200, etc. Supply the actual number of integration steps
between saves. Time comes from the energy rows. For irregular saves, a
nonzero starting step or missing energy, use `--timeline FILE` with this layout.

```csv
step,time
0,0
100,0.001
173,0.00173
```

Provide one row per frame, increasing integer steps and times in seconds.
Existing energy times must match the table exactly after parsing. V2 to
legacy exports this table separately. Keep it for a later conversion.
Legacy output requires energy on every frame or none. Sparse energy causes
conversion to fail. Legacy spin magnitude is recomputed from its components.

Conversion covers particle constants, trajectory and energy. Job inputs,
restart state, completion markers and legacy HDF5 sim_info are outside the
converted data. Keep the original job for continuation.

Run `bash VerificationTesting/unit_tests.sh data` for the default build or
`make -C Collider HDF5_TEST=1 OBJDIR=objs_h5 check-conversion` for both formats.
