# CPU restart API for v2 output

See @ref decco_execution_guide for stage selection, acceptance and an interrupted run.

Set `"dataSchema": "v2"` in input.json to use the CPU stage runner.
Choose `"dataFormat": "csv"` or `"dataFormat": "h5"`. The latter requires
a build with HDF5_TEST=1. Missing dataSchema inherits the shared default, currently legacy. The two CPU paths share the integration loop. GPU output
remains legacy. The existing MPI launch
guard in Collider.cpp remains in place.

Start a new v2 job in its own output directory. A collision may load legacy
or v2 trajectories as inputs. Use the source directory's input.json and
the matching constants alongside each CSV. For a relaxation job, place the
unrelaxed source in the job directory and set relaxIndex. Relaxation output
uses the RELAX prefix.

Rerun Collider with the same input and directory to continue. Keep the same
format, physics, seed configuration and thread count. Each stage records
step zero, the configured intervals and the last integrated step. Step and
elapsed time restart at zero for each new growth stage. A completed final
stage is skipped. A completed intermediate stage is opened read-only to
recover the previous target and RNG before the next projectile. Disconnected
attempts go to numbered rejected directories. Missing or inconsistent restart
records for interrupted stages stop the job. Preserve the output for inspection.

The shared verification job generators accept `--data-schema v2` and
`--data-format csv` or `--data-format h5`. For HDF5 supply an enabled
binary with `--executable`. Reading HDF5 in Python requires h5py.
The shared utils.py readers expose their existing array shapes. The line
argument still selects a saved snapshot by ordinal, including negative
indices. Use the trajectory step field to obtain the integration step.

Legacy files alone cannot reconstruct RNG and contact history.

See @ref decco_data_guide "How Collider reads and saves a stage" for the save and recovery flowcharts.

## Output buffering

For v2 CSV and HDF5, `"outputBufferFrames": 10` sets the number of saved
frames per batch. Missing values inherit `default_files/default_input.json`. Choose a positive integer
up to 2147483647. Set 1 for a checkpoint on every save. Legacy ignores it.

Step zero is written immediately. Subsequent saves capture particle and
energy values in memory on rank zero. The last step always commits any
partial batch. A commit appends frames in order, flushes the writer and
then publishes one restart file for the last frame. Only the current
step needs a copy of the pair history and RNG state. Memory for buffered
frames scales with particle count times batch size.

After an interruption, steps since the last published restart are
recomputed. The buffer size can change on resume. Each stage starts a new
batch. Keep the recording interval and other simulation inputs fixed.

## Writing

Use one v2 writer per stage on rank zero. Pass e.g. 300_trajectory.csv or
300_data.h5. The immediate API is simulation_restart::save(state, step,
writer.get(), energy). Call it on all ranks at the same completed step, outside parallel regions.
Other ranks pass a null writer. Supply the initial state as step 0. This API
owns the constants and frame writes. Do not also append the frame separately.
Pass the actual elapsed time in attrs.simTimeElapsed, the next integration
dt in attrs.dt, and optional energy diagnostics before clearing them. The
resumed state starts with zeroed diagnostic accumulators.

Each commit checks RNG agreement and gathers distributed pair history. Rank
zero flushes the trajectory and energy, streams a tagged CSV file to
300_restart.csv.tmp, then renames it to 300_restart.csv in the same directory.
The checksum covers every record preceding the trailer. Floating point
fields in this internal file are decimal integers representing the raw
binary64 bits, including NaN contact sentinels. Only one generation is kept.
Storage and write work scale as O(N²) for dense pair history.

### Interaction checkpoint compatibility {#restart_interactions}

The restart file has its own version, independent of the v2 trajectory
schema. CSV and HDF5 jobs use the same checksummed CSV sidecar.

| Sidecar header | Reading with this build | Next successful save |
| --- | --- | --- |
| `DECCO_RESTART_V1` | Decode the original JKR flag and positional physics row | V2 |
| `DECCO_RESTART_V2` | Require interaction schema 1 and matching model names and material | V2 |
| Unknown header or interaction version | Reject before reopening output | No write |

A read-only recovery of a completed stage leaves its file unchanged.
Older V1-only builds cannot read V2. Keep a copy of the original stage
directory before resuming if you need to return to an older executable.

V1 maps a clear JKR bit to `linearHysteretic,vdw` and a set bit to
`wada,none`. Both selections must match the job. Retired group, friction,
elastic and displacement slots are parsed and checksummed, then discarded.
V1 omitted the maximum overlap fraction and scaled stiffness prefactor.
They come from the original job configuration. V1 still restores both
calibrated spring constants directly.

V2 removes the retired slots. Its header carries container, rank count,
particle count, group count, simulation kind and weld flag. After the output,
clock, stage and aggregate rows, the physics row holds gravity and density.
The next three rows precede the random engine state.

- `interactions` holds schema version 1, contact name, attraction name and
  material ID (0 for amorphous carbon or 1 for quartz).
- `linear` holds restitution, sliding friction, rolling friction, maximum
  overlap fraction, scaled stiffness prefactor, loading and unloading stiffness.
- `vdw` holds the Hamaker constant and minimum effective separation.

Both parameter rows are saved even for inactive models. Compile-time Wada
constants still depend on the executable. Both versions store a distance
per packed pair. Wada adds a material row after each particle (orientation,
Poisson ratio, shear and Young's moduli, surface energy and density) and a
contact row after each distance (two body-frame directions, equilibrium
radius, reduced E, G, G-star, radius and surface energy). Resume restores
these bits directly, including signed zero and inactive NaN payloads.
It never recomputes material properties, normalizes orientations or runs
initial forces. A trajectory imported as a fresh snapshot lacks this history.

## Continuing

Start with the original input configuration, on the same build, with the
same MPI size, thread settings, simulation kind, material, interaction models and weld flag.
Close previous file handles first. Use a shared directory accessible to all ranks.
All ranks call auto writer = simulation_restart::resume(state, trajectory).
Only rank zero receives a writer. Continue at state.attrs.start_step, the
completed step plus one. Skip generation, initial force evaluation, reseeding
and the initial frame write. The legacy state.data pointer is detached.
Continue with the v2 recording path so subsequent saves update the restart.

The checkpoint stores the active integration settings and physical arrays.
It does not replace input.json or verify every input parameter. CSV recovery
validates the committed prefix before removing trailing bytes. HDF5 recovery
validates the committed rows and resets the visible count, reusing unused
capacity on subsequent writes. A completed checkpoint.txt marker blocks
resumption. Stop after any save failure and reopen from the published checkpoint.
Atomic rename protects the previous restart record during replacement. It
cannot repair a damaged HDF5 container or guarantee durability after power loss.

## Checks

Run bash VerificationTesting/unit_tests.sh data, or make -C Collider check-restart check-stage-io.
Use a separate object directory for HDF5 builds, e.g.
make -C Collider HDF5_TEST=1 OBJDIR=objs_restart_h5 check-restart check-stage-io.
For MPI, launch the MPI-enabled restart_test executable with a single fresh
shared directory argument for all ranks. The CPU continuation test compares
one ordinary integration step. Welded and JKR checks compare restored fields.
