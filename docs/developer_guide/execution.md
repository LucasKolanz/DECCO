# From job dispatch to a completed stage {#decco_execution_guide}

See @ref decco_verification_guide for test selection and comparison criteria.

A job selects its physics once. A growth job can then run many stages,
each with its own clock and output files. Within a stage, a **step**
advances the particles, a **frame** captures one state, and a **commit**
publishes a point from which the CPU v2 runner can continue. A stage can
have a committed final frame and still be waiting for a connectivity check.

## Follow the production calls

| Question | Entry point | Responsibility |
| --- | --- | --- |
| Which model runs? | `simulation_workflow::run` | Dispatch the parsed selection and carry the physics type through growth and retries. |
| Which stage runs next? | `run_v2_job` in `simulation_workflow.cpp` | Search the output directory, restore a stage or initialize a new one. |
| Who owns the v2 writer? | `simulation_io::run_stage` | Create or accept the root writer, lend it to the runner and close it before checking acceptance. |
| When does a step need diagnostics? | `integrate_impl` in `simulation_runner.cpp` | Determine the save flag before evaluating forces and advance the clock. |
| Who publishes saved state? | `simulation_restart::FrameBuffer::record` | Queue snapshots or call `commit` with the current state. |

The production CPU path passes the selected physics type to the templated
overloads. The standalone overloads can dispatch for a direct caller.
Keep model selection outside the pair loop when adding a new execution
path. See @ref decco_startup_guide and @ref decco_interaction_guide.

## Choose the next v2 stage

`find_stage` scans the output directory without descending into rejected
attempts. Ordinary jobs select the largest non-relaxation numeric prefix.
Relaxation selects the requested `relaxIndex` among names containing
`RELAX`. Multiple matches for the selected prefix are ambiguous. The
workflow checks the schema and format before using the completion marker.

@dot
digraph stages {
 graph [bgcolor="transparent", nodesep=0.24, ranksep=0.32];
 node [shape=box, style="rounded,filled", fillcolor="#edf5fb", color="#416785", fontname="Helvetica", fontsize=11];
 edge [color="#415975", fontname="Helvetica", fontsize=10, arrowsize=0.65];
 search [label="Find matching trajectory"];
 init [label="Seed and initialize"];
 restore [label="Resume at saved step + 1"];
 done [label="Check requested size and job type"];
 next [label="Restore accepted target read-only"];
 finish [label="Return without loading particles"];
 run [label="Run stage and close writer"];
 check [label="Check growth connectivity"];
 accept [label="Write completion marker"];
 reject [label="Move files to rejected directory"];
 search -> init [label=" absent"];
 search -> restore [label=" unfinished"];
 search -> done [label=" marked complete"];
 done -> finish [label=" final"];
 done -> next [label=" more growth"];
 next -> run [label=" append projectile"];
 init -> run [label=" append if needed"];
 restore -> run;
 run -> check;
 check -> accept [label=" connected or no growth"];
 check -> reject [label=" disconnected"];
}
@enddot

For a fresh job the workflow seeds the generators and logs the seed on
rank zero. A completed final stage can return immediately. That shortcut
does not validate its restart contents. An intermediate growth target
must pass read-only verification because its state and random sequence
determine the next projectile.

During growth the workflow builds a candidate from a copy of the target.
The candidate starts at time zero and replaces the target only on success.
A disconnected candidate moves to a numbered directory such as
`300_rejected_1/`. The retry loop counts failures against `maxConnectedFails`.
If a resumed candidate fails, the workflow recovers the prior accepted
target or rebuilds the seed population. It preserves the random draws
consumed by the failed attempt so the next draw can differ.

## Where parallelism enters

**Launch restriction.** The production `Collider.cpp` entry point exits
when built with `MPI_ENABLE`. The interaction probe initializes MPI
independently. A passing `--mpi` probe verifies the tested kernels and
does not enable the production executable.

| Execution path | Distribution of pair work | Recording path |
| --- | --- | --- |
| CPU linear, including welded | MPI ranks own strided slots. OpenMP divides each rank's sequence among threads. | Shared CPU loop with legacy or v2 output |
| CPU Wada | Ranks own the same strided slots. Each rank traverses its slots serially. | `sim_one_step_JKR` returns to the shared CPU loop |
| CPU initial pair evaluation | Each process traverses all pairs as rank zero of one. | Initial diagnostics belong to the fresh stage |
| OpenACC GPU | Separate `Ball_group::sim_looper` and `sim_one_step` for unwelded linear contact with vdW | Legacy output only |

For five particles there are ten packed slots. With three MPI ranks,
rank 0 owns `0, 3, 6, 9`, rank 1 owns `1, 4, 7` and rank 2 owns
`2, 5, 8`. With two OpenMP threads on rank 1, the first gets `1, 4`
and the second gets `7`. Each thread locates its first triangular row
once and walks subsequent rows using integer boundaries.

OpenMP reduces the particle acceleration arrays and potential energy
within the rank. The CPU MPI path then sums both acceleration arrays
onto every rank and reduces potential energy to rank zero. Welded bodies
receive the combined particle loads before the final kick.

Pair history follows different rules. Only the owning rank updates each
slot. At commit, `gather_pairs` combines the owner's distance and, for
Wada, two three-component directions. Nonowners supply zero bits. A
bitwise OR preserves the owner's floating-point representation, including
signed zero and inactive contact sentinels. Summing all local copies as
forces would mix current history with stale values.

## From a force evaluation to a frame

The CPU loop runs while `current < steps`. It requests diagnostics for
regular intervals, every debug update and the final v2 update. The
`write_step` flag tells the force calculation when to accumulate potential
energy. It does not imply that a file has been flushed.

On a requested update rank zero records particles after the final kick.
`record_particle` accumulates translational and rotational kinetic energy,
linear momentum, and orbital plus spin angular momentum. The energy output
contains the magnitudes of the summed momentum vectors. Equal magnitudes
alone cannot establish conservation of direction.

| Event | Legacy CPU | v2 CPU |
| --- | --- | --- |
| Fresh step zero | `sim_init_write` writes constants and initial diagnostics and particles. | The runner calls `record_frame` immediately. Resume skips this call. |
| Advance elapsed time | Add `dt * skip` at interval boundaries only. Debug saves can repeat timestamps. | Add the step's starting `dt` after each update. |
| Assemble a save | Pack particles at `num_writes`, increment it once, then pack energy at `num_writes - 1`. | Capture diagnostics and particle state for the frame. Reset `num_writes`. |
| Send frames to storage | `record_legacy` flushes when integer `current / skip` is divisible by ten. | Commit at step zero, a full batch or the final update. |
| Last update between intervals | No extra request unless debugging. | Request and commit the last update. |

`record_frame` clears the energy and momentum accumulators after handling
the save. A direct call to `simulation_runner::step` leaves clock updates,
frame submission and diagnostic clearing to the caller. See
@ref decco_integration_guide for the integration schedule.

## Worked interruption at step 26

`VerificationTesting/test_stage_io.cpp` uses `steps = 42`, `skip = 2`
and an initial `outputBufferFrames = 4`. Step 41 is the last update.
The example below follows the interrupted run with `split_step = 24`.

| Completed update | What has happened | Last published step | Committed frames |
| --- | --- | --- | --- |
| 0 | Initial frame committed separately | 0 | 1 |
| 2, 4, 6 | Three saves waiting in memory | 0 | 1 |
| 8 | First batch of four committed | 8 | 5 |
| 16 | Second batch committed | 16 | 9 |
| 24 | Third batch committed | 24 | 13 |
| 26 | One pending save discarded on interruption | 24 | 13 |
| 25 through 40 on resume | Recompute from 25. Eight even updates queue with the new batch size of ten. | 24 | 13 |
| 41 | Final update commits all nine remaining frames | 41 | 22 |

Frame ordinal 12 corresponds to step 24. The next update is 25, even
though the next scheduled frame is 26. Skipping update 25 would change
the force history. Repeating step zero would duplicate the initial frame.
The test compares the resumed trajectory against uninterrupted output
and checks the random generator state.

The shared input default is ten saved frames per batch. A value of one
publishes every save. Larger batches reduce checkpoint frequency and
increase the amount of work that an interruption can discard. Rank zero
retains particle snapshots for pending frames. Only the live state needs
a complete pair history at commit.

## Restoring an interrupted stage

For a v2 CSV stage with 300 particles, keep `300_trajectory.csv`,
`300_particles.csv`, `300_energy.csv` and `300_restart.csv` together.
HDF5 uses `300_data.h5` with the same CSV restart companion.
`300_checkpoint.txt` marks acceptance. Its contents are not the state
needed to continue integration.

1. Call the buffer on every rank at the same save points. Only rank zero
   owns a writer. A root-only call to a collective save can stall the job.
2. At commit the ranks check storage and generator agreement and gather
   pair history. Rank zero appends pending frames and the live frame,
   flushes output and records the boundary.
3. Rank zero closes `300_restart.csv.tmp` and renames it over the restart
   file. An interruption between the flush and rename can leave output
   ahead of the published state.
4. To continue, rerun the same CPU job in its original directory. Keep
   the format, physical inputs, rank count and thread settings consistent.
   The buffer size may change. The reader verifies the saved boundary
   before opening unfinished output for append.
5. On recovery each rank decodes into temporary state. The resume routine
   restores the previous generator state if collective validation or
   boundary verification fails. A successful unfinished restore sets
   `start_step` to the saved step plus one.

If the final frame was committed just before interruption, `start_step`
can already equal `steps`. The loop performs no further updates and the
stage still goes through acceptance. Preserve inconsistent files for
inspection. Creating a completion marker by hand could cause the
workflow to skip the stage.

Use `load_snapshot` to import the last frame as particle input. Exact
continuation also needs the clock, half-step arrays, contact history,
optional rigid state and random generator. See @ref decco_stage_io for
the API, @ref decco_data_guide for output recovery and
@ref restart_interactions for interaction checkpoint compatibility.

## Focused verification

Run from the repository root. The last command requires an MPI compiler
and launcher. The `-j` argument limits concurrent build jobs.

```bash
make -C Collider check-step-recording check-cpu-step check-simulation-runner
make -C Collider check-restart check-stage-io check-rng-state
python3 VerificationTesting/verify_interactions.py -j 4 --mpi
```

Use `HDF5_TEST=0` on the make commands for CSV-only checks. The MPI probe
compares six cases with serial results across two and three ranks and a
two-rank, two-thread hybrid configuration.
