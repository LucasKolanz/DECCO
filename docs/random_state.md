# Random state for DECCO restarts

All simulation draws use one std::mt19937_64 engine per process. New runs
broadcast rank 0's seed before initialization. The distributions remain
local to each call, so the engine holds all persistent random state.
The same numeric seed now gives a different sequence from older DECCO builds.
Keep the original seed for provenance. It cannot recover a later engine state.

## Checkpoint integration (step 9)

1. All ranks reach the same completed step, outside OpenMP parallel regions.
   Call shared_rng_state() on every rank before rank 0 writes the checkpoint.
   It checks full state equality and throws on every rank if the states differ.
   A rank that skips this collective can stall the other ranks.
2. Store the returned string verbatim alongside that step's simulation state.
   The version, engine name, checksum and decimal payload form a single line
   with spaces and no commas. Treat it as text. serialize_rng_state() is the
   local equivalent without MPI communication.
3. On restart, broadcast the saved string using MPIsafe_bcast_string(state, 0).
   Call restore_rng_state(state) on each rank after setup and before the first
   draw of the resumed simulation. Do not reseed afterward. Invalid or corrupt
   input throws std::invalid_argument before replacing the current engine.

Use the same build and standard library for exact continuation. Changes to
distribution algorithms, draw order or persistent distribution caches require
reviewing the RNG version. Matching RNG state alone does not ensure identical
floating-point results across different MPI decompositions.

## Running the checks

Run make -C Collider check-rng-state for the standalone check. It is also
included in the collider group. For the optional multi-rank case, build
with the project's MPI configuration in a separate object directory.

    make -C Collider MPI_TEST=1 OBJDIR=objs_rng_mpi objs_rng_mpi/rng_state_test
    mpirun -np 2 Collider/objs_rng_mpi/rng_state_test
