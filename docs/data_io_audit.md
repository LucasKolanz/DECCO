# DECCO data refactor, step 2

Source audit of the legacy format. The data directory matches origin/master
at f369234. This records source behavior, without executing simulations.

## Legacy layout

Collider/simulation_io.cpp builds a prefix from the output directory,
counter and underscore, with RELAX added for relaxation output. For example,
300_simData.csv and 300_RELAXsimData.csv belong to different stages.
Keep the prefix when resolving companion files.

| CSV suffix | HDF5 dataset | Logical record | Contents in order |
| --- | --- | --- | --- |
| simData.csv | simData | 11 N doubles per save | x, y, z, wx, wy, wz, wmag, vx, vy, vz, bound for each particle |
| constants.csv | constants | 3 doubles per particle | radius, mass, moment of inertia |
| energy.csv | energy | 6 doubles per save | Time, PE, KE, E, p, L |

CSV simData headers append the zero-based particle index to every field.
The final field bound stores the group ID. Particle ID is implicit in the
block order and corresponding constants row. Constants have no header.
Energy includes total energy and the magnitudes of linear and angular
momentum. CSV writers use max_digits10. The width table also advertises
timing (2), but writeCSV has no active timing branch.

In data.h5 the arrays are flat. For save s and particle i the offset is
11 * (s * N + i). For example, particle 1 at save 1 with N = 2 starts
at element 33. Its group is element 43, its constants start at element 3,
and the corresponding energy row starts at element 6. All indices are
zero-based. Fixed datasets pad unused capacity with NaNs. Use the write
counter to distinguish saved records from allocated capacity. Collider
writes constants before attaching simulation metadata to that dataset.

## Call paths and extraction boundaries

| Location | Behavior to account for |
| --- | --- |
| data/DECCOData.hpp and .cpp | Constructor chooses storage by extension. Write dispatches by string and uses shared widths. HDF5 support depends on HDF5_ENABLE. |
| CSVHandler | Reads the final trajectory line and loads constants separately. Generic DECCOData::Read exits for CSV. |
| HDF5Handler | Supports fixed and extensible datasets, slices, attributes and write counting. Keep HDF5 types inside the optional backend. |
| Collider/simulation_io.cpp | Builds names, packs buffers, loads groups and constants through backend helpers, handles partial runs and scans directories. |
| Collider/ball_group.cpp | Also computes particle buffer offsets. Migrate both packing sites together. |
| Collider/simulation_initialization.cpp | Calls find_file_name. Keep discovery separate from parsing. |
| data/unitTest.cpp | Calls generic Read and ReadMetaData. Retain those entry points during migration. |

## Cleanup candidates

- printVec and getNumTypes have no active callers in tracked C++ sources.
  Keep them until the public API cleanup.
- Both handlers implement get_num_particles and get_num_groups. Collider
  calls both variants directly. Expose common queries before hiding them.
- Consolidate field definitions behind the metadata generators. CSV headers
  and HDF5 descriptions must retain their distinct legacy spellings.
- Consolidate filename matching in find_file_name, find_restart_point and
  Collider directory scanning. Preserve RELAX selection and completion checks.

## Restart boundary

The empty N_checkpoint.txt marks completion. CSV loading can recover a
particle snapshot, but the mid-run CSV branch explicitly exits. HDF5
derives the next step as skip * (writes - 1) + 1. Neither legacy trajectory
stores the actual step or random engine state. Treat inferred values as
legacy estimates.

For v2, use step and time and order particle rows by step then particle_id.
Keep N_particles.csv and the other N-prefixed outputs. Commit one N_restart.csv
by replacing it from a temporary file in the same directory after flushing
the matching output. Record the completed step and committed output lengths.
On recovery discard any uncommitted tail before appending at step + 1.
Keep the previous restart file until replacement succeeds.

## Remaining sequence

3. Separate CSV, HDF5, metadata and file discovery.
4. Define the shared reader and writer interface.
5. Adapt the legacy formats.
6. Implement v2 CSV.
7. Implement v2 HDF5.
8. Consolidate random draws under a serializable engine. Preserve any cached
   distribution state. Keep identical streams on MPI ranks and confirm states
   match before relying on one saved copy. Defer centralized generation.
9. Implement restart using the saved engine and simulation state.
10. Migrate consumers.
11. Add conversion and remove obsolete code after checking callers.
