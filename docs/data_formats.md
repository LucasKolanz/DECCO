# DECCO trajectory file formats {#decco_formats}

For a first growth run and a collision using its saved stages, see @ref decco_user_guide.

A **trajectory** is the sequence of saved particle states for one growth or relaxation stage. Each stage has a fixed particle count `N`. Its constants describe each particle once. Its trajectory records how the particles move. Its energy records describe the system as a whole.

For reader selection, buffering and restart flowcharts, see @ref decco_data_guide "How Collider reads and saves a stage".

## Open a stage

Pass the primary file to `decco::io::open_trajectory()`. Keep all CSV files with the same prefix together. For a 300-particle stage, the conventional names are as follows.

| Schema and storage | Primary file | Companion data |
| --- | --- | --- |
| Legacy CSV | `300_simData.csv` | `300_constants.csv` and optional `300_energy.csv` |
| V2 CSV | `300_trajectory.csv` | `300_particles.csv` and `300_energy.csv` |
| Legacy HDF5 | `300_data.h5` | Flat datasets in the same file |
| V2 HDF5 | `300_data.h5` | Typed arrays in the same file, with `/schema_version` equal to 2 |

For relaxation, replace `300_` with `300_RELAX` throughout, as in `300_RELAXtrajectory.csv`. Use separate directories when converting. Both CSV schemas use the same energy filename with different headers.

CSV detection uses the primary filename suffix. For `.h5` or `.hdf5`, the presence of `/schema_version` selects the v2 reader, which checks the version. HDF5 support requires `HDF5_ENABLE` at build time. An enabled build can also read and write CSV.

## Select a saved frame

A **frame** is one snapshot of all `N` particles. The reader indexes frames from zero in save order. A **step** counts integration updates within the stage. For saves at steps 0, 100 and 173, `read_frame(2)` returns step 173. The last interval can be shorter than the configured save interval.

```cpp
#include "data/data_io.hpp"

void inspect(const std::string& path)
{
    auto reader = decco::io::open_trajectory(path);
    if (reader->frame_count() == 0) return;

    const auto constants = reader->read_constants();
    const auto frame = reader->read_last_frame();
    const auto& particle = frame.particles.at(0);
    const double radius = constants.at(particle.particle_id).radius;
    // Check frame.step, frame.time and frame.energy before dereferencing them.
}
```

Particle IDs run from zero through `N - 1` within a stage. Use the particle ID to look up constants. The group label belongs to the saved state and can change. Treat a missing energy record as unavailable even when the storage contains zeros.

| Quantity | Units |
| --- | --- |
| Time, position, radius | [s], [cm], [cm] |
| Velocity, angular velocity | [cm/s], [rad/s] |
| Mass, moment of inertia | [g], [g cm²] |
| Potential, kinetic and total energy | [erg] |
| Linear and angular momentum magnitudes | [g cm/s], [g cm²/s] |

## V2 CSV

The following are the exact headers in particle, trajectory and energy file order.

```text
particle_id,radius,mass,moment_of_inertia
step,time,particle_id,group_id,x,y,z,vx,vy,vz,wx,wy,wz
step,time,potential,kinetic,total,momentum_magnitude,angular_momentum_magnitude
```

- **Particles** contains one row per particle in ID order.
- **Trajectory** contains exactly `N` consecutive rows per save, in ID order. All rows in a block share the same step and elapsed time. Steps strictly increase between blocks.
- **Energy** contains at most one row per save, in save order. Match by step and check that time agrees. The writer creates the header even if no diagnostics are saved. The analysis reader accepts a missing energy file. CSV resume requires both recorded file lengths.

## V2 HDF5

The root datasets `/schema_version`, `/particle_count` and `/frame_count` are unsigned 64-bit scalars. Let `F` be the saved frame count and `S` the allocated first dimension of a time series. **Read only indices below F**, even when storage reserves more space. Each name in a table cell identifies a separate dataset. All types use little-endian storage.

| Group | Datasets | Shape per dataset | Type |
| --- | --- | --- | --- |
| `/particles` | `particle_id` | N | uint64 |
| `/particles` | `radius`, `mass`, `moment_of_inertia` | N | float64 |
| `/trajectory` | `step` | S | uint64 |
| `/trajectory` | `time` | S | float64 |
| `/trajectory` | `group_id` | S × N | int32 |
| `/trajectory` | `position`, `velocity`, `angular_velocity` | S × N × 3 | float64 |
| `/energy` | `present` | S | uint8 |
| `/energy` | `potential`, `kinetic`, `total`, `momentum_magnitude`, `angular_momentum_magnitude` | S | float64 |

Vectors use x, y, z order. When `/energy/present[i]` is zero, ignore all five diagnostic values at index `i`. A value of one indicates available diagnostics.

## Legacy CSV and HDF5

The two legacy formats share the same numeric order. Particle identity comes from position in the record. A trajectory row concatenates `N` blocks of 11 values. **Spin precedes linear velocity** in each legacy block.

| Offset within particle block | CSV labels for particle 0 | Meaning |
| --- | --- | --- |
| 0–2 | `x0,y0,z0` | Cartesian position |
| 3–5 | `wx0,wy0,wz0` | Angular velocity |
| 6 | `wmag0` | Spin magnitude derived from the three components |
| 7–9 | `vx0,vy0,vz0` | Linear velocity |
| 10 | `bound0` | Integer group label |

**CSV** uses one headerless `radius,mass,moment_of_inertia` row per particle in the constants file. The simData header repeats the labels above with successive particle indices. Each subsequent row holds a complete frame. If present, the energy file starts with `Time,PE,KE,E,p,L` and has one record per trajectory row in the same order.

**HDF5** stores one-dimensional numeric arrays. `/constants` has `3N` values. Each save occupies `11N` elements in `/simData` and six in optional `/energy`. Use the integer `/writes` count when present. If the counter is absent, the legacy reader starts with the allocated row count and discards trailing rows whose first x coordinate is NaN. Metadata attributes describe columns and may include `sim_info` on `/constants`.

### Worked example

For two particles saved at steps 0, 100 and 173, find the **x velocity of particle 1 at the third save**. All indices below are zero-based and exclude headers.

| Layout | Where to read |
| --- | --- |
| V2 CSV | Data row `2 × 2 + 1 = 5`, column `vx`. Check `step = 173` and `particle_id = 1`. |
| V2 HDF5 | `/trajectory/velocity[2, 1, 0]`. Check `/trajectory/step[2]`. |
| Legacy CSV | Data row 2, column `vx1` at index `11 + 7 = 18`. |
| Legacy HDF5 | `/simData[62]`, from `2 × 22 + 11 + 7`. |

Legacy files carry no integration step. The example assumes the save schedule is known. Time comes from the energy record when available. For irregular saves, preserve the explicit timeline when converting with `decco_convert`. See [Stage conversion](data_conversion.md).

## Write and resume

Use `decco::io::trajectory_name()` and `decco::io::create_trajectory()` for fresh output. Call `write_constants()` once, then `append_frame()` in save order. Legacy output requires both time and energy for every frame or neither for the entire stage. Call `flush()` before publishing a restart.

For v2 CPU runs, Collider flushes a batch before replacing `300_restart.csv` with a record for the last save in that batch. This companion includes simulation state such as contact history and the random engine state. `300_checkpoint.txt` marks completion. Keep both with the original job.

After interruption, the latest restart can cover fewer frames than the trajectory contains. Collider verifies the recorded boundary before continuing. CSV resume truncates the two growing files to their recorded byte lengths. HDF5 resume resets `/frame_count`. A converted trajectory alone cannot resume the integrator. See [Simulation restart](simulation_restart.md) and [Random state](random_state.md).
