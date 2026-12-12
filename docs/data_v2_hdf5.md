# DECCO v2 HDF5

Build with HDF5_ENABLE and include data/v2_hdf5.hpp. Use one file per growth
stage. create_v2_hdf5(path, N) creates an extensible file. A positive third
argument reserves that many saves. Both modes require a new path.
Write constants once, append frames in increasing step order and flush.
Use open_v2_hdf5(path) to read a closed file.

The root scalars schema_version (2), particle_count (N) and frame_count (F)
are unsigned 64-bit integers. Only rows [0,F) are complete. S denotes the
physical first dimension, which can exceed F in a fixed file.

| Group | Dataset names | Shape per dataset | Type |
| --- | --- | --- | --- |
| particles | particle_id | N | uint64 |
| particles | radius, mass, moment_of_inertia | N | float64 |
| trajectory | step | S | uint64 |
| trajectory | time | S | float64 |
| trajectory | group_id | S × N | int32 |
| trajectory | position, velocity, angular_velocity | S × N × 3 | float64 |
| energy | present | S | uint8 |
| energy | potential, kinetic, total, momentum_magnitude, angular_momentum_magnitude | S | float64 |

All datasets use little-endian storage. Particle indices are zero-based.
Components are ordered x, y, z. For save i, use trajectory/step[i] for the
integration step and trajectory/time[i] for elapsed time. Ignore energy
values when energy/present[i] is zero. The five numeric values then contain
zero placeholders. The frame count advances after all fields are written.
It does not guarantee crash recovery or capture integrator or RNG state.
