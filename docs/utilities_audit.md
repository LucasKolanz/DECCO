# Utility modules after Step 30

Include each module directly. The Collider build and utility tests share
`UTILITY_SOURCES` in `Collider/makefile`. Run
`bash VerificationTesting/unit_tests.sh utilities` from the repository root
for the header, utility and random engine checks.

| Header | Responsibility |
| --- | --- |
| `vec3.hpp` | Vector storage and operations |
| `rotation.hpp` | Quaternion integration and frame transformations |
| `matrix3.hpp` | Row-based `mat3`, determinant, inverse and matrix-vector multiplication |
| `collision_geometry.hpp` | Vector conversions, collision coordinates, offsets and line-sphere intersection |
| `formatting.hpp` | Scientific notation, filename prefixes and terminal headings |
| `json_io.hpp` | Reading input.json and assigning optional attributes |
| `random_engine.hpp` | Seeding, basic draws, state serialization and rank agreement |
| `random_sampling.hpp` | Random directions, positions, speeds and lognormal draws |
| `connectivity.hpp` | Particle connectivity shared by Collider and data discovery |
| `MPI_utilities.hpp` | Communication, rank-aware output and serial fallbacks |

## Migration from Utils.hpp

The Step 30 audit found no active callers of `checked_copy`,
`extractNumberFromString`, `print_m33`, `vec_string` or the yes/no prompt
`input`. These were removed with the umbrella header and source file.
The audit excluded archived code and external dependencies. Out-of-tree
callers must update their includes and qualify the functions they use.

- Replace `dToSci(v)` and `vToSci(v)` with `formatting::scientific(v, 6)`.
  The default precision for `formatting::scientific(v)` is 15.
- Replace `rounder` with `formatting::decimal_prefix` and `titleBar` with
  `formatting::title_bar`.
- Use the random namespaces matching their headers. Include `collision_geometry.hpp`
  for collision placement and keep the `geometry::` qualifier.
- Replace `quatRotate(q, v)` with `q.localToWorld(v)` for unit quaternions.
  The full product in `q.rotate_vector(v)` also scales by the squared norm
  of a non-unit quaternion.

## Numerical conventions retained

- Geometry uses infinite lines. The local basis requires a nonzero direction
  off the global z-axis.
- Matrix inversion exits for determinants at or below 1e-100.
- Quaternion compound assignment left-multiplies. Body-frame integration
  right-multiplies.
- The lower bound in `random_sampling::rand_vec3` is in cubed-radius units.
  Use the same standard library when comparing seeded normal draws.
- Particle contact requires distance strictly below 1.01 times the sum of radii.
