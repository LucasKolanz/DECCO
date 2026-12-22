# Utilities audit before extraction (step 20)

Run `bash VerificationTesting/unit_tests.sh utilities` from the repository root.
The default suite also includes these tests. The Collider selection retains
the existing RNG test. Make runs that target once when both groups are selected.

## Candidate unused functions

The audit covered C++ and CUDA source and headers in the active tree before
adding these tests. It excluded external dependencies and the two archive
trees. A source search cannot rule out out-of-tree consumers. Check callers
again before deleting public declarations in step 30.

| Symbol | Defined in | Findings |
| --- | --- | --- |
| `checked_copy` | Utils.hpp | No active caller found. A commented version also exists. |
| `extractNumberFromString` | Utils.cpp | No active caller found. It parses a trailing decimal suffix. |
| `print_m33` | Utils.cpp | No active caller found. Diagnostic matrix printing. |
| `vec_string` | Utils.cpp | No active caller found. Formats a linalg vector. |
| `input` | Utils.cpp | No active caller found. Other matches declare local input streams or readers. |
| `rotation::rotate_vector` | vec3.cpp | No production caller found. The new test checks it alongside quatRotate and localToWorld for unit quaternions. |

## Helpers with internal callers

- `get_rand_projectile_folder` uses `get_folders_in_directory` and `isAllDigits`. Move these together when relocating projectile selection.
- `perpendicular_shift` uses `to_vec3`. Geometry also needs `to_double3` for the current collision setup.
- `max_bolt_dist` uses `mbdpdf` and `lognorm_dist` uses `lndpdf`. Consider internal linkage after extraction.
- `isConnected` uses `makeGraph`, which uses `addEdge`. Keep connectivity available to both Collider and data discovery.

## Behaviors to review separately

The tests capture current conventions, including precision, coordinate orientation,
infinite-line intersection and the 1% connectivity margin. The sampler reference
uses a separate seeded engine and normalized density ratios. Normal variates
depend on the standard library. Compare on the same toolchain.

Before changing numerical behavior, decide how to handle parallel or zero
basis vectors, negative matrix determinants, nonzero inner sampling radii,
and projectile templates with no matching directories. Check quaternion
composition order before merging implementations. The current compound
multiplication operator left-multiplies, while body-frame exponential
integration right-multiplies.

For step 21, fix the circular includes between vec3.hpp and MPI_utilities.hpp
and make math.hpp provide its own type dependencies. Keep the third-party
linalg.hpp implementation intact.
