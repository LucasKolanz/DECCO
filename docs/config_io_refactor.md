# Configuration and IO extraction: first stage

`Ball_group` now delegates input parsing and file/restart operations to two
modules. Its public signatures and state ownership are preserved.

| Module | Responsibility |
| --- | --- |
| `Collider/simulation_config.hpp/.cpp` | Parse `input.json` into the existing attributes and read the JKR flag. |
| `Collider/simulation_io.hpp/.cpp` | Load CSV/HDF5 state, initialize output and buffers, serialize/parse restart metadata, read constants/last lines, and discover restart status. |
| `Collider/ball_group.cpp` | Retain compatibility wrappers, physical state, initialization workflow, force calculations, and integration. |

The modules use namespace functions rather than additional state-owning classes.
Configuration functions receive the attributes by reference; IO functions receive
`Ball_group` by reference when needed. This makes dependencies explicit without
introducing persistent references, copying arrays, or changing copy semantics.

The makefile compiles both new translation units for the simulation and existing
test executable. Object files now depend on the listed headers and the object
directory. The class also has an updated high-level Doxygen description.

## Deliberately deferred

`Ball_group_attributes` still mixes input parameters and runtime state. Particle
arrays, the `DECCOData` pointer, and output buffers still belong to `Ball_group`.
Per-step buffer formatting and diagnostics remain in the integrator. These are
separate follow-up changes; this extraction does not claim to complete the full
class decomposition. Existing parsing defaults, errors, and IO behavior have
been preserved, including existing CSV mid-simulation restart limitations.

## Build and check

From the DECCO repository root:

```bash
git submodule update --init --recursive
make -C Collider -j2
make -C Collider check-config-io
```

The regression test uses a temporary directory and exercises the existing public
interface: input settings, precise metadata round-tripping, CSV write/read with
particle-property comparisons, welded-group allocation during loading, and
restart discovery (including relaxation files and ignored directories).

Validation performed: default CPU build and the regression test. The same test
also passed when linked against the original `ball_group.cpp`; its generated
particle, constants, and energy CSV files were byte-for-byte identical to those
from the refactor. Extracted IO bodies were checked to reconstruct the originals
exactly after removing explicit state qualification.

HDF5, MPI, GPU builds and full physical simulation verification were not run.
Their conditional code is retained. Run the applicable checks on your research
machine before using those configurations for production jobs.

## Applying the patch

Base commit: `fa13c3fe151c05c01ac9361c9f4329ddb17e78d9`.

The patch includes the new modules, updated class and makefile, this note, and
the regression test. From a clean checkout of that revision (or a compatible
revision), save the patch locally and run:

```bash
git switch -c refactor/config-and-io
git apply --check /path/to/config_io_refactor.patch
git apply /path/to/config_io_refactor.patch
make -C Collider -j2
make -C Collider check-config-io
```

No remote branch has been pushed. Existing job scripts that copy the compiled
`Collider.x` still work. If retaining source snapshots alongside jobs, also copy
both new `simulation_*.cpp` and `simulation_*.hpp` files into those snapshots;
the older scripts only copy the original Collider source files.
