# Constructor dispatch extraction

Base: master `425329b` (CPU step coordination extraction).

This is step 3 of the agreed remaining refactor plan. The file-based Ball_group
constructor still parses input and establishes the object. It then calls
`simulation_initialization::initialize_configured()` to select the existing
initialization workflow. The particle-count, default, and copy constructors are
unchanged, as are allocation and ownership semantics.

The helper requires an already configured fresh state. It neither re-reads input
nor provides a general reset/reinitialization facility. Existing workflow entry
points are retained, with the same selection rules and argument forwarding:

- BPCA, BCCA, BAPA: `aggregationInit(path, index)`.
- Collider: `colliderInit(path)`.
- Relax with positive `relax_index`: `relaxInit(path)`.
- Relax with nonpositive `relax_index`: print the existing error and return
  without initializing particles. Even the existing '< 0' wording for zero stays.
- Custom: `customInit()`.
- Unsupported simulation type: print the existing error and call `MPIsafe_exit(-1)`.

The constructor index is forwarded only to growth initialization. Relaxation
continues to use `attrs.relax_index`. Configuration parsing remains before dispatch.
There are no changes to JKR/GPU algorithms, file loading, timestep selection, or
simulation physics.

## Regression coverage

`VerificationTesting/test_constructor_dispatch.cpp` uses temporary input.json and
CSV files. It checks real construction/configured dispatch for all three growth
types, fresh growth with the default index, and explicit stage selection when two
stages are available. It also checks positive relaxation initialization and the
legacy warning/empty-state behavior for negative and zero relaxation indices.
Both the file-based constructor and direct helper are exercised for loaded cases.

The constructor-index/relax-index distinction is covered by supplying different
indices to the relaxation constructor/helper. No simulation timesteps run in these
fixtures. Collider/custom/fatal-unknown-type branches are retained by source
comparison; this patch does not add runtime fixtures for those branches.

The new test is included in `VerificationTesting/unit_tests.sh`:

```bash
# Compile only:
make -C Collider objs/constructor_dispatch_test objs/simulation_initialization_test objs/config_io_test

# Run locally:
make -C Collider check-constructor-dispatch check-simulation-initialization check-config-io
bash VerificationTesting/unit_tests.sh
```

Preparation checks: dispatch body compared with the original constructor after
removing the retained parse call and member qualification; default CPU executable,
new dispatch test, existing initialization test, and configuration/IO test compiled;
shell syntax and patch application checked. Unit tests and physics simulations
were not run. MPI/GPU/HDF5 builds were not compiled.

Next agreed step: audit and clean up unused code, followed by the coordinated
ownership/copying/merging/cleanup review. JKR and GPU work remain deferred.
