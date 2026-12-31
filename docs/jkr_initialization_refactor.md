# JKR initialization extraction

Base: master `bd06d27` (particle initialization extraction).

`JKRpropertiesInit()` and `JKRreducedInit()` now delegate to the
`jkr_initialization` namespace. The material enum now lives in
`interactions/interaction_parameters.hpp`. The property struct and two presets
live in `jkr_initialization.hpp`. See @ref decco_contact_reference for values,
units and a check of the two radius conventions. Their names,
values and global scope remain unchanged; ball_group.hpp includes the new header
so existing callers continue to see them.

The module populates already-allocated particle and pair arrays. It owns no
storage and changes no force law. Material assignment, packed-pair indexing,
reduced elastic/shear moduli, effective radii, summed surface energies and
reference contact radii retain their original arithmetic and loop order.
The unsupported-material error path is unchanged. Allocation, material selection
policy, initial force calculations, contact evolution and timestep selection
remain in their existing modules.

## Preconditions

Material assignment requires allocated JKR material arrays. Reduced-pair setup
requires allocated pair arrays and initialized, physically valid particle radii
and material properties. For B < A the existing pair index is A*(A-1)/2+B.
The single-particle case performs no pair calculations. The material initializer
still assigns one selected material to every particle; heterogeneous test values
exercise pair arithmetic without adding a mixed-material configuration feature.

## Validation

`VerificationTesting/test_jkr_initialization.cpp` checks both material tables,
three distinguishable pairs with unequal radii/properties, slot coverage, pair
symmetry under particle relabeling, the contact-radius relation, recalculation
after radii change and the zero-pair case. It is included in unit_tests.sh.

```sh
# Compile only:
make -C Collider objs/jkr_initialization_test
# Run locally:
make -C Collider check-jkr-initialization
bash VerificationTesting/unit_tests.sh
```

Preparation includes source-body comparison, unchanged material-constant checks,
shell syntax and default CPU compilation. Unit tests and physics simulations
are not run, as requested. MPI/GPU/HDF5 builds are not validated here.
