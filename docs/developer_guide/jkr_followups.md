# JKR and Wada physics follow-ups {#decco_jkr_followups}

These investigations remain open. Preserve the current equations and
reference outputs while reproducing each observation. A change to a
physical coefficient needs its own review and baseline comparison.

## 1. Sliding torque during generated BPCA impacts

**Open since Step 35.73.** The earlier head-on BPCA comparison reported
the sliding angular-momentum check failing at step 717 for quartz and
step 539 for amorphous carbon in both the original and extracted paths.
These step numbers describe those runs. They are not acceptance thresholds
for other seeds, inputs or builds.

- Recover the original generated BPCA input, defaults, seed and revision.
  Repeat the head-on case separately for each material and identify the
  first affected particle pair. The off-axis verification jobs exercise
  different initial conditions.
- In `Collider/interactions/wada_tangential.hpp`, capture the world
  directions, offset, sliding displacement and force before and after the
  displacement limit. Record both particle torques and the moment of the
  translational forces about the pair midpoint.
- Compare the vector sum with the current absolute check of 1e-10 dyn cm
  and with the magnitudes of the individual terms. Establish whether the
  residual follows geometry, limiting or numerical precision before
  changing the threshold or contact equations.

## 2. Stored reference radius versus zero normal load

**Open since Step 38.** At zero relative normal speed, the implemented
positive radius giving zero force is `a0 / cbrt(2)`. The stored `a0` is
about 26% larger. For two generated spheres of radius 1e-5 cm each,
the normal helper returns +2.76045e-3 dyn at `a0` for either material.
See @ref decco_contact_reference for the derivation and reference values.

- Trace the single-surface energy, summed pair energy and any work of
  adhesion convention through `jkr_initialization.cpp` and
  `interactions/jkr_normal.hpp`. Identify the convention intended by
  the physical model before selecting any correction.
- Compare the radius-overlap relation, undamped force, normal energy and
  separation limit using the same convention. Check a nonzero contact
  radius at zero load separately from the zero-overlap boundary where
  the contact dispatcher skips evaluation.
- Check downstream uses of `a0` in the tangential stiffnesses, sliding
  limit and timestep calibration. Quantify changes to both materials
  using fixed geometry before comparing full collisions.
- If a correction changes stored pair values, decide how existing
  checkpoints should be handled. Record the decision and test a resumed
  stage alongside a fresh one.

Keep the signed contact test in @ref decco_math_jkr and the calibration
rule in @ref decco_math_dt distinct when interpreting a result. Record
the reproducer, reference convention, numerical checks and baseline impact
here when closing either investigation.
