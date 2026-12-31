# Choosing and checking a contact model {#decco_contact_reference}

Use this page to choose a model, check its material properties and interpret
a pair calculation. For the full equations see @ref decco_force_math.
For job dispatch and parallel accumulation see @ref decco_interaction_guide.

## Which force should appear?

Consider two particles approaching along their line of centers with no
transverse motion or spin. The table describes the CPU force on the first
particle. A gap means their surfaces are separated.

| Job settings | Approaching across a gap | During overlap | After separation |
| --- | --- | --- | --- |
| `linearHysteretic` + `none` | Zero | Repulsive spring | Zero |
| `linearHysteretic` + `vdw` | Attractive | Spring plus capped attraction | Attractive |
| `wada` + `none` | Zero for a new pair | JKR normal response with damping during integration | An existing bond can act across a small gap until it breaks |

The linear laws add kinetic sliding friction and a rolling couple when
relative motion calls for them. Wada uses stored contact directions for
sliding and rolling and the current spin increment for twist. In particular,
`attractionModel` selects an **additional** force. Setting it to `none`
leaves the adhesion inside Wada intact.

**Check the sign before comparing scalars.** The vdW helpers return a
positive magnitude toward the partner. The JKR scalar is positive for
repulsion and multiplies the opposite unit vector. The linear contact
helper returns a vector already oriented for particle A. See
`Collider/interactions/pair_interactions.hpp` for the conversion to linear
and angular acceleration.

## Configure a material

These are settings to merge into an existing job. The input names are
case-sensitive. For amorphous carbon change only the material string to
`amorphousCarbon`.

```json
{
    "contactModel": "wada",
    "attractionModel": "none",
    "material": "quartz",
    "weld": false,
    "eta": -1
}
```

Choose temperature or an explicit speed for collision placement. Positive
`eta` requires long-range attraction. The supported Wada path uses unwelded
CPU particles. Setting `contactModel` alone inherits the template's `vdw`
selection, which is incompatible with Wada. Remove the retired `JKR` flag.
See @ref decco_configuration_defaults for all supported combinations.

### Values assigned by the current implementation

`Collider/jkr_initialization.hpp` defines the two presets. These values
describe the code revision. They are not universal constants for all
samples of either material.

| Quantity | `quartz` | `amorphousCarbon` | Units |
| --- | --- | --- | --- |
| Single-surface energy | 25 | 25 | erg/cm² |
| Young's modulus | 5.4e11 | 2.5e12 | dyn/cm² |
| Shear modulus | 2.30769e11 | 1.04167e12 | dyn/cm² |
| Poisson ratio | 0.17 | 0.20 | dimensionless |
| Density for generated spheres | 2.6 | 2.7 | g/cm³ |

`JKRpropertiesInit` copies a single preset to all particles. It reads the
tabulated shear modulus directly. `JKRreducedInit` combines the two surface
energies, giving 50 erg/cm² for either homogeneous pair. Do not double the
single-surface input before this sum. No interface correction is applied.

**Check where the masses came from.** New Wada particles use the preset
density when `setMass` runs. New linear particles use the job's `density`.
Loading an aggregate with `initialize_existing` retains its radii, masses
and inertias while rebuilding the material and pair properties. A material
change alone therefore does not rescale an imported aggregate. A checkpoint
continuation instead restores the saved state and validates compatibility.

## Reproduce a two-sphere calculation

Take two newly generated spheres of radius 1e-5 cm (0.1 micrometers)
with the same preset. The reduced radius is 5e-6 cm. The mass is that of
**one** sphere. The timestep calculation uses particle zero and packed
pair zero. Values are rounded for display.

| Quantity | Quartz | Amorphous carbon | Units |
| --- | --- | --- | --- |
| Monomer mass | 1.08909e-14 | 1.13097e-14 | g |
| Reduced Young's modulus | 2.78035e11 | 1.30208e12 | dyn/cm² |
| Stored reference radius `a0` | 5.02806e-7 | 3.00530e-7 | cm |
| Nonzero radius giving zero static normal load | 3.99078e-7 | 2.38531e-7 | cm |
| Signed break overlap | -8.76458e-9 | -3.13116e-9 | cm |
| Calibrated timestep | 3.55028e-12 | 2.16244e-12 | s |

For these inputs, the carbon case needs about **1.64 times as many steps**
to cover the same physical duration. This ratio describes the two-sphere
example. Imported masses, unequal radii and per-step costs can all change
a benchmark comparison.

### Why the stored radius and the zero-load radius differ

Three radii have distinct roles. `a0` sets stiffness and timestep scales.
`jkr::contact_radius` solves for the instantaneous radius from overlap.
The static zero-load radius is obtained by setting the undamped normal
force to zero. With the notation of @ref decco_math_jkr, the code uses

@f[
 a_0^3=\frac{9\pi\Gamma R^2}{E_*},\qquad
 F_J(a,0)=\frac{4E_*a^3}{3R}
          -4\sqrt{\frac{\pi E_*\Gamma}{2}}\,a^{3/2}.
@f]

Equating the two terms for positive @f$a@f$ and squaring gives

@f[
 a_{\mathrm{zero}}^3=\frac{9\pi\Gamma R^2}{2E_*}
 =\frac{a_0^3}{2},\qquad a_{\mathrm{zero}}=\frac{a_0}{\sqrt[3]{2}} .
@f]

For both example pairs, passing the stored `a0` to `jkr::force` with
zero normal speed returns approximately **+2.76045e-3 dyn**. The positive
sign means repulsion. This check evaluates the scalar helper directly.
It does not prescribe a replacement coefficient or establish which
physical convention should be used. A physics review should examine the
surface-energy convention across radius, force and energy together.

Track this radius discrepancy and the separate sliding-torque investigation
in @ref decco_jkr_followups.

## Trace a contact across saved frames

| Observation | Check in the implementation |
| --- | --- |
| A dry contact changes force at the same overlap | Compare the previous separation. Initialization uses loading stiffness. Equal or increasing separation selects unloading during integration. |
| The recorded spring energy exceeds the integrated branch work | The load uses half the overlap times stiffness. The recorded energy is twice the work along that fixed branch. See @ref decco_math_linear. |
| Attraction persists where the recorded vdW potential is flat | Both helpers receive the floored gap. Below the floor the force retains its limiting magnitude. See @ref decco_math_vdw. |
| A Wada pair is separated but still contributes | Check both stored directions and the signed break overlap. A fresh pair at the same gap contributes nothing. |
| A Wada pair has history but returns zero force | At exactly zero overlap or exactly the break overlap, integration skips the pair and retains its directions. A larger gap clears them. |
| Tangential terms change between two similar frames | Compare orientations and body-frame directions. Sliding can update directions before rolling. Twist uses only the current increment. See @ref decco_math_wada. |

For example, a quartz pair from the table with an existing bond can still
act at a gap of 5e-9 cm. The same gap exceeds the carbon pair's separation
limit. Inspect the previous contact state before drawing a conclusion from
positions alone. A saved trajectory can miss events between writes.

Use @ref decco_jkr_verification for short tests, collision profiles and
baseline comparisons. Use @ref restart_interactions to check which contact
records are restored on continuation.
