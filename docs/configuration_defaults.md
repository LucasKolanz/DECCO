# How Collider resolves job settings {#decco_configuration_defaults}

For a first growth run and a collision using its saved stages, see @ref decco_user_guide.

Edit `default_files/default_input.json` to change optional settings for new jobs.
The annotated `default_input_verbose.json` is a reference. Collider reads only
the strict JSON template. Keep the backward compatibility warning in the
`_comment` array. All top-level keys starting with an underscore are metadata.

## From job input to simulation state

See @ref decco_startup_guide for constructor selection, mode-specific setup
and the choice between a fresh stage and checkpoint continuation.

@dot
digraph settings {
  graph [bgcolor="transparent", nodesep=0.25, ranksep=0.33, pad=0.1];
  node [shape=box, style="rounded,filled", fillcolor="#eef5fc", color="#416785", fontname="Helvetica", fontsize=11, margin="0.14,0.08"];
  edge [color="#415975", fontname="Helvetica", fontsize=10, arrowsize=0.62];
  defaults [label="Read shared defaults once per process"];
  job [label="Read this job's input.json"];
  choose [shape=diamond, fillcolor="#fff1ce", label="Optional key in job?"];
  explicit [label="Use supplied value"];
  inherit [label="Use shared setting"];
  check [label="Validate and derive quantities"];
  stage [label="Initialize the stage",fillcolor="#dbf1ec"];
  defaults -> choose;
  job -> choose;
  choose -> explicit [label="yes"];
  choose -> inherit [label="no"];
  explicit -> check;
  inherit -> check;
  check -> stage;
}
@enddot

Each top-level job key replaces its template entry. Explicit zero, false and empty
strings remain available for validation. A null value never requests inheritance.
For example, a job supplying `scaleBalls` but omitting `h_min` uses the new
radius scale times the template gap fraction. Radius sampling uses `lnSigma`
only for a lognormal distribution. The connectivity retry limit is
`maxConnectedFails`. The v2 batch size `outputBufferFrames` counts saved frames.

Provide `simType` and a real `output_folder` explicitly for a top-level job.
Growth requires an appropriate `N`, relaxation requires a positive `relaxIndex`,
and Wada requires a supported `material`. Use `BPCA` for single-monomer growth.
Fixed `BAPA` with `M=1` is rejected. See @ref decco_collision_guide for mixed sizes.
With the supplied defaults, this example selects an eight-particle growth
job with a fixed seed.

```json
{
    "simType": "BPCA",
    "output_folder": "/tmp/decco-example/",
    "N": 8,
    "seed": 101,
    "v_custom": "1.0",
    "dataSchema": "v2",
    "dataFormat": "csv"
}
```

The legacy workflow can reopen the output directory to read job settings.
Keep the job's `input.json` in its output directory, as the job generators do.
The ordinary empty and particle-count constructors do no file I/O. Direct
C++ callers that skip parsing must supply their own physical inputs. An
unconfigured group has a single-frame buffer and a one-attempt retry limit.

## Running a copied binary

The Collider makefile records the absolute template path from the build checkout.
The process reads its contents at runtime. Editing values takes effect on the
next launch without recompilation. If a compute node cannot access that checkout,
point the executable at a complete copy of the template before launching.

```bash
export DECCO_DEFAULT_INPUT=/shared/decco/default_files/default_input.json
```

The verification job generators and comparison report paths honor the same
override. Use an absolute path so a change of working directory is harmless.

## Reproducing a previous job

Collider leaves the source `input.json` unchanged. Preserve a complete job
configuration or archive the matching defaults alongside sparse input before
changing the template. A restart restores checkpointed state, but some settings
still come from the configuration. In particular, changing defaults can affect
older jobs with omitted settings. The verification generators materialize
the merged settings when preparing new jobs. The comparison tools interpret
missing `lnSigma` and `maxConnectedFails` in historical verification inputs as
0.2 and 10, respectively. Explicit changes to these values remain visible.

## Interaction models

Choose both settings together. A missing key inherits its own value from the
defaults file. The supplied defaults select the first row.

| contactModel | attractionModel | Physics |
|---|---|---|
| `linearHysteretic` | `vdw` | Linear hysteretic spring, rolling and sliding friction, and van der Waals attraction |
| `linearHysteretic` | `none` | Linear hysteretic contact with rolling and sliding friction only |
| `wada` | `none` | JKR normal adhesion and Wada tangential forces, without additional attraction |

Other combinations currently raise an input error. For Wada, also specify
`"material": "quartz"` or `"material": "amorphousCarbon"`. Use unwelded CPU
particles. Existing JKR verification job names and command-line options remain
available for comparing results with previous runs. See @ref decco_contact_reference
for preset values and @ref decco_jkr_verification for the supported test profiles.

Remove the retired `JKR` key when preparing new jobs. An old false value is
inert. An old true value raises an error to prevent accidental spring runs.
Only the verification comparator interprets the old baseline flag when
checking equivalent settings against new results.

### Interaction parameters in C++

`Ball_group_attributes::interactions` holds the model selection in `models`
and the scalar settings in `linear`, `wada` and `vdw`. Read the table relative
to `attrs.interactions`. The JSON keys also apply to older linear jobs.

| JSON input | C++ member | Interpretation |
|---|---|---|
| `contactModel`, `attractionModel` | `models.contact_model`, `models.attraction_model` | Validated model pair |
| `cor` | `linear.coefficient_of_restitution` | Dry normal speed ratio |
| `u_s`, `u_r` | `linear.sliding_friction`, `linear.rolling_friction` | Kinetic friction coefficients |
| `maxOverlap` | `linear.max_overlap_fraction` | Fraction used in stiffness and timestep calibration |
| `kConsts` | `linear.stiffness_prefactor` | Input multiplied by (4πρ/3) / maxOverlap² |
| `kin`, `kout` | `linear.loading_stiffness`, `linear.unloading_stiffness` | Current stiffnesses in dyn/cm |
| `material` | `wada.material` | Material for JKR particle properties |
| `Ha` | `vdw.hamaker_constant` | Hamaker constant in erg |
| `h_min` | `vdw.min_effective_separation` | Surface gap in cm after multiplication by scaleBalls |

For example, with `scaleBalls = 2e-5` cm and `h_min = 0.125`, the effective
gap limit is 2.5e-6 cm. Changing this limit leaves the stiffness prefactor
unchanged. The attraction can still affect timestep selection.

The Wada model keeps its fixed rolling threshold and normal damping ratios in
`WadaParameters`. Initialization uses zero normal damping and integration uses
0.0132. The sliding threshold depends on the particle pair and is computed
during contact evaluation.

### CPU model selection

See @ref decco_interaction_guide to trace these settings through a simulation.

After input parsing, `simulation_workflow::run` calls `interactions::dispatch`
once per job. The selected C++ type carries both models through the legacy or
v2 workflow. Growth stages, retries and resumed trajectories use that same
type for integration. The timestep loop calls the specialized force kernel
directly. An independent call to a standalone runner selects its own model.

Initialization, storage checks, timestep calibration and checkpoint I/O still
use the model settings as needed. A legacy job that rereads a different model
pair fails before integration. A v2 restart must match the saved model pair.

### When Collider checks a model

`InteractionModels::capabilities()` defines which model pairs have an
implementation, which storage they need and where they can run.

| Model pair | CPU particles | CPU welded groups | GPU particles |
|---|---|---|---|
| Linear hysteretic with vdW | Yes | Yes | Yes |
| Linear hysteretic without attraction | Yes | Yes | No |
| Wada without additional attraction | Yes | No | No |

The GPU path also requires legacy output and does not support welded motion.
A positive `eta` sets the collision speed using long-range potential energy.
Wada's intrinsic adhesion cannot supply that energy scale. With
`attractionModel = none`, leave `eta` disabled and use `v_custom` or temperature.

For dry linear contact, Collider ignores `Ha` and `h_min`. Nonoverlapping
pairs exert no force and contribute no energy. Overlapping pairs retain the
existing linear spring energy and friction laws. The collapse speed is zero
and only the elastic force sets the timestep. For automatic calibration at
rest, a reference speed of 1 cm/s sets the stiffness without changing particle
velocities. Wada retains its existing collapse-speed estimate.

Collider checks a top-level job before creating the simulation. It reads
source aggregate metadata separately because the new job can use a different
contact model. Checks that require calibrated stiffness or allocated pair
storage run after those values become available.

For Wada, a one-particle projectile can be prepared and merged. Calibrating
a Wada timestep requires at least one pair with positive equilibrium contact
radius, reduced radius and combined surface energy.
