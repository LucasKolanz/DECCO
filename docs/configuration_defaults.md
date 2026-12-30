# How Collider resolves job settings {#decco_configuration_defaults}

Edit `default_files/default_input.json` to change optional settings for new jobs.
The annotated `default_input_verbose.json` is a reference. Collider reads only
the strict JSON template. Keep the backward compatibility warning in the
`_comment` array. All top-level keys starting with an underscore are metadata.

## From job input to simulation state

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
and Wada requires a supported `material`. With the supplied defaults, the
following example selects an eight-particle growth job with a fixed seed.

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
| `wada` | `none` | JKR normal adhesion and Wada tangential forces, without additional attraction |

Other combinations currently raise an input error. For Wada, also specify
`"material": "quartz"` or `"material": "amorphousCarbon"`. Use unwelded CPU
particles. Existing JKR verification job names and command-line options remain
available for comparing results with previous runs.

Remove the retired `JKR` key when preparing new jobs. An old false value is
inert. An old true value raises an error to prevent accidental spring runs.
Only the verification comparator interprets the old baseline flag when
checking equivalent settings against new results.
