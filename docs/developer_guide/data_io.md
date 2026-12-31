# How Collider reads and saves a stage {#decco_data_guide}

A growth stage can end with a complete particle snapshot while the next integration step still depends on contact history and the random sequence. That distinction determines which entry point to use.

| Task | Start here | What the caller receives |
| --- | --- | --- |
| Inspect one save or convert a closed stage | decco::io::open_trajectory() | An owning reader for either schema |
| Load particles for another collision | `simulation_io::load_snapshot` in `Collider/simulation_io.cpp` | Particle arrays initialized from constants and the last frame |
| Write a new trajectory | decco::io::create_trajectory() | An owning writer awaiting its constants |
| Continue an interrupted v2 stage | `simulation_restart::resume` in `Collider/simulation_restart.cpp` | Restored simulation state and a writer on rank zero |
| Trace historical simulation output | `simulation_io::record_legacy` and DECCOData::Write() | Flat buffers dispatched to CSVHandler or HDF5Handler |

The @ref decco_data "data API" describes individual calls. The @ref decco_formats "file format reference" lists exact headers, shapes, units and offsets. This guide follows the decisions between those calls.

## How a filename selects a reader

A **format** selects CSV or HDF5 storage. A **schema** determines how to interpret the records. Changing a v2 stage from CSV to HDF5 preserves its explicit clock and particle identities. Changing it to legacy requires a decision about where to retain its step numbers.

Pass the primary trajectory path to decco::io::open_trajectory(). In data_io.cpp, the extension selects the format and decco::io::detect_schema() identifies a candidate schema. The diagram shows recognized paths.

@dot
digraph read_stage {
  graph [bgcolor="transparent", nodesep=0.28, ranksep=0.32, pad=0.09];
  node [shape=box, style="rounded,filled", fillcolor="#eef5fc", color="#416785", fontname="Helvetica", fontsize=11, margin="0.14,0.08"];
  edge [color="#415975", fontname="Helvetica", fontsize=10, arrowsize=0.62];
  start [label="open_trajectory(path)"];
  ext [shape=diamond,fillcolor="#fff1ce",label="Extension?"];
  csv [shape=diamond,fillcolor="#fff1ce",label="CSV suffix?"];
  h5 [shape=diamond,fillcolor="#fff1ce",label="/schema_version exists?"];
  legacy [label="open_legacy"];
  modern [label="open_v2_csv"];
  typed [label="open_v2_hdf5"];
  result [label="Reader for this stage",fillcolor="#dbf1ec"];
  start -> ext;
  ext -> csv [label=".csv"];
  ext -> h5 [label=".h5 or .hdf5"];
  csv -> modern [label="trajectory.csv"];
  csv -> legacy [label="simData.csv"];
  h5 -> legacy [label="no"];
  h5 -> typed [label="yes"];
  {rank=same;modern;legacy;typed;}
  modern -> result; legacy -> result; typed -> result;
}
@enddot

Both HDF5 schemas can be called `300_data.h5`. The presence of a root link named `schema_version` routes the file to the v2 reader, which checks its type and value. An unsupported version fails there. An HDF5 request in a CSV-only build fails before opening a dataset. For CSV, keep the primary suffix and the common prefix, including `RELAX`, when moving a stage.

For a new file, the caller supplies a decco::io::Layout. The factory checks the path against the requested format. Use decco::io::trajectory_name() to keep names consistent with discovery. Put the result in a fresh destination so an existing stage and its companions remain intact.

## Why legacy_io.cpp contains more functions than its header

The two factories in legacy_io.hpp return pointers to the public base classes. The concrete classes live in an anonymous namespace in legacy_io.cpp. A caller can invoke their overrides through the base interface without naming those classes. File-local helpers such as `parse` and `slice` serve only the implementation.

For example, consider the third save in a 300-particle legacy stage.

```cpp
#include "data/data_io.hpp"

auto read_third_save(const std::string& path)
{
    auto reader = decco::io::open_trajectory(path);
    return reader->read_frame(2);
}
```

The public method checks the ordinal before calling a private virtual method. The object created when the file was opened determines which implementation runs. The returned frame owns its particle data, so it survives destruction of the reader.

@dot
digraph legacy_dispatch {
  graph [bgcolor="transparent", nodesep=0.28, ranksep=0.32, pad=0.09];
  node [shape=box, style="rounded,filled", fillcolor="#eef5fc", color="#416785", fontname="Helvetica", fontsize=11, margin="0.14,0.08"];
  edge [color="#415975", fontname="Helvetica", fontsize=10, arrowsize=0.62];
  read [label="Reader::read_frame(i)"];
  check [label="Check ordinal against frame_count()"];
  csv [label="CsvReader::load_frame(i)"];
  h5 [label="H5Reader::load_frame(i)"];
  rows [label="Table::read at stored offsets"];
  slab [label="slice at flat element offsets"];
  decode [label="decode particles and optional energy"];
  valid [label="Validate IDs, particle count and time"];
  finish [label="Return an owning Frame",fillcolor="#dbf1ec"];
  read -> check;
  check -> csv [label="CSV object"]; check -> h5 [label="HDF5 object"];
  csv -> rows -> decode; h5 -> slab -> decode;
  decode -> valid -> finish;
}
@enddot

- **CSV.** `Table::index` checks the header and column count and remembers the start of each nonblank row. `Table::read` seeks to the third row and parses it. A malformed numeric field can surface during this read even if indexing succeeded.
- **HDF5.** `H5Reader` reads 3,300 particle values (11 per particle for 300 particles) starting at element 6,600 (start of third write). If diagnostics exist, it reads six more starting at element 12. The stored `writes` counter limits the visible rows. With no counter, the reader trims trailing records whose first coordinate is NaN.
- **Shared decoding.** `decode` calls decco::io::legacy_particle() for each eleven-value record. The record position provides the ID. Spin precedes velocity on disk. Time comes from the optional energy row, and the step remains unavailable.

On export, decco::io::Writer::append_frame() validates a snapshot before entering `LegacyWriter::store_frame`. That method recomputes spin magnitude and packs the values once. `CsvWriter::put` writes rows and `H5Writer::put` writes flat dataset slices. Both require time and energy together on every save or neither throughout.

## Which writer handles a running simulation?

See @ref decco_execution_guide for the calling sequence and a worked recovery example.

The CPU entry points `run` and `run_v2` in `Collider/simulation_runner.cpp` call the same integration loop. On a save, `simulation_io::record_frame` chooses the output path. This distinction matters when a change appears in converted data but has no effect on a running legacy job.

| Path | Code responsible for output |
| --- | --- |
| Legacy simulation | `Collider/simulation_io.cpp` packs particle and energy buffers. DECCOData.cpp dispatches them to data_csv.cpp or data_hdf5.cpp. |
| Legacy export from `decco_convert` | convert.cpp calls the shared writer factory. The packer and both concrete legacy writers live in legacy_io.cpp. |
| V2 CPU simulation | `Collider/simulation_restart.cpp` constructs snapshots from the live state. The selected writer in v2_csv.cpp or v2_hdf5.cpp stores them. |
| V2 export from `decco_convert` | The converter calls the same v2 writers directly. It has no live integrator state to checkpoint. |

The legacy simulation and export paths share column descriptions in data_metadata.cpp. Changing a legacy field requires checking both packers and the decoder in legacy_particle.hpp. For file inspection, avoid the automatic legacy restart search in data_discovery.cpp. A negative index can cause find_restart_point() to remove incomplete candidates.

## A v2 batch from memory to disk

A save ordinal counts stored snapshots. An integration step counts updates. With saves at steps 0, 100 and 173, the last ordinal is 2. The final save can fall between regular intervals.

At step zero on a fresh stage, the buffer commits immediately. Later saves enter the queue until the batch reaches `outputBufferFrames` or the stage ends. The default is 10. For the example above, step 100 waits in memory and step 173 commits both. Only the live state at step 173 supplies the contact history and engine state for that batch.

@dot
digraph commit_batch {
  graph [bgcolor="transparent", nodesep=0.28, ranksep=0.32, pad=0.09];
  node [shape=box, style="rounded,filled", fillcolor="#eef5fc", color="#416785", fontname="Helvetica", fontsize=11, margin="0.14,0.08"];
  edge [color="#415975", fontname="Helvetica", fontsize=10, arrowsize=0.62];
  save [label="FrameBuffer::record"];
  boundary [shape=diamond,fillcolor="#fff1ce",label="Step zero, final or batch full?"];
  keep [label="Buffer snapshot on rank zero"];
  sync [label="Check RNG agreement and gather pair history"];
  append [label="Append pending saves, then the live frame"];
  flush [label="Flush and record count and CSV lengths"];
  stage [label="Write and close temporary restart"];
  publish [label="Replace stage restart file",fillcolor="#dbf1ec"];
  save -> boundary;
  boundary -> keep [label="no"]; keep -> save [label="next save"];
  boundary -> sync [label="yes"];
  subgraph cluster_root {
    label="Rank zero"; labeljust="l"; fontname="Helvetica"; fontsize=11; color="#9badba"; style=rounded;
    append -> flush -> stage -> publish;
  }
  sync -> append;
}
@enddot

The first commit writes constants once. Each later commit appends pending snapshots in order before the live frame. Rank zero measures the CSV lengths after flushing. It then closes the temporary restart and renames it over the previous one. A separate completion marker such as `300_checkpoint.txt` records successful stage completion after the stage checks.

### What a reader can see

| Question | V2 CSV | V2 HDF5 |
| --- | --- | --- |
| Where is ordinal 2? | `CsvReader` seeks to the offset recorded for the third block of N particles. | `Tables::select` selects index 2 along the first axis of each time-dependent dataset. |
| Which energy belongs to it? | `load_energy` joins by increasing step and exact elapsed time. Skipped rows leave the optional value empty. | `/energy/present[2]` determines whether the five numeric fields are meaningful. |
| What bounds the data? | A normal read checks complete blocks to the end. A resume scan stops at the recorded byte lengths. | `/frame_count` limits reads even when the file reserves additional slots. A resume scan can select a shorter prefix. |

The v2 CSV and legacy CSV classes both use the name `CsvReader`. Their anonymous namespaces keep the types separate. Start in v2_csv.cpp for a block or clock mismatch, and in legacy_io.cpp for a wide-row mismatch.

## After an interrupted write

Suppose a run publishes a restart at step 100, then flushes step 200 and stops before renaming the next restart. The trajectory can contain step 200 while the last restorable state is still step 100. Choosing the last readable row would pair particle positions with the wrong contact history and random sequence.

@dot
digraph restore_stage {
  graph [bgcolor="transparent", nodesep=0.28, ranksep=0.32, pad=0.09];
  node [shape=box, style="rounded,filled", fillcolor="#eef5fc", color="#416785", fontname="Helvetica", fontsize=11, margin="0.14,0.08"];
  edge [color="#415975", fontname="Helvetica", fontsize=10, arrowsize=0.62];
  read [label="Read restart into temporary state"];
  valid [shape=diamond,fillcolor="#fff1ce",label="Ranks agree on valid state?"];
  matching [shape=diamond,fillcolor="#fff1ce",label="Saved boundary matches?"];
  error [label="Restore prior RNG and report failure",fillcolor="#fce3dc"];
  mode [shape=diamond,fillcolor="#fff1ce",label="Completed stage?"];
  done [label="Keep read-only",fillcolor="#dbf1ec"];
  csv [label="Resize both growing CSV files"];
  h5 [label="Reset HDF5 frame_count"];
  next [label="Resume with retained save count",fillcolor="#dbf1ec"];
  read -> valid;
  valid -> matching [label="yes"]; valid -> error [label="no"];
  matching -> error [label="no"]; matching -> mode [label="yes"];
  mode -> done [label="yes"]; mode -> csv [label="no, CSV"]; mode -> h5 [label="no, HDF5"];
  csv -> next; h5 -> next;
}
@enddot

For completed stages, the boundary check includes the final frame count. For interrupted stages it allows additional rows beyond the checkpoint.

Each rank saves its previous engine before attempting restoration. All ranks must parse the restart successfully and agree on the restored engine. Rank zero uses decco::io::verify_boundary() in resume.hpp to compare dimensions, step, time, particle constants, group labels, positions, velocities and spins. The comparison uses exact values. It excludes energy and does not revalidate the entire simulation history.

For an interrupted CSV stage, decco::io::resume_csv() shortens the trajectory and energy files to the recorded lengths. HDF5 recovery resets the logical count. Rows beyond it can remain allocated. A completed stage must have the expected count and final integration position. Collider can recover it as the next target without reopening it for append.

Preserve the original files when diagnosing recovery. A failed validation restores the previous random engine. That safeguard cannot undo a filesystem failure halfway through resizing two files. See [CPU restart and buffering](../simulation_restart.md) and [Random state](../random_state.md).

## Where to make a change

- **Add a persisted quantity.** Define its units and whether it varies by particle or save in data_io.hpp. Trace its producer and consumer in Collider, then update both v2 backends. Decide how to recognize older files and how legacy conversion should handle an unrepresentable value. Update the file reference and analysis readers.
- **Add a storage format.** Implement the reader and writer hooks, register the primary suffix and factories in data_io.cpp, and teach Collider discovery and the converter about the new name. If the format supports continuation, define how it validates and retains a committed prefix.
- **Change the save schedule.** Start in `Collider/simulation_runner.cpp`. Keep save ordinals separate from integration steps. Test an irregular final interval and a partial batch. When converting an irregular legacy schedule, use the explicit timeline described in [Stage conversion](../data_conversion.md).

From the repository root, `bash VerificationTesting/unit_tests.sh data` runs the data I/O, restart, stage I/O and conversion checks. To cover HDF5 with a separate object directory, use `make -C Collider HDF5_TEST=1 OBJDIR=objs_h5 check-data-io check-restart check-stage-io check-conversion`.

## Browse the private implementations

The standard Doxygen configuration hides anonymous namespaces. For a separate developer build that includes the private classes and HDF5 declarations, run the following from the repository root. The definitions apply only to Doxygen.

```bash
{
    cat Doxyfile
    echo
    echo 'OUTPUT_DIRECTORY = docs_build/data-internals'
    echo 'EXTRACT_ANON_NSPACES = YES'
    echo 'PREDEFINED += HDF5_ENABLE'
} | doxygen -
```

Open `docs_build/data-internals/html/index.html` and follow the file links to distinguish identically named types. Graphviz renders the flowcharts.
