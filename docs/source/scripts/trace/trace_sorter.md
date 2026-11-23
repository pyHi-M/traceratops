# trace_sorter

**Reliability status**: `development`

```{eval-rst}
.. argparse::
   :ref: traceratops.trace_sorter.parse_arguments
   :prog: trace_sorter
```

## Example

```
trace_sorter --input original_traces.ecsv --sort_by number_of_spots
```

Given a chromatin trace table, this script:
   - Sorts complete traces by either `number_of_spots` or `radius_of_gyration`.
   - Sorts in descending order by default; `--ascending` reverses that order.
   - Keeps every trace's rows together and preserves their internal order.
   - Saves to the path supplied with `--output`, or appends `_sorted` to the input basename.

## Classify spatial conformations

Use `--config` with a {download}`version 1.0 YAML file <conformations.example.yaml>`
to assign one conformation per trace. The example distinguishes four outcomes
for two enhancer–promoter pairs. Replace the illustrative barcodes with the
ones used in your experiment. The same schema can describe CTCF-associated
contact patterns and candidate multiloop arrangements by listing the relevant
barcode pairs and constraining them within the same state.

```bash
trace_sorter --input traces.ecsv \
  --config conformations.example.yaml \
  --output classified_traces.ecsv --split_states
```

### YAML version 1.0

- `format_version` must be the string `"1.0"`.
- `distance_unit` accepts micrometer and nanometer spellings supported by
  traceratops, including `um`, `micron`, and `nm`. The input table's
  `xyz_unit` comment supplies the coordinate unit. Tables without that
  comment use the traceratops default of micrometers.
- `cutoff` is one finite positive number in `distance_unit`, shared by all pairs.
  Distances are Euclidean in three dimensions. A close pair has a distance at or
  below the cutoff and a far pair has a distance above it.
- `pairs` maps each pair name to two distinct integer barcodes.
- `states` maps each label to one or both of `close` and `far`, each a list
  of pair names. Each state needs at least one constraint. All constraints in a
  matching state must hold in the same trace. Pair names omitted from a state
  impose no constraint on it. Use quoted strings for names that YAML would
  otherwise interpret as numbers or booleans. The labels `incomplete`,
  `unclassified`, and `ambiguous` are reserved.

### Missing measurements and overlapping states

A pair's distance is unknown if a barcode is absent, has masked or nonfinite
coordinates, or has multiple detections within the trace. With no localization
intensities available, the classifier follows `remove_duplicates_loc` and
excludes all detections of a duplicated barcode from distance measurements.
The output retains those rows.

A state is false if any of its measurable constraints fails. It is unknown if
none fails and at least one is unknown. A trace receives its sole matching
state when every constraint in that state passes. Multiple matches yield
`ambiguous`, with all matching state names listed in the summary. With zero
matches, a trace receives `incomplete` if any state is unknown, or
`unclassified` if every state is false. YAML ordering has no effect.

### Outputs and downstream compatibility

Classification accepts native trace tables (`.ecsv` and ECSV-formatted
`.dat`). The combined output defaults to the input basename with
`_classified` appended. It preserves input rows, row order, coordinates,
identifiers, and metadata. The existing `label` column holds the trace-wide
assignment. `original_label` holds the previous row-level values, with a
numeric suffix added when that column name already exists. Native output
tables can be loaded directly by `ChromatinTraceTable.load` and downstream
traceratops commands that read ECSV trace tables.

With `--split_states`, the sorter also writes one native table for each
observed label, including observed QC labels. Split filenames append
`__<label>` to the combined output's basename, with percent encoding for
characters such as slashes. Split tables retain every row of each selected trace.

The JSON sidecar appends `.summary.json` to the full output filename. It
records total traces, counts and fractions for configured and reserved labels,
usable detection counts per barcode, measurable distance counts per pair,
the matching states for each ambiguous trace ID, and the column containing the
previous labels. Fractions use all input traces as the denominator and are
zero for an empty table.
