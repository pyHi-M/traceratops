# trace_sorter

**Reliability status**: `development`

```{eval-rst}
.. argparse::
   :ref: traceratops.trace_sorter.parse_arguments
   :prog: trace_sorter
```

## Sort traces

```
trace_sorter --input original_traces.ecsv --sort_by number_of_spots
```

Given a chromatin trace table, this script:
   - Sorts complete traces by either `number_of_spots` or `radius_of_gyration`.
   - Sorts in descending order by default; `--ascending` reverses that order.
   - Keeps every trace's rows together and preserves their internal order.
   - Saves to the path supplied with `--output`, or appends `_sorted` to the input basename.

## Classify spatial conformations

Use `--config` with a version 1.0 YAML file. The
{download}`exclusive example <conformations.example.yaml>` distinguishes four
mutually exclusive outcomes for two enhancer–promoter pairs.
The {download}`multiple-mode example <conformations.multiple.example.yaml>`
detects overlapping structural features, including both individual contacts
and their joint configuration. Replace the illustrative barcodes with the
ones used in your experiment. The same schema can describe CTCF-associated
contact patterns and candidate multiloop arrangements by listing the relevant
barcode pairs and constraining them within the same state.

```bash
trace_sorter --input traces.ecsv \
  --config conformations.example.yaml \
  --output classified_traces.ecsv --split_states
```

To assign overlapping state labels, run:

```bash
trace_sorter --input traces.ecsv \
  --config conformations.multiple.example.yaml \
  --output classified_traces.ecsv --split_states
```

### YAML version 1.0

- `format_version` must be the string `"1.0"`.
- `classification_mode` is optional. Use `exclusive` for mutually exclusive
  conformation categories. This is the default for existing files. Use
  `multiple` for overlapping structural features that can coexist in one trace.
- `distance_unit` accepts micrometer and nanometer spellings supported by
  traceratops, including `um`, `micron`, and `nm`. The input table's
  `xyz_unit` comment supplies the coordinate unit. Tables without that
  comment use the traceratops default of micrometers.
- `cutoff` is one finite positive number in `distance_unit`, shared by all pairs.
  Distances are Euclidean in three dimensions. A close pair has a distance at or
  below the cutoff and a far pair has a distance above it.
- `pairs` maps each pair name to two distinct integer barcodes.
- `states` maps each label to one or more conditions. All conditions must
  hold in the same trace. State names must be nonempty and contain no commas.
  The labels `incomplete`, `unclassified`, and `ambiguous` are reserved.

| Operator | YAML value | Condition |
| --- | --- | --- |
| `close` | Flat list of pair names | Every listed pair is close |
| `far` | Flat list of pair names | Every listed pair is far |
| `close_any` | List of nonempty pair lists | At least one pair is close in each group |
| `far_all` | List of nonempty pair lists | Every pair is far in each group |

Each grouped operator requires at least one group. Use quoted strings for
pair or state names that YAML would otherwise interpret as numbers or
booleans.

### Kit locus example

Download the {download}`Kit configuration <conformations.kit.example.yaml>`
to classify traces by a regulatory contact (`EP` or `E1P1`) and a putative
CTCF–promoter contact (`C1P` or `C2P`) at a cutoff of 150 nm. The `both`
state requires one close pair from each group:

```yaml
both:
  close_any:
    - [EP, E1P1]
    - [C1P, C2P]
```

The `regulatory_only` and `CTCF_P_only` states combine one `close_any` group
with one `far_all` group. The `neither` state requires all four distances
to be measurable and far.

```bash
trace_sorter --input traces.ecsv --config conformations.kit.example.yaml --split_states
```

### Missing measurements and overlapping states

A pair's distance is unknown if a barcode is absent, has masked or nonfinite
coordinates, or has multiple detections within the trace. With no localization
intensities available, the classifier follows `remove_duplicates_loc` and
excludes all detections of a duplicated barcode from distance measurements.
The output retains those rows.

A `close_any` group is true as soon as one measured pair is close,
false if all pairs are measured and far, and unknown otherwise. A
`far_all` group is false as soon as one measured pair is close, true if
all pairs are measured and far, and unknown otherwise. The existing
`close` and `far` operators are conjunctions of their pair conditions.

A state is false if any condition fails. It is unknown if none fails and
at least one is unknown. A state matches when all its constraints
pass, even if another state is unknown. With zero matches, both modes assign
`incomplete` if any state is unknown, or `unclassified` if every state is false.

In `exclusive` mode, a trace with one match receives that state name. Multiple
matches yield `ambiguous`, with all matching names listed in the summary.
In `multiple` mode, every matching state name is written to `label`, joined by
commas in YAML state order, for example `EP_close,E1P1_close,both_close`.
The order of state definitions affects only the order of names in this string.

### Outputs and downstream compatibility

Classification accepts native trace tables (`.ecsv` and ECSV-formatted
`.dat`). The combined output defaults to the input basename with
`_classified` appended. It preserves input rows, row order, coordinates,
identifiers, and metadata. The existing `label` column holds the trace-wide
assignment. `original_label` holds the previous row-level values, with a
numeric suffix added when that column name already exists. Native output
tables can be loaded directly by `ChromatinTraceTable.load` and downstream
traceratops commands that read ECSV trace tables.

With `--split_states`, the sorter writes one native table per observed state
or QC label. In multiple mode a trace appears in every split file for its
matching states, and every original row appears once in the combined table.
Split filenames append `__<state>` to the combined output's basename, with
percent encoding for characters such as slashes. Each split retains every
row of each selected trace, including its full combined label.
Use [trace_split_labels](trace_split_labels.md) to select individual state names
from comma-separated labels in a saved table.

The JSON sidecar appends `.summary.json` to the full output filename. It
records total traces, counts and fractions for configured and reserved labels,
usable detection counts per barcode, measurable distance counts per pair,
the matching states for each ambiguous trace ID, and the column containing the
previous labels. Fractions use all input traces as the denominator and are
zero for an empty table.

The summary includes `classification_mode`. In multiple mode,
`assignments` counts traces matching each individual state and
`multi_match_traces` counts traces matching at least two states. Individual
state counts can overlap, so their sum can exceed the total trace count and
the state fractions can sum to more than 100%. The `ambiguous` count is zero
in multiple mode.

Use [trace_pair_distances](trace_pair_distances.md) to export several
measured distances from each classified trace while carrying its labels
into a trace-level analysis table.
