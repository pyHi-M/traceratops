# trace_pair_distances

Export distances measured for several barcode pairs in the same chromatin
trace. The resulting table preserves which distances were measured together
and which were unavailable. It can serve as input to subsequent analyses of
co-occurring contacts, relative distances, and the effect of complete-case
selection.

## Inputs and pair selection

Supply a native trace table (`.ecsv` or ECSV-formatted `.dat`). Each
`Trace_ID` must identify exactly one trace within the input file. Use
distinct identifiers across acquisitions before merging them. Masked or
empty identifiers are rejected.

Use `--pairs` with the same
{download}`version 1.0 YAML example used by plot_pwd_cdf <../plot/pwd_cdf_pairs.example.yaml>`.
The file contains the string `format_version: "1.0"` and a `pairs` mapping
from names to two distinct integer barcode IDs. Named distance columns
follow YAML order. For example:

```yaml
format_version: "1.0"
pairs:
  EP: [5, 15]
  E1P1: [6, 14]
  EP1: [5, 14]
  E1P: [6, 15]
```

Alternatively, `--barcode_subset 5 6 14 15` generates the six unordered
pairs in the supplied order, with names such as `5-6` and `6-15`.
Supply at least two distinct integer IDs. Pair names cannot match output
column names, and `tie` is reserved when using `--closest_pair`.

## Examples

Extract named pairs in nanometers, or generate all pairs in a barcode subset:

```bash
trace_pair_distances --input traces.ecsv --pairs pwd_cdf_pairs.example.yaml \
  --output pair_distances.ecsv --distance_unit nm
trace_pair_distances --input traces.ecsv --barcode_subset 5 6 14 15
```

From a repository checkout, try a bundled experimental table:

```bash
trace_pair_distances --input test/data/trace_filter/IN/trace_3D_barcode_KDtree_ROI-5.ecsv \
  --barcode_subset 10 13 14 --output output/demo_pair_distances.ecsv
```

Write complete traces only, or find the closest requested candidate pair.
Use named pairs to restrict the comparison to the interactions of interest:

```bash
trace_pair_distances --input traces.ecsv --pairs pwd_cdf_pairs.example.yaml \
  --output complete_distances.ecsv --complete_only
trace_pair_distances --input traces.ecsv --pairs pwd_cdf_pairs.example.yaml \
  --output closest_distances.ecsv --closest_pair
```

Preserve labels by passing the output of `trace_sorter`. Add replicates
with a CSV containing `Trace_ID,replicate`:

```bash
trace_pair_distances --input classified_traces.ecsv \
  --pairs pwd_cdf_pairs.example.yaml
trace_pair_distances --input classified_traces.ecsv \
  --pairs pwd_cdf_pairs.example.yaml --replicates replicates.csv
```

```text
Trace_ID,replicate
trace_001,rep1
trace_002,rep1
trace_003,rep2
```

The CSV must assign every input trace exactly once, including any traces
that complete-case filtering would remove. Rows can appear in any order.

## Output table

The output is an Astropy ECSV analysis table with one row per trace, in
first-appearance order. Unless `--output` specifies a path, the filename
appends `_pair_distances.ecsv` to the input stem.

| Column | Meaning |
| --- | --- |
| `Trace_ID` | Original trace identifier |
| One column per pair | 3D Euclidean distance with an Astropy unit |
| `n_pairs_valid`, `n_pairs_missing` | Measurable and unavailable requested distances |
| `complete` | All requested pairs are measurable, regardless of detection at other barcodes |
| `label` | If present in the input, the consistent row label, including comma-separated labels |
| `replicate` | Explicit CSV assignment, when supplied |
| `closest_pair`, `closest_distance` | Optional closest candidate name and distance for a complete trace |

The ECSV header records the analysis format version, source filename,
distance unit, pair definitions, and filtering and closest-pair settings.
Load the result with Astropy and pandas:

```python
from astropy.table import Table

data = Table.read("pair_distances.ecsv", format="ascii.ecsv").to_pandas()
complete = data[data["complete"]]
delta_d = complete["EP"] - complete["E1P1"]
```

Positive differences indicate that E1P1 is closer than EP.

## Missing measurements and closest pairs

A distance is available when both requested barcodes have one usable
localization with finite, unmasked coordinates. Duplicate detections make
the corresponding barcode unavailable. Missing distances are NaN, and
measured zero distances are valid. Output units default to micrometers.
The coordinate unit comes from the native trace table.

By default, all traces are retained. `--complete_only` selects from the
same measured table. Missing or inconsistent row labels produce a masked
output label. A trace with a mix of valid and missing labels counts as
inconsistent. Labels are carried through as supplied, without interpreting
their tokens.

Closest-pair assignment is available only for complete traces, and
compares only the requested pairs. Exact ties receive the label `tie` and
retain the minimum distance. Incomplete traces have a masked winner and
a NaN closest distance. No tolerance is applied for near-ties.

## Quality control and compatibility

The accompanying `.ecsv.summary.json` reports the input and output
filenames, settings, counts of input and retained traces, completeness,
per-pair missing and measurable counts and fractions, traces with no
measurements, and inconsistent labels when applicable. All QC counts
except `output_traces` describe the input before filtering. Closest-pair
fractions use complete traces as the denominator and include ties.
Fractions with a zero denominator are reported as zero.

Distances use the same measurement and unit conventions as
[trace_sorter](trace_sorter.md) and [plot_pwd_cdf](../plot/plot_pwd_cdf.md).
An exported distance equal to the classifier cutoff is close. Compare
cutoffs in the same unit, applying the same conversion to both values
when testing exact floating-point boundaries. To reproduce a marginal CDF
from the exported table, use the unfiltered distances for each pair and
exclude NaNs. The command processes native trace tables and reports
descriptive measurements, with replicate identities supplied explicitly.

## Command reference

```{eval-rst}
.. argparse::
   :ref: traceratops.trace_pair_distances.parse_arguments
   :prog: trace_pair_distances
```
