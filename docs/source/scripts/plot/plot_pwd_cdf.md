# plot_pwd_cdf

Empirical cumulative distribution functions show how spatial distances vary
across measured alleles or traces. They let you compare enhancer–promoter
distances with neighboring barcode distances across the full observed range.

For barcode pair (i, j), the empirical CDF at distance r is

```{math}
\widehat{F}_{ij}(r)=\frac{\#\{d_{ij} \le r\}}{n_{\mathrm{valid}}}.
```

The curve jumps at each distinct observed distance and includes all ties in
that jump. The 0.5 level describes the median. If the curve stays at 0.5 over
an interval, the sample median is the midpoint of that interval under the
linear percentile convention used by the summary. A jump can also cross 0.5
without landing exactly on it.

## Inputs and pair selection

- **PWD matrix** — use a `.npy` stack from `trace_to_matrix` with shape
  `(barcodes, barcodes, observations)`. Supply its headerless
  `*_uniqueBarcodes.ecsv` axis file with `--barcodes`. Integer IDs must
  follow the original axis order. Whitespace and comma delimiters are accepted.
  The upper triangle supplies one distance per observation, independent of the
  order of IDs within a selected pair. Values are assumed to be in micrometers
  unless you pass `--input_unit nm`.
- **Native trace table** — pass a native `.ecsv` or ECSV-formatted `.dat`
  input without an axis file. The tool measures one 3D distance per trace
  using its `xyz_unit` metadata, defaulting to micrometers. An absent or
  duplicated barcode or a masked or nonfinite XYZ value makes a pair unavailable
  in that trace. These are the same localization rules as in the conformation
  classifier. Previously built matrices retain the duplicate handling and any
  thresholding used during their construction.

Select named pairs with the {download}`example YAML <pwd_cdf_pairs.example.yaml>`.
The standalone schema has two keys, `format_version` (the string `"1.0"`)
and `pairs` (a mapping from names to two distinct integer barcode IDs). It
uses the classifier's pair syntax. For example:

```yaml
format_version: "1.0"
pairs:
  EP: [5, 15]
  E1P1: [6, 14]
```

Alternatively, `--barcode_subset 5 6 14 15` analyzes every pair among those
IDs. An ID absent from a matrix axis is an input error. In a trace table, an
absent barcode contributes missing observations.

## Examples

```bash
plot_pwd_cdf --input experiment_PWDscMatrix.npy \
  --barcodes experiment_uniqueBarcodes.ecsv \
  --pairs pwd_cdf_pairs.example.yaml --output output/cdf \
  --output_format pdf --median_markers

plot_pwd_cdf --input traces.ecsv --barcode_subset 5 6 14 15 \
  --distance_unit nm --xlim 50 800 --plot_pairs 5-15 6-14
```

`--output` specifies a path prefix and creates any missing output directories.
The default prefix appends `_pwd_cdf` to the input stem. The available figure
formats are PNG, PDF, and SVG. Output distances and plot limits use `um` by
default. `--xlim` changes only the plotted distance range, and the probability
axis always runs from 0 to 1. The tool calculates every requested pair and
suppresses figures with more than 12 drawable curves by default. Use
`--plot_pairs` to select curves explicitly, or `--no_plot` for tables only.

From a repository checkout, you can try the command on the bundled matrix:

```bash
plot_pwd_cdf --input test/data/plot_him_matrix/IN/bc_4_cells_4.npy \
  --barcodes test/data/plot_him_matrix/IN/bc_4_unique.csv \
  --barcode_subset 1 3 13 --output output/demo_cdf
```

## Outputs and interpretation

- `<prefix>_cdf.ecsv` stores one row per distinct distance and group, with the
  pair name, both barcode IDs, distance, cumulative probability, valid count,
  scope, and replicate label. Probabilities apply at the recorded distances.
- `<prefix>_summary.ecsv` stores one row per pair and group, with valid and
  missing counts, median, p10, p25, p75, p90, and mean. Percentiles use linear
  interpolation. Both tables record distance units.

NaN and infinite values count as missing. Zero is a valid distance, and
negative finite distances are rejected. Pairs without valid measurements
have no CDF rows, retain their summary row, and report NaN for their distance
statistics. The CDF uses every valid observed distance, including values
outside the plot limits.

## Replicates

Use `--replicates labels.csv` to add per-replicate rows alongside pooled rows.
For a matrix, the CSV has one header, `replicate`, and one data row per matrix
slice in slice order. For a trace table, use headers `Trace_ID,replicate` and
one row per trace ID, in any order. Use `--plot_replicates` to overlay dashed
replicate curves on solid pooled curves.

The pooled distribution weights each valid observation equally, so
replicates with more observations contribute more. Per-replicate curves show
variation in the observed distributions. They do not estimate
between-experiment uncertainty or infer biological replicate identities.

## Command reference

```{eval-rst}
.. argparse::
   :ref: traceratops.plot_pwd_cdf.parse_arguments
   :prog: plot_pwd_cdf
```

Use [trace_pair_distances](../trace/trace_pair_distances.md) with the same
pair YAML to export the distances together with their trace identifiers.
