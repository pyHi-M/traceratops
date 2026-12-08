# plot_compare2matrices

**Reliability status**: `development`

Compare single-cell pairwise-distance (PWD) matrices from [trace_to_matrix](../trace/trace_to_matrix.md).
Barcode IDs must refer to the same genomic loci in both datasets.

## Barcode matching

Each input is a NumPy array with shape `(barcodes, barcodes, traces)` and
an associated barcode file containing one integer ID per axis position.
The comparison retains the IDs present in both datasets in the order they
appear in input 1. It selects and reorders both barcode axes of each matrix
before calculating ensemble maps or applying normalization. Every trace
keeps its original position, and missing distances stay NaN.

Supply barcode files in one of three ways.

- Omit barcode options to discover each file next to its input matrix.
  For `Traces_example_Matrix_PWDscMatrix.npy`, the expected file is
  `Traces_example_Matrix_uniqueBarcodes.ecsv` in the same directory.
- Use `-U1` and `-U2` to give each input its own barcode file. This works
  with custom filenames and with files stored elsewhere.
- Use `-U` for the legacy shared-file mode when the two matrices already
  have identical barcode identities in identical order. The list length
  must match both matrices.

The console reports the source and path of each barcode file, the input
and final shapes, the excluded IDs, and the final barcode order. The
comparison requires at least two common barcodes.

`--shuffle` takes zero-based positions in the matched axis and applies the
same selection and order to both datasets. A pair passed to `--normalize`
uses zero-based positions in the original input 1 axis. The script tracks
the corresponding IDs through matching and shuffling and reports an error
if either ID is excluded. Maximum normalization uses the matched data.

In proximity mode, `--matrix_norm_mode n_cells` (the default) divides
counts by the total number of traces in each input. `nonNANs` divides by
the number of traces with a distance for that pair and yields NaN when
there are no observations. Rank-sum comparisons with an empty sample
yield NaN. Ratios use the base-2 logarithm of input 1 divided by the
normalized input 2.

## Examples

Compare inputs that share a barcode axis using the legacy option.

```bash
plot_compare2matrices -T1 control.npy -T2 treatment.npy \
  -U shared_uniqueBarcodes.ecsv -O plots
```

Compare inputs with different barcode sets using separate barcode files.

```bash
plot_compare2matrices -T1 control.npy -T2 treatment.npy \
  -U1 control_uniqueBarcodes.ecsv -U2 treatment_uniqueBarcodes.ecsv \
  --dist_calc_mode proximity --matrix_norm_mode nonNANs -O proximity_plots
```

Compare SMC3-AID DMSO and LDB1-AID auxin using automatic discovery.
Substitute the filenames generated from your trace files.

```bash
plot_compare2matrices \
  -T1 Traces_SMC3-AID_DMSO_Matrix_PWDscMatrix.npy \
  -T2 Traces_LDB1-AID_auxin_Matrix_PWDscMatrix.npy \
  -O plots_SMC3_DMSO_vs_LDB1_auxin
```

## Output files

The mixed and Wilcoxon NumPy files use the exact axis order in
`Fig_[input1]_uniqueBarcodes.ecsv`. The axis file follows the
`trace_to_matrix` convention of one integer per line. Each run overwrites
files of the same name that it generates. Use separate output folders to
keep results from different comparisons or analysis modes.

| File in the output directory | Contents |
| --- | --- |
| `Fig_[input1]_[mode]_[matrix_norm_mode]_[c_max].[format]` | Ensemble plot for input 1 |
| `Fig_[input2]_[mode]_[matrix_norm_mode]_[c_max].[format]` | Ensemble plot for input 2. If the two input basenames match, the second plot adds `_dataset2` after the input name. |
| `Fig_[input1]_difference.[format]` | Difference or log-ratio plot |
| `Fig_[input1]_mixed_matrix.[format]` and `Fig_[input1]_mixed_matrix.npy` | Input 1 in the upper triangle and input 2 in the lower triangle |
| `Fig_[input1]_Wilcoxon.[format]` and `Fig_[input1]_Wilcoxon.npy` | Log10 rank-sum p-values for median and KDE modes |
| `Fig_[input1]_uniqueBarcodes.ecsv` | Final barcode axis for the comparison |

## Command-line reference

```{eval-rst}
.. argparse::
   :ref: traceratops.plot_compare2matrices.parse_arguments
   :prog: plot_compare2matrices
```
