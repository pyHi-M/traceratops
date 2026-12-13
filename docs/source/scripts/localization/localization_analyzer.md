# localization_analyzer

**Reliability status**: `development`

```{eval-rst}
.. argparse::
   :ref: traceratops.localization_analyzer.parse_arguments
   :prog: localization_analyzer
```

## Output Files

The script generates:

1. `localization_distribution_fluxes.[format]`: Localization quality-control plot generated when `--output_file` is omitted.

2. `[output_file].[format]`: Localization quality-control plot generated at the custom output root or filename selected with `--output_file`.

## Examples

Create the default PNG output, `localization_distribution_fluxes.png`:

```bash
localization_analyzer \
    --localization_file localizations_3D_barcode.ecsv
```

Choose an explicit output file:

```bash
localization_analyzer \
    --localization_file localizations_3D_barcode.ecsv \
    --output_file qc/localization_qc.png
```

Save the plot as SVG:

```bash
localization_analyzer \
    --localization_file localizations_3D_barcode.ecsv \
    --output_file qc/localization_qc \
    --format svg
```

## Notes

### What it does

`localization_analyzer` loads one localization table and generates a quality-control
summary plot for the detected barcode localizations. The plot includes:

- SNR distribution per barcode.
- SNR versus z-position scatter plot, colored by object class.
- Number of detections per barcode.
- Roundness versus skew scatter plot, colored by barcode.

The input table is read with `LocalizationTable.load`, so the script supports the
same localization formats as the localization table reader. Use `.ecsv` for
localization tables; legacy `.dat` files still load for now but emit a
deprecation warning because support will be discontinued in a future traceratops
release. `.4dn` files are also supported.


- `--localization_file` is required.
- `--format` accepts `png` or `svg` and defaults to `png`.
- When `--output_file` is omitted, the output is named
  `localization_distribution_fluxes.<format>`.
- If `--output_file` includes an extension, it is replaced by the selected
  `--format` value.


## Spotiflow confidence

```bash
localization_analyzer -L Localizations.ecsv -o quality.png \
  --spotiflow_probability_min 0.8 --spotiflow_missing drop
```

Confidence filtering is optional and disabled by default. When enabled, the
analyzer saves `quality_filtered_localizations.ecsv`. Existing quality plots
are computed from the selected rows, and `quality_spotiflow_probability.png`
shows per-barcode finite score distributions and the inclusive minimum cutoff.
Use `--spotiflow_missing keep` (default) to retain unscored/StarDist rows or
`drop` to require finite confidence. Omit the cutoff to inspect the complete
score distributions before choosing a threshold. Empty/unscored groups are
annotated; their probabilities are not inferred from SNR.
