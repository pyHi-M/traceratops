# Localization

- Merge ([localization_merge](localization/localization_merge.md))
- Collect files ([collect_files](localization/collect_files.md))
- Analyze localization QC ([localization_analyzer](localization/localization_analyzer.md))

```{toctree}
:maxdepth: 1
:hidden:

localization/localization_merge
localization/collect_files
localization/localization_analyzer
```


## Spotiflow confidence in pyHiM localization tables

Localization tables now append `spotiflow_probability` (float) after the existing
columns. It stores the model heatmap score associated with a Spotiflow detection;
it is not a calibrated biological probability. StarDist/thresholding detections
use NaN. SNR, flux and all other metrics retain their existing meanings. The
chromatin trace table schema is unchanged.

The localization ECSV reader and append helper upgrade older localization tables
with NaN for this column. Mixed old/new tables can be combined without inventing
scores. Existing quality filters continue to operate on their original metrics;
no probability threshold is enabled automatically in traceratops. pyHiM handles
the Spotiflow detection threshold before localization export.

pyHiM exports Gaussian-refined coordinates in the primary localization table and
retains Spotiflow's native learned subpixel coordinates in a companion audit ECSV,
linked by the same `Buid` for exported detections. Confidence is available directly
in the primary table; reading the audit file is optional for routine tracing.
