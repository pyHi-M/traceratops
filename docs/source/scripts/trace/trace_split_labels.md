# trace_split_labels

Split a native trace table into rows that carry a requested label and rows
that lack it. The command matches complete, comma-separated tokens and
ignores surrounding whitespace in each token. For example, `EP_close`
matches `EP_close,E1P1_close`, while `not_EP_close` goes to the complementary
output. Empty or masked values also go to the complementary output.

This supports labels from [trace_sorter](trace_sorter.md) and
[trace_assign_mask](trace_assign_mask.md).

```bash
trace_split_labels --input classified.ecsv --label EP_close
```

This writes `classified_EP_close.ecsv` and `classified_not:EP_close.ecsv`.
If all rows of a trace share the same label, its rows stay together.

```{eval-rst}
.. argparse::
   :ref: traceratops.trace_split_labels.parse_arguments
   :prog: trace_split_labels
```
