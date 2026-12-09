import numpy as np
from astropy.table import MaskedColumn, Table

from traceratops.core.chromatin_trace_table import ChromatinTraceTable
from traceratops.trace_split_labels import has_label, split_trace_by_label


def test_split_labels_match_full_tokens_and_keep_masked_rows_in_complement():
    trace = ChromatinTraceTable()
    trace.data = Table(
        {
            "Trace_ID": list("abcdeff"),
            "label": MaskedColumn(
                [
                    "EP_close,E1P1_close",
                    "not_EP_close",
                    "EP_close",
                    "_, E1P1_close",
                    "EP_close",
                    "EP_close,E1P1_close",
                    "EP_close,E1P1_close",
                ],
                mask=[False, False, False, False, True, False, False],
            ),
        },
        meta={"comments": ["xyz_unit=micron"]},
    )
    matching, other = split_trace_by_label(trace, "EP_close")
    assert list(matching.data["Trace_ID"]) == list("acff")
    assert list(other.data["Trace_ID"]) == list("bde")
    assert matching.data.meta == other.data.meta == trace.data.meta

    matching, other = split_trace_by_label(trace, "E1P1_close")
    assert list(matching.data["Trace_ID"]) == list("adff")
    assert list(other.data["Trace_ID"]) == list("bce")
    assert has_label(b"_,EP_close", "EP_close")
    assert not has_label(None, "None")
    assert not has_label(np.ma.masked, "--")
    assert not has_label("", "")


def test_split_empty_table_preserves_columns():
    trace = ChromatinTraceTable()
    trace.initialize()
    matching, other = split_trace_by_label(trace, "EP_close")
    assert matching.data.colnames == other.data.colnames == trace.data.colnames
    assert len(matching.data) == len(other.data) == 0
