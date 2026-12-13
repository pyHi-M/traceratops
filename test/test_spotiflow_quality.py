"""Confidence selection, CLI controls and sparse barcode plots."""

import numpy as np
import pytest
from astropy.table import Table

from traceratops.core.chromatin_trace_table import ChromatinTraceTable
from traceratops.core.localization_table import (
    LocalizationTable,
    spotiflow_selection,
)


def sample_table():
    return Table(
        {
            "Buid": ["a", "b", "c", "d"],
            "Barcode #": [1, 1, 2, 3],
            "spotiflow_probability": [0.2, 0.8, np.nan, 0.9],
            "snr": [2.0, 3.0, 4.0, 5.0],
            "zcentroid": [1.0, 2.0, 3.0, 4.0],
            "object_class": [1, 1, 1, 1],
            "roundness": [1.0, 1.0, 1.0, 1.0],
            "skew": [0.0, 0.0, 0.0, 0.0],
        }
    )


def test_score_filter_and_missing_policy():
    table = sample_table()
    np.testing.assert_array_equal(
        spotiflow_selection(table, 0.8), [False, True, True, True]
    )
    np.testing.assert_array_equal(
        spotiflow_selection(table, 0.8, "drop"), [False, True, False, True]
    )
    np.testing.assert_array_equal(
        spotiflow_selection(table, 0, "drop"), [True, True, False, True]
    )
    old = table.copy()
    old.remove_column("spotiflow_probability")
    assert spotiflow_selection(old, 0.8).all()
    assert not spotiflow_selection(old, 0.8, "drop").any()
    assert spotiflow_selection(table).all()


def test_trace_filter_matches_uuid_and_unknown_policy():
    trace = ChromatinTraceTable()
    trace.data = Table({"Spot_ID": ["a", "b", "c", "d", "unmatched"]})
    trace.filter_by_spotiflow_probability(sample_table(), 0.8)
    assert list(trace.data["Spot_ID"]) == ["b", "c", "d", "unmatched"]
    trace.filter_by_spotiflow_probability(sample_table(), 0.8, "drop")
    assert list(trace.data["Spot_ID"]) == ["b", "d"]


@pytest.mark.parametrize(
    "script", ["trace_filter", "localization_analyzer", "localization_merge"]
)
def test_cli_confidence_options(script):
    import importlib

    parser = importlib.import_module("traceratops." + script).parse_arguments()
    extra = ["-L", "input.ecsv"] if script == "localization_analyzer" else []
    args = parser.parse_args(
        extra + ["--spotiflow_probability_min", "0", "--spotiflow_missing", "drop"]
    )
    assert args.spotiflow_probability_min == 0
    assert args.spotiflow_missing == "drop"
    for value in ("nan", "-0.1", "1.1"):
        with pytest.raises(SystemExit):
            parser.parse_args(extra + ["--spotiflow_probability_min", value])


@pytest.mark.parametrize("kind", ["mixed", "missing", "empty", "constant"])
def test_probability_plots_handle_sparse_data(tmp_path, kind):
    table = sample_table()
    if kind == "missing":
        table.remove_column("spotiflow_probability")
    if kind == "empty":
        table = table[:0]
    if kind == "constant":
        table["spotiflow_probability"] = [0.8] * 4
    output = tmp_path / (kind + ".png")
    LocalizationTable().plot_spotiflow_probability_distribution(
        table, output, minimum=0.8
    )
    assert output.stat().st_size > 0


def test_analyzer_filters_and_exports(tmp_path):
    from traceratops.localization_analyzer import run

    path = tmp_path / "input.ecsv"
    sample_table().write(path, format="ascii.ecsv")
    output = tmp_path / "quality.png"
    run(
        {
            "localization_file": str(path),
            "output_file": str(output),
            "format": "png",
            "spotiflow_probability_min": 0.8,
            "spotiflow_missing": "drop",
        }
    )
    filtered = Table.read(
        tmp_path / "quality_filtered_localizations.ecsv", format="ascii.ecsv"
    )
    assert list(filtered["Buid"]) == ["b", "d"]
    assert (tmp_path / "quality_spotiflow_probability.png").exists()


def test_merge_filters_single_input(tmp_path):
    from traceratops.localization_merge import run

    path = tmp_path / "input.ecsv"
    sample_table().write(path, format="ascii.ecsv")
    run(
        {
            "outputFolder": str(tmp_path),
            "output_file": "merged.ecsv",
            "loc_files": [str(path)],
            "spotiflow_probability_min": 0.8,
            "spotiflow_missing": "drop",
        }
    )
    filtered = Table.read(tmp_path / "merged.ecsv", format="ascii.ecsv")
    assert list(filtered["Buid"]) == ["b", "d"]
    assert (tmp_path / "merged_spotiflow_probability.png").exists()


def test_trace_filter_cli_exports_matching_localizations(tmp_path):
    import subprocess
    import sys
    from pathlib import Path

    trace = Table.read(
        Path(__file__).parent / "data/trace_filter/IN/one_trace_four_spots.ecsv",
        format="ascii.ecsv",
    )
    trace_path = tmp_path / "Trace.ecsv"
    trace.write(trace_path, format="ascii.ecsv")
    localizations = sample_table()
    localizations["Buid"] = list(map(str, trace["Spot_ID"]))
    localizations["spotiflow_probability"] = [0.2, 0.9, np.nan, 0.85]
    local_path = tmp_path / "Localizations.ecsv"
    localizations.write(local_path, format="ascii.ecsv")
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "traceratops.trace_filter",
            "--input",
            str(trace_path),
            "--localization_file",
            str(local_path),
            "--spotiflow_probability_min",
            ".8",
            "--spotiflow_missing",
            "drop",
            "--n_barcodes",
            "1",
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    kept = Table.read(tmp_path / "Trace_filtered.ecsv", format="ascii.ecsv")
    expected = {str(trace["Spot_ID"][1]), str(trace["Spot_ID"][3])}
    assert set(map(str, kept["Spot_ID"])) == expected
    saved = Table.read(
        tmp_path / "Trace_filtered_localizations.ecsv", format="ascii.ecsv"
    )
    assert set(map(str, saved["Buid"])) == expected
    assert (
        tmp_path
        / "Trace_filtered_localization_distribution_fluxes_spotiflow_probability.png"
    ).exists()
