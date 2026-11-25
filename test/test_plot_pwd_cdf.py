from pathlib import Path

import numpy as np
import pytest
from astropy.table import Table

from traceratops.core.chromatin_trace_table import (
    ChromatinTraceTable,
    save_table_to_ecsv,
)
from traceratops.plot_pwd_cdf import (
    empirical_cdf,
    extract_matrix_distances,
    load_barcode_axis,
    load_pairs,
    main,
)

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "docs/source/scripts/plot/pwd_cdf_pairs.example.yaml"


def test_empirical_cdf_ties_quantiles_and_missing():
    distance, probability, valid, missing, quantiles, mean = empirical_cdf(
        [4, 0, 2, 2, np.nan, np.inf, -np.inf]
    )
    np.testing.assert_array_equal(distance, [0, 2, 4])
    np.testing.assert_allclose(probability, [0.25, 0.75, 1])
    assert (valid, missing) == (4, 3)
    np.testing.assert_allclose(quantiles, [0.6, 1.5, 2, 2.5, 3.4])
    assert mean == 2


def test_empty_ecdf_and_invalid_distance():
    distance, probability, valid, missing, quantiles, mean = empirical_cdf(
        [np.nan, np.inf]
    )
    assert distance.size == probability.size == valid == 0
    assert missing == 2
    assert np.isnan(quantiles).all() and np.isnan(mean)
    with pytest.raises(ValueError, match="nonnegative"):
        empirical_cdf([1, -1])


def test_existing_matrix_fixture_axis_order():
    directory = ROOT / "test/data/plot_him_matrix/IN"
    matrix = np.load(directory / "bc_4_cells_4.npy")
    barcodes = load_barcode_axis(directory / "bc_4_unique.csv")
    pairs = {"reversed": (999, 1), "next": (3, 13)}
    result = extract_matrix_distances(matrix, barcodes, pairs)
    np.testing.assert_array_equal(result["reversed"], matrix[0, 3, :])
    np.testing.assert_array_equal(result["next"], matrix[1, 2, :])
    with pytest.raises(ValueError, match="Unknown barcode"):
        extract_matrix_distances(matrix, barcodes, {"bad": (1, 404)})
    with pytest.raises(ValueError, match="shape"):
        extract_matrix_distances(matrix[:, :, 0], barcodes, pairs)


@pytest.mark.parametrize(
    "contents",
    [
        "pairs: {x: [1, 2]}",
        'format_version: "2.0"\npairs: {x: [1, 2]}',
        'format_version: "1.0"\npairs: {x: [1, 1]}',
        'format_version: "1.0"\npairs: {x: [1, true]}',
        'format_version: "1.0"\npairs: {x: [1, 2], x: [3, 4]}',
        'format_version: "1.0"\npairs: {}',
        'format_version: "1.0"\npairs: [',
        'format_version: "1.0"\npairs: {x: [1, 2]}\nstates: {}',
    ],
)
def test_invalid_yaml(tmp_path, contents):
    path = tmp_path / "pairs.yaml"
    path.write_text(contents)
    with pytest.raises(ValueError):
        load_pairs(path)


def read_outputs(prefix):
    return tuple(
        Table.read(f"{prefix}_{suffix}.ecsv", format="ascii.ecsv")
        for suffix in ("cdf", "summary")
    )


def test_matrix_cli_multiple_pairs_units_xlim_and_replicates(tmp_path, monkeypatch):
    matrix = np.full((4, 4, 5), np.nan)
    matrix[0, 2, :] = [100, 300, 100, 500, np.inf]
    matrix[0, 1, :] = [100, np.nan, np.nan, 200, 300]
    matrix[1, 3, :] = [50, 75, 100, 125, 150]
    source = tmp_path / "pwd.npy"
    np.save(source, matrix)
    axis = tmp_path / "barcodes.csv"
    axis.write_text("15,6,5,14\n")
    replicates = tmp_path / "replicates.csv"
    replicates.write_text("replicate\nA\nA\nB\nB\nB\n")

    arguments = [
        "plot_pwd_cdf",
        "--input",
        str(source),
        "--barcodes",
        str(axis),
        "--pairs",
        str(EXAMPLE),
        "--input_unit",
        "nm",
        "--replicates",
        str(replicates),
    ]
    default = tmp_path / "plain"
    zoom = tmp_path / "nested" / "zoom"
    monkeypatch.setattr("sys.argv", [*arguments, "--output", str(default), "--no_plot"])
    main()
    monkeypatch.setattr(
        "sys.argv",
        [
            *arguments,
            "--output",
            str(zoom),
            "--output_format",
            "pdf",
            "--xlim",
            "0.12",
            "0.31",
            "--median_markers",
            "--plot_replicates",
            "--plot_pairs",
            "EP",
        ],
    )
    main()

    for suffix in ("cdf", "summary"):
        assert (
            Path(f"{default}_{suffix}.ecsv").read_bytes()
            == Path(f"{zoom}_{suffix}.ecsv").read_bytes()
        )
    assert (zoom.with_suffix(".pdf")).read_bytes().startswith(b"%PDF")
    cdf, summary = read_outputs(zoom)
    assert str(cdf["distance"].unit) == str(summary["median"].unit) == "um"
    pooled = (cdf["pair_name"] == "EP") & (cdf["scope"] == "pooled")
    np.testing.assert_allclose(cdf["distance"][pooled], [0.1, 0.3, 0.5])
    np.testing.assert_allclose(cdf["cumulative_probability"][pooled], [0.5, 0.75, 1])
    assert list(cdf["n_valid"][pooled]) == [4, 4, 4]
    ep = summary[(summary["pair_name"] == "EP") & (summary["scope"] == "pooled")][0]
    assert ep["median"] == pytest.approx(0.2)
    assert ep["n_missing"] == 1
    replicate_b = summary[
        (summary["pair_name"] == "EP") & (summary["replicate"] == "B")
    ][0]
    assert (replicate_b["n_valid"], replicate_b["n_missing"]) == (2, 1)
    empty = summary[summary["pair_name"] == "neighboring_1"]
    assert list(empty["n_valid"]) == [0, 0, 0]
    assert list(empty["n_missing"]) == [5, 2, 3]
    assert np.isnan(empty["median"]).all()
    assert "neighboring_1" not in cdf["pair_name"]


def test_trace_input_metadata_and_replicate_id_mapping(tmp_path, monkeypatch):
    trace_table = ChromatinTraceTable(xyz_unit="nm")
    trace_table.data = Table(
        {
            "Trace_ID": ["r2", "r1", "r1", "r2", "r2"],
            "Barcode #": [5, 5, 15, 15, 15],
            "x": [0, 0, 0, 0, 0],
            "y": [0, 0, 0, 0, 0],
            "z": [0, 0, 250, 200, 300],
        },
        meta={"comments": ["xyz_unit=nm"]},
    )
    source = tmp_path / "traces.ecsv"
    save_table_to_ecsv(trace_table.data, source)
    replicates = tmp_path / "labels.csv"
    replicates.write_text("Trace_ID,replicate\nr2,second\nr1,first\n")
    monkeypatch.setattr(
        "sys.argv",
        [
            "plot_pwd_cdf",
            "--input",
            str(source),
            "--barcode_subset",
            "5",
            "15",
            "--replicates",
            str(replicates),
        ],
    )
    main()
    prefix = tmp_path / "traces_pwd_cdf"
    cdf, summary = read_outputs(prefix)
    np.testing.assert_allclose(cdf["distance"], [0.25, 0.25])
    assert summary[summary["replicate"] == "first"]["n_valid"][0] == 1
    assert summary[summary["replicate"] == "second"]["n_missing"][0] == 1
    assert prefix.with_suffix(".png").read_bytes().startswith(b"\x89PNG")


def test_large_selection_outputs_all_pairs_without_figure(tmp_path, monkeypatch):
    source = tmp_path / "matrix.npy"
    np.save(source, np.ones((6, 6, 2)))
    axis = tmp_path / "barcodes.ecsv"
    np.savetxt(axis, np.arange(1, 7), fmt="%d")
    monkeypatch.setattr(
        "sys.argv",
        [
            "plot_pwd_cdf",
            "--input",
            str(source),
            "--barcodes",
            str(axis),
            "--barcode_subset",
            "1",
            "2",
            "3",
            "4",
            "5",
            "6",
            "--distance_unit",
            "nm",
        ],
    )
    main()
    prefix = tmp_path / "matrix_pwd_cdf"
    cdf, summary = read_outputs(prefix)
    assert len(cdf) == len(summary) == 15
    np.testing.assert_array_equal(cdf["distance"], np.full(15, 1000))
    assert not prefix.with_suffix(".png").exists()


def test_no_valid_matrix_measurements_still_produce_readable_outputs(
    tmp_path, monkeypatch
):
    source = tmp_path / "missing.npy"
    np.save(source, np.full((2, 2, 3), np.nan))
    axis = tmp_path / "barcodes.ecsv"
    np.savetxt(axis, [5, 15], fmt="%d")
    monkeypatch.setattr(
        "sys.argv",
        [
            "plot_pwd_cdf",
            "--input",
            str(source),
            "--barcodes",
            str(axis),
            "--barcode_subset",
            "5",
            "15",
        ],
    )
    main()
    prefix = tmp_path / "missing_pwd_cdf"
    cdf, summary = read_outputs(prefix)
    assert len(cdf) == 0
    assert cdf["n_valid"].dtype.kind == "i"
    assert list(summary["n_missing"]) == [3]
    assert np.isnan(summary["median"][0])
    assert prefix.with_suffix(".png").is_file()


def test_cli_protects_trace_input_from_output_collision(tmp_path, monkeypatch):
    source = tmp_path / "trace_cdf.ecsv"
    table = ChromatinTraceTable()
    table.initialize()
    save_table_to_ecsv(table.data, source)
    before = source.read_bytes()
    monkeypatch.setattr(
        "sys.argv",
        [
            "plot_pwd_cdf",
            "--input",
            str(source),
            "--barcode_subset",
            "1",
            "2",
            "--output",
            str(tmp_path / "trace"),
            "--no_plot",
        ],
    )
    with pytest.raises(SystemExit) as error:
        main()
    assert error.value.code == 2
    assert source.read_bytes() == before
