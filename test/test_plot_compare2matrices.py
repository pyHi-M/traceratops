import os
import subprocess
import sys

import matplotlib.pyplot as plt
import numpy as np
import pytest
from scipy.stats import ranksums

from traceratops import plot_compare2matrices as compare
from traceratops.core import plotting_functions
from traceratops.core.him_matrix_operations import (
    calculate_ensemble_pwd_matrix,
    match_pwd_barcodes,
)
from traceratops.core.io_manager import load_barcode_axis


def pwd_matrix(barcodes, n_traces=8, dtype=np.float64):
    matrix = np.full((len(barcodes), len(barcodes), n_traces), np.nan, dtype=dtype)
    for i, first in enumerate(barcodes):
        for j in range(i + 1, len(barcodes)):
            low, high = sorted((first, barcodes[j]))
            values = low / 10 + high / 100 + np.arange(n_traces) / 1000
            matrix[i, j] = matrix[j, i] = values
    return matrix


@pytest.mark.parametrize(
    ("barcodes1", "barcodes2", "common"),
    [
        ([1, 2, 3, 4, 5], [1, 3, 4, 5], [1, 3, 4, 5]),
        ([1, 2, 3, 4, 5], [5, 3, 1, 4, 2], [1, 2, 3, 4, 5]),
        ([1, 2, 3, 4, 5], [3, 4, 5, 6, 7], [3, 4, 5]),
        ([1, 2, 3, 4], [2, 3, 4, 5], [2, 3, 4]),
        ([5, 3, 1, 4], [1, 3, 5, 6], [5, 3, 1]),
    ],
)
def test_matches_both_axes_in_dataset1_order(barcodes1, barcodes2, common):
    first = pwd_matrix(barcodes1)
    second = pwd_matrix(barcodes2)
    aligned1, aligned2, barcodes = match_pwd_barcodes(
        first, barcodes1, second, barcodes2
    )
    assert barcodes == common
    expected = pwd_matrix(common)
    np.testing.assert_equal(aligned1, expected)
    np.testing.assert_equal(aligned2, expected)


def test_identical_lists_keep_original_matrices_and_ensemble_results():
    barcodes = [5, 1, 4]
    first = pwd_matrix(barcodes)
    second = pwd_matrix(barcodes, n_traces=12)
    aligned1, aligned2, common = match_pwd_barcodes(first, barcodes, second, barcodes)
    assert aligned1 is first
    assert aligned2 is second
    assert common == barcodes
    keep = ~np.eye(len(barcodes), dtype=bool)
    for matrix in (aligned1, aligned2):
        median, _ = calculate_ensemble_pwd_matrix(
            matrix, 1, range(matrix.shape[2]), mode="median"
        )
        np.testing.assert_equal(median[keep], np.median(matrix[keep], axis=1))
        assert np.isnan(np.diag(median)).all()


def test_preserves_trace_order_dtype_and_missing_observations():
    first = pwd_matrix([1, 2, 3, 4], n_traces=7, dtype=np.float32)
    second = pwd_matrix([4, 1, 3], n_traces=3)
    first[0, 2, [1, 5]] = first[2, 0, [1, 5]] = np.nan
    second[0, 2, :] = second[2, 0, :] = np.nan
    aligned1, aligned2, common = match_pwd_barcodes(
        first, [1, 2, 3, 4], second, [4, 1, 3]
    )
    assert common == [1, 3, 4]
    for matrix, original, indices in (
        (aligned1, first, [0, 2, 3]),
        (aligned2, second, [1, 2, 0]),
    ):
        assert matrix.shape == (3, 3, original.shape[2])
        assert matrix.dtype == original.dtype
        for i, original_i in enumerate(indices):
            for j, original_j in enumerate(indices):
                np.testing.assert_equal(matrix[i, j], original[original_i, original_j])


@pytest.mark.parametrize(
    ("shape1", "barcodes1", "barcodes2", "message"),
    [
        ((2, 2, 1), [1, 2], [3, 4], "0 common barcodes"),
        ((2, 2, 1), [1, 2], [2, 3], "1 common barcodes"),
        ((2, 2, 1), [1, 1], [1, 2], "duplicate barcode"),
        ((2, 2, 1), [1], [1, 2], "barcode list length"),
        ((2, 2, 1), [1, 2.5], [1, 2], "must be integers"),
        ((2, 3, 1), [1, 2], [1, 2], "square barcode axes"),
        ((2, 2), [1, 2], [1, 2], "expected a 3D PWD matrix"),
    ],
)
def test_rejects_invalid_matrices_and_axes(shape1, barcodes1, barcodes2, message):
    with pytest.raises(ValueError, match=message):
        match_pwd_barcodes(np.zeros(shape1), barcodes1, np.zeros((2, 2, 1)), barcodes2)


@pytest.mark.parametrize(
    ("contents", "message"),
    [
        ("1\n1\n", "duplicate IDs"),
        ("1\n2.5\n", "integer IDs"),
        ("1\nnan\n", "integer IDs"),
    ],
)
def test_rejects_invalid_barcode_file_ids(tmp_path, contents, message):
    path = tmp_path / "barcodes.ecsv"
    path.write_text(contents, encoding="utf-8")
    with pytest.raises(ValueError, match=message):
        load_barcode_axis(path)


def test_shuffle_and_normalization_follow_the_same_barcode_pair():
    barcodes1 = [1, 2, 3, 4, 5]
    barcodes2 = [5, 1, 4, 3]
    first, second = pwd_matrix(barcodes1), pwd_matrix(barcodes2)
    aligned1, aligned2, common, mode = compare.comparison_axes(
        first, barcodes1, second, barcodes2, "3,0,1", "0,2"
    )
    assert common == [5, 1, 3]
    assert mode == "1,2"
    np.testing.assert_equal(aligned1, pwd_matrix(common))
    np.testing.assert_equal(aligned2, pwd_matrix(common))
    for shuffle, mode in ((0, "0,1"), ("3,0,1", "0,3")):
        with pytest.raises(ValueError, match="--normalize requires barcode.*excluded"):
            compare.comparison_axes(first, barcodes1, second, barcodes2, shuffle, mode)
    with pytest.raises(ValueError, match="distinct zero-based positions"):
        compare.comparison_axes(first, barcodes1, second, barcodes2, "1,1", "none")


def render_ensembles(tmp_path, matrices, barcodes, mode, norm_mode="n_cells"):
    args = compare.parse_arguments().parse_args(
        [
            "-T1",
            "first.npy",
            "-T2",
            "second.npy",
            "--dist_calc_mode",
            mode,
            "--matrix_norm_mode",
            norm_mode,
            "--proximity_threshold",
            "0.1435",
        ]
    )
    params = compare.create_dict_args(args)
    return [
        compare.gets_ensemble_matrix(params, matrix, barcodes, str(tmp_path / name))
        for matrix, name in zip(matrices, ("first", "second"))
    ]


def test_ground_truth_comparisons_and_barcode_specific_perturbation(
    tmp_path, monkeypatch
):
    plt.switch_backend("Agg")
    # Keep the real numerical workflows, capture the arrays handed to the renderer.
    plots = {}

    def capture(matrix, barcode_names, cm_title, **kwargs):
        assert barcode_names == [1, 3, 4, 5]
        plots[cm_title] = matrix.copy()

    monkeypatch.setattr(plt, "savefig", lambda *args, **kwargs: None)
    monkeypatch.setattr(plotting_functions, "plot_single_matrix", capture)
    barcodes1 = [1, 2, 3, 4, 5]
    barcodes2 = [5, 1, 4, 3]
    first, second, common = match_pwd_barcodes(
        pwd_matrix(barcodes1), barcodes1, pwd_matrix(barcodes2), barcodes2
    )
    np.testing.assert_equal(first, second)
    output = str(tmp_path / "comparison")
    off_diagonal = ~np.eye(len(common), dtype=bool)
    for mode in ("median", "KDE", "proximity"):
        m1, m2 = render_ensembles(tmp_path, (first, second), common, mode)
        np.testing.assert_equal(m1, m2)
        assert np.isfinite(m1[off_diagonal]).all()
        plotting_functions.plot_matrix_difference(m1, m2, common, ratio=False)
        np.testing.assert_equal(plots["difference"][off_diagonal], 0)
        plotting_functions.plot_matrix_difference(m1, m2, common, ratio=True)
        defined = off_diagonal & (m1 != 0)
        assert defined.any()
        np.testing.assert_equal(plots["log(ratio)"][defined], 0)
        np.testing.assert_equal(plots["log(ratio)"][off_diagonal & ~defined], np.nan)
        plotting_functions.plot_mixed_matrix(m1, m2, common, outputFileName=output)
        np.testing.assert_equal(np.load(output + "_mixed_matrix.npy"), m1)

    plotting_functions.plot_Wilcoxon_matrix(
        first, second, common, outputFileName=output
    )
    np.testing.assert_equal(np.load(output + "_Wilcoxon.npy")[off_diagonal], 0)

    modified = pwd_matrix(barcodes2)
    i, j = barcodes2.index(1), barcodes2.index(4)
    modified[i, j] += 0.4
    modified[j, i] += 0.4
    first, second, common = match_pwd_barcodes(
        pwd_matrix(barcodes1), barcodes1, modified, barcodes2
    )
    m1, m2 = render_ensembles(tmp_path, (first, second), common, "median")
    plotting_functions.plot_matrix_difference(m1, m2, common, ratio=False)
    i, j = common.index(1), common.index(4)
    expected = np.zeros(m1.shape)
    expected[i, j] = expected[j, i] = -0.4
    np.testing.assert_allclose(
        plots["difference"][off_diagonal], expected[off_diagonal]
    )
    plotting_functions.plot_mixed_matrix(m1, m2, common, outputFileName=output)
    mixed = np.load(output + "_mixed_matrix.npy")
    assert mixed[i, j] == m1[i, j]
    assert mixed[j, i] == m2[j, i]

    plotting_functions.plot_Wilcoxon_matrix(
        first, second, common, outputFileName=output
    )
    expected[i, j] = expected[j, i] = np.log10(
        ranksums(first[i, j], second[i, j]).pvalue
    )
    result = np.load(output + "_Wilcoxon.npy")
    assert result[i, j] < -2
    np.testing.assert_allclose(result[off_diagonal], expected[off_diagonal])


def test_missing_pair_and_proximity_denominators(tmp_path, monkeypatch):
    plt.switch_backend("Agg")
    monkeypatch.setattr(plt, "savefig", lambda *args, **kwargs: None)
    first, second = pwd_matrix([9, 1, 4, 3], 8), pwd_matrix([4, 3, 1], 4)
    first[1, 2] = first[2, 1] = [0.1, 0.1, 0.3, np.nan, np.nan, np.nan, np.nan, np.nan]
    second[2, 0] = second[0, 2] = [0.1, 0.3, np.nan, np.nan]
    first[2, 3] = first[3, 2] = np.nan
    second[0, 1] = second[1, 0] = np.nan
    first, second, common = match_pwd_barcodes(first, [9, 1, 4, 3], second, [4, 3, 1])
    for mode in ("median", "KDE"):
        m1, m2 = render_ensembles(tmp_path, (first, second), common, mode)
        assert np.isnan(m1[1, 2]) and np.isnan(m2[1, 2])
    for norm_mode, expected in (
        ("n_cells", (2 / 8, 1 / 4)),
        ("nonNANs", (2 / 3, 1 / 2)),
    ):
        m1, m2 = render_ensembles(
            tmp_path, (first, second), common, "proximity", norm_mode
        )
        assert (m1[0, 1], m2[0, 1]) == expected
        if norm_mode == "nonNANs":
            assert np.isnan(m1[1, 2]) and np.isnan(m2[1, 2])
        else:
            assert m1[1, 2] == m2[1, 2] == 0
    assert np.isnan(plotting_functions.Wilcoxon_matrix(first, second, common)[1, 2])


def write_input(tmp_path, name, barcodes):
    matrix_path = tmp_path / f"{name}_Matrix_PWDscMatrix.npy"
    barcode_path = tmp_path / f"{name}_Matrix_uniqueBarcodes.ecsv"
    np.save(matrix_path, pwd_matrix(barcodes))
    np.savetxt(barcode_path, barcodes, fmt="%d")
    return matrix_path, barcode_path


@pytest.mark.parametrize(
    ("mode", "distance_mode"),
    [
        ("shared", "median"),
        ("separate", "median"),
        ("automatic", "median"),
        ("automatic", "proximity"),
    ],
)
def test_cli_outputs_and_barcode_labels(tmp_path, mode, distance_mode):
    first, axis1 = write_input(tmp_path, "first", [11, 42, 56, 73])
    second_barcodes = [11, 42, 56, 73] if mode == "shared" else [73, 99, 56, 11]
    second, axis2 = write_input(tmp_path, "second", second_barcodes)
    original_files = {path: path.read_bytes() for path in (first, axis1, second, axis2)}
    common = [11, 42, 56, 73] if mode == "shared" else [11, 56, 73]
    options = {
        "shared": ["-U", str(axis1)],
        "separate": ["--uniqueBarcodes1", str(axis1), "-U2", str(axis2)],
        "automatic": [],
    }
    output = tmp_path / "plots"
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "traceratops.plot_compare2matrices",
            "-T1",
            str(first),
            "-T2",
            str(second),
            "-O",
            str(output),
            "--output_format",
            "svg",
            "--dist_calc_mode",
            distance_mode,
            "--proximity_threshold",
            "2.0",
            *options[mode],
        ],
        env={**os.environ, "MPLBACKEND": "Agg"},
        capture_output=True,
        text=True,
        check=True,
    )
    assert str(axis1) in result.stdout
    if mode != "shared":
        assert str(axis2) in result.stdout
    assert (
        "automatically discovered" if mode == "automatic" else "explicit"
    ) in result.stdout
    assert f"Common barcode order: {common}" in result.stdout
    prefix = f"Fig_{first.stem}"
    figures = [
        f"{prefix}_{distance_mode}_n_cells_0.0.svg",
        f"Fig_{second.stem}_{distance_mode}_n_cells_0.0.svg",
        f"{prefix}_difference.svg",
        f"{prefix}_mixed_matrix.svg",
    ]
    axis_output = output / f"{prefix}_uniqueBarcodes.ecsv"
    mixed_output = output / f"{prefix}_mixed_matrix.npy"
    wilcoxon_output = output / f"{prefix}_Wilcoxon.npy"
    outputs = [axis_output.name, mixed_output.name]
    if distance_mode == "median":
        figures.append(f"{prefix}_Wilcoxon.svg")
        outputs.append(wilcoxon_output.name)
    assert {path.name for path in output.iterdir()} == set(figures + outputs)
    assert load_barcode_axis(axis_output) == common
    for name in figures:
        svg = (output / name).read_text(encoding="utf-8")
        for barcode in common:
            assert svg.count(f"<!-- {barcode} -->") == 2
        if mode != "shared":
            assert "<!-- 42 -->" not in svg and "<!-- 99 -->" not in svg
    expected = pwd_matrix(common)
    keep = ~np.eye(len(common), dtype=bool)
    if distance_mode == "median":
        np.testing.assert_allclose(
            np.load(mixed_output)[keep], np.median(expected[keep], axis=1)
        )
        np.testing.assert_allclose(np.load(wilcoxon_output)[keep], 0)
    else:
        np.testing.assert_allclose(
            np.load(mixed_output)[keep], np.mean(expected[keep] < 2, axis=1)
        )
    for path, contents in original_files.items():
        assert path.read_bytes() == contents


@pytest.mark.parametrize(
    ("mode", "message"),
    [
        ("ambiguous", "either the shared -U option or the separate -U1 and -U2"),
        ("incomplete", "Provide both -U1 and -U2"),
        ("missing_explicit", "supplied with -U2 was not found"),
        (
            "missing_automatic",
            "second_Matrix_uniqueBarcodes.ecsv. Provide both -U1 and -U2",
        ),
        ("shared_wrong_length", "match both barcode dimensions"),
    ],
)
def test_cli_invalid_inputs_exit_before_plotting(
    tmp_path, monkeypatch, capsys, mode, message
):
    first, axis1 = write_input(tmp_path, "first", [1, 2, 3])
    second, axis2 = write_input(tmp_path, "second", [1, 2])
    options = {
        "ambiguous": ["-U", str(axis1), "-U1", str(axis1), "-U2", str(axis2)],
        "incomplete": ["-U1", str(axis1)],
        "missing_explicit": ["-U1", str(axis1), "-U2", str(axis2)],
        "missing_automatic": [],
        "shared_wrong_length": ["-U", str(axis1)],
    }
    if mode.startswith("missing"):
        axis2.unlink()
        (tmp_path / "unrelated_uniqueBarcodes.ecsv").write_text(
            "1\n2\n", encoding="utf-8"
        )
    output = tmp_path / "plots"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "plot_compare2matrices",
            "-T1",
            str(first),
            "-T2",
            str(second),
            "-O",
            str(output),
            *options[mode],
        ],
    )
    with pytest.raises(SystemExit, match="2"):
        compare.main()
    assert message in capsys.readouterr().err
    assert not output.exists()
