#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import bootstrap, ranksums
from tqdm import trange

from traceratops.core.him_matrix_operations import (
    calculate_contact_probability_matrix,
    plot_single_matrix,
    shuffle_matrix,
)

rng = np.random.default_rng()


def bootstrapping(x, N_bootstrap=9999):
    data = (x,)  # samples must be in a sequence

    res = bootstrap(
        data,
        np.mean,
        confidence_level=0.9,
        n_resamples=N_bootstrap,
        batch=None,
        random_state=rng,
    )

    return res.bootstrap_distribution


def bootstraps_matrix(m, N_bootstrap=9999):
    n_bins = m.shape[0]
    mean_bs = np.zeros((n_bins, n_bins))
    mean_error = np.zeros((n_bins, n_bins))
    print(f"$ n bins: {n_bins}")

    for i in trange(n_bins):
        for j in range(i + 1, n_bins):
            if i != j:
                # gets distribution and removes nans
                x = m[i, j, :]
                x = x[~np.isnan(x)]

                # bootstraps distribution
                bs = bootstrapping(x, N_bootstrap=N_bootstrap)

                # gets mean and std of mean
                mean_bs[i, j] = np.median(bs)
                mean_error[i, j] = np.std(bs)

                # symmetrizes matrix
                mean_bs[j, i] = mean_bs[i, j]
                mean_error[j, i] = np.std(bs)

    for i in range(n_bins):
        mean_bs[i, i], mean_error[i, i] = np.nan, np.nan

    return mean_bs, mean_error


def get_position_from_unique_barcode_list(i: int, unique_barcodes: list) -> int:
    return unique_barcodes.index(i)


def gets_matrix(run_parameters, scPWDMatrix_filename="", uniqueBarcodes=""):

    if os.path.exists(scPWDMatrix_filename):
        sc_matrix = np.load(scPWDMatrix_filename)
        print(f"$ Loaded: {scPWDMatrix_filename}")
    else:
        print("*** Error: could not find {}".format(scPWDMatrix_filename))
        sys.exit(-1)

    n_cells = sc_matrix.shape[2]

    cells2Plot = range(n_cells)

    print("$ N traces to plot: {}/{}".format(len(cells2Plot), sc_matrix.shape[2]))

    uniqueBarcodes = list(np.loadtxt(uniqueBarcodes, delimiter=" "))
    uniqueBarcodes = [int(x) for x in uniqueBarcodes]
    print(f"$ unique barcodes loaded: {uniqueBarcodes}")

    print(f"$ averaging method: {run_parameters['dist_calc_mode']}")

    if run_parameters["cMax"] == 0:
        cScale = (
            sc_matrix[~np.isnan(sc_matrix)].max() / run_parameters["scalingParameter"]
        )
    else:
        cScale = run_parameters["cMax"]

    print(
        "$ loaded cScale: {} | used cScale: {}".format(
            run_parameters["scalingParameter"], cScale
        )
    )

    outputFileName = (
        run_parameters["outputFolder"]
        + os.sep
        + "Fig_"
        + os.path.basename(scPWDMatrix_filename).split(".")[0]
    )

    if run_parameters["shuffle"] == 0:
        index = range(sc_matrix.shape[0])
    else:
        index = [int(i) for i in run_parameters["shuffle"].split(",")]
        sc_matrix = shuffle_matrix(sc_matrix, index)

    if run_parameters["dist_calc_mode"] == "proximity":
        # calculates and plots contact probability matrix from merged samples/datasets
        print("$ calculating proximity matrix")
        sc_matrix = calculate_contact_probability_matrix(
            sc_matrix,
            run_parameters["pixelSize"],
            threshold=run_parameters["proximity_threshold"],
        )

    fileNameEnding = (
        "_"
        + run_parameters["dist_calc_mode"]
        + "_"
        + run_parameters["matrix_norm_mode"]
        + "_"
        + str(run_parameters["cMax"])
    )

    return sc_matrix, uniqueBarcodes, cScale, n_cells, outputFileName, fileNameEnding


def Wilcoxon_matrix(
    m1,
    m2,
    uniqueBarcodes,
):

    nbins = len(uniqueBarcodes)
    result = np.zeros((nbins, nbins))

    for i in range(nbins):
        for j in range(nbins):
            if i != j:
                x, y = m1[i, j, :], m2[i, j, :]
                x = x[~np.isnan(x)]
                y = y[~np.isnan(y)]
                result[i, j] = ranksums(x, y).pvalue if x.size and y.size else np.nan
    return result


def plot_Wilcoxon_matrix(
    m1,
    m2,
    uniqueBarcodes,
    normalize=1,
    ratio=True,
    c_scale=0.6,
    axisLabel=True,
    fontsize=22,
    axis_ticks=False,
    outputFileName="",
    fig_title="",
    plottingFileExtension=".png",
    n_cells=0,
    cmap="Reds_r",
):

    print(f"$ normalization factor: {normalize}")

    m2 = m2 / normalize

    print(f"$ max_m1 = {np.nanmax(m1)} \t max_m2 = {np.nanmax(m2)}")

    result = Wilcoxon_matrix(
        m1,
        m2,
        uniqueBarcodes,
    )

    fig_path = outputFileName + "_Wilcoxon" + plottingFileExtension
    data_path = outputFileName + "_Wilcoxon.npy"

    result = np.log10(result)

    plot_single_matrix(
        matrix=result,
        cmap=cmap,
        matrix_title=f"Wilcoxon's rank sum test | N = {n_cells} | n = 2",
        fontsize=fontsize,
        barcode_names=uniqueBarcodes,
        cm_title="log10(p-value)",
        c_min=-3,
        clim=0,
        fig_path=fig_path,
    )

    np.save(data_path, result)
    print(f"$ Output figure: {fig_path}")
    print(f"$ Output data: {data_path}")


def normalize_matrix(m1, m2, mode="none"):
    print("$ Normalization: {}".format(mode))

    if "maximum" in mode:  # normalizes by maximum
        m1_norm = 1.0  # np.nanmax(m1)
        m2_norm = np.fmax.reduce(m2, axis=None) / np.fmax.reduce(m1, axis=None)
    elif len(mode.split(",")) > 1:  # normalizes by bin
        N = mode.split(",")
        m1_norm = 1
        m2_norm = m2[int(N[0]), int(N[1])] / m1[int(N[0]), int(N[1])]
    elif "none" in mode:  # no normalization
        m1_norm = 1
        m2_norm = 1
    else:  # normalizes by given factor
        norm_factor = float(mode)
        m1_norm = 1
        m2_norm = norm_factor

    print("Normalizations: m1= {} | m2={}".format(m1_norm, m2_norm))

    m1 = m1 / m1_norm
    m2 = m2 / m2_norm

    return m1, m2, m2_norm


def plot_2d_matrix_simple(
    ifigure,
    matrix,
    unique_barcodes,
    yticks,
    xticks,
    cmtitle="probability",
    c_min=0,
    c_max=1,
    c_m="coolwarm",
    fontsize=12,
    colorbar=False,
    axis_ticks=False,
    n_cells=0,
    n_datasets=0,
    show_title=True,
    fig_title="",
):
    pos = ifigure.imshow(matrix, cmap=c_m)  # colormaps RdBu seismic

    if show_title:
        title_text = f"{fig_title} | N = {n_cells} | n = {n_datasets}"
        ifigure.title.set_text(title_text)

    # plots figure
    if xticks:
        ifigure.set_xlabel("barcode #", fontsize=fontsize)
        if not axis_ticks:
            ifigure.set_xticklabels(())
        else:

            print(f"barcodes:{unique_barcodes}")
            ifigure.set_xticks(np.arange(matrix.shape[0]), unique_barcodes)
            # ifigure.set_xticklabels(unique_barcodes)

    else:
        ifigure.set_xticklabels(())

    if yticks:
        ifigure.set_ylabel("barcode #", fontsize=fontsize)
        if not axis_ticks:
            ifigure.set_yticklabels(())
        else:
            ifigure.set_yticks(np.arange(matrix.shape[0]), unique_barcodes)
            # ifigure.set_yticklabels(unique_barcodes)
    else:
        ifigure.set_yticklabels(())

    for xtick, ytick in zip(
        ifigure.xaxis.get_majorticklabels(), ifigure.yaxis.get_majorticklabels()
    ):
        xtick.set_fontsize(fontsize)
        ytick.set_fontsize(fontsize)

    if colorbar:
        cbar = plt.colorbar(pos, ax=ifigure, fraction=0.046, pad=0.04)
        cbar.minorticks_on()
        cbar.set_label(cmtitle, fontsize=float(fontsize) * 0.85)
        pos.set_clim(vmin=c_min, vmax=c_max)

    pos.set_clim(vmin=c_min, vmax=c_max)

    return pos


def matrix_color_limits(matrix, c_min, c_max, *, symmetric=False, scaling=1):
    """Resolve missing limits from the finite data displayed in a heatmap."""
    finite = matrix[np.isfinite(matrix)]
    if symmetric:
        extent = float(np.abs(finite).max(initial=0)) or 1.0
        auto_min, auto_max = -extent, extent
    else:
        auto_min = float(finite.min(initial=0))
        auto_max = float(finite.max(initial=0)) / scaling

    lower = auto_min if c_min is None else c_min
    upper = auto_max if c_max is None else c_max
    if lower >= upper:
        # Keep a supplied endpoint when the automatic endpoint would cross it.
        if c_max is None:
            upper = lower + max(1.0, abs(lower) * 0.1)
        elif c_min is None:
            lower = upper - max(1.0, abs(upper) * 0.1)
    return lower, upper


def plot_matrix_difference(
    m1,
    m2,
    uniqueBarcodes,
    normalize="none",
    ratio=True,
    c_scale=0.6,
    c_min=0.0,
    axisLabel=True,
    fontsize=22,
    axis_ticks=False,
    outputFileName="",
    fig_title="",
    plottingFileExtension=".png",
    n_cells=0,
    cmap="RdBu",
):

    if normalize is not None:
        print(f"\n>> Plotting difference matrices, mode: {normalize}")
        m1, m2, _ = normalize_matrix(m1, m2, normalize)

    with np.errstate(divide="ignore", invalid="ignore"):
        matrix = np.log2(m1 / m2) if ratio else m1 - m2
    cm_title = "log(ratio)" if ratio else "difference"
    if c_min is None or c_scale is None:
        c_min, c_scale = matrix_color_limits(matrix, c_min, c_scale, symmetric=True)

    print(f"$ Color limits: {c_min}, {c_scale}")

    fig_path = outputFileName + "_difference" + plottingFileExtension

    plot_single_matrix(
        matrix=matrix,
        cmap=cmap,
        matrix_title=f"{cm_title} | N = {n_cells} | n = 2",
        fontsize=fontsize,
        barcode_names=uniqueBarcodes,
        cm_title=cm_title,
        c_min=c_min,
        clim=c_scale,
        fig_path=fig_path,
    )

    print(f"$ Output figure: {fig_path}\n")


def plot_mixed_matrix(
    m1,
    m2,
    uniqueBarcodes,
    normalize="none",
    axisLabel=False,
    fontsize=22,
    axis_ticks=False,
    cAxis=0.6,
    outputFileName="",
    fig_title="",
    plottingFileExtension=".png",
    n_cells=0,
    cmap="RdBu",
    *,
    c_min=0,
):

    if normalize is None:
        matrix2 = m1.copy()
    else:
        mode = "none" if "none" in normalize else normalize
        matrix2, m2, _ = normalize_matrix(m1, m2, mode)

    for i in range(matrix2.shape[0]):
        for j in range(0, i):
            matrix2[i, j] = m2[i, j]

    fig_path = outputFileName + "_mixed_matrix" + plottingFileExtension
    data_path = outputFileName + "_mixed_matrix.npy"
    if c_min is None or cAxis is None:
        c_min, cAxis = matrix_color_limits(matrix2, c_min, cAxis)

    plot_single_matrix(
        matrix=matrix2,
        cmap=cmap,
        matrix_title=f"Mixed matrix | N = {n_cells} | n = 2",
        fontsize=fontsize,
        barcode_names=uniqueBarcodes,
        cm_title="mixed matrix",
        c_min=c_min,
        clim=cAxis,
        fig_path=fig_path,
    )

    np.save(data_path, matrix2)
    print(f"$ Output figure: {fig_path}")
    print(f"$ Output data: {data_path}")
