"""
Single-subject (SSN) analysis.

- Directed edge A_ij = ln(SUV_i / SUV_j) if SUV_i / SUV_j >= threshold, else 0;
- Heterogeneity: W = (A + A^T) / 2, L = D - W, LE = sum_k |lambda_k - 2m/n|.
- Clearance: out-strength (row sum) of the kidney node.
"""

import os
import tempfile

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


def generate_ssn(data, organ_list, threshold=1.5):
    """Build one network per row of data from the organ SUVmean columns in organ_list.

    organ_list must contain one kidney column (name containing "kidney").
    Returns (parameters, matrices): parameters is a DataFrame (index of data) with heterogeneity,
    clearance and <organ>_out/in/total_strength; matrices is a list with one adjacency
    DataFrame per row (rows = source, columns = target), None if an organ value is missing or <= 0.
    """
    suv = data[organ_list].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    valid = np.isfinite(suv).all(axis=1) & (suv > 0).all(axis=1)
    n = len(organ_list)

    ratio = suv[valid, :, None] / suv[valid, None, :]
    adjacency = np.where(ratio >= threshold, np.log(ratio), 0.0)

    w = (adjacency + adjacency.transpose(0, 2, 1)) / 2
    heterogenetiy = -w
    heterogenetiy[:, np.arange(n), np.arange(n)] += w.sum(axis=2)
    m = w.sum(axis=(1, 2)) / 2  # sum of undirected edge weights
    energy = np.abs(np.linalg.eigvalsh(heterogenetiy) - (2 * m / n)[:, None]).sum(axis=1)

    out_strength, in_strength = adjacency.sum(axis=2), adjacency.sum(axis=1)
    kidney = next(i for i, organ in enumerate(organ_list) if "kidney" in organ.lower())

    parameters = pd.DataFrame(index=data.index, dtype=float)
    parameters.loc[valid, "heterogeneity"] = energy
    parameters.loc[valid, "clearance"] = out_strength[:, kidney]
    for i, organ in enumerate(organ_list):
        parameters.loc[valid, f"{organ}_out_strength"] = out_strength[:, i]
        parameters.loc[valid, f"{organ}_in_strength"] = in_strength[:, i]
        parameters.loc[valid, f"{organ}_total_strength"] = out_strength[:, i] + in_strength[:, i]

    matrices = [None] * len(data)
    for row, a in zip(np.flatnonzero(valid), adjacency):
        matrices[row] = pd.DataFrame(a, index=organ_list, columns=organ_list)
    return parameters, matrices


def visualize_metabolic_space(clearance, heterogeneity, categories, color_scheme, outdir):
    """Plot the 2D metabolic space and the paired 1D projection and save both plots in outdir.

    The three lists hold one value per scan. All scans with finite parameters form the reference for the
    radial tertiles and z-score scaling.
    color_scheme: dict {category: color}, plotting only these categories in this order, or the name of a
        matplotlib colormap, assigning one color to each category present in categories.
    Returns (values, summary, (space_figure, projection_figure)).
    """
    anchor_x, anchor_y = 6.0, 10.0
    if isinstance(color_scheme, str):
        present = sorted(pd.Series(list(categories)).dropna().unique(), key=str)
        cmap = plt.get_cmap(color_scheme, len(present))
        colors = {cat: cmap(i) for i, cat in enumerate(present)}
    else:
        colors = dict(color_scheme)

    space = pd.DataFrame({
        "category": list(categories),
        "kidney": pd.to_numeric(pd.Series(list(clearance)), errors="coerce"),
        "heterogeneity": pd.to_numeric(pd.Series(list(heterogeneity)), errors="coerce"),
    })
    space = space[np.isfinite(space["kidney"]) & np.isfinite(space["heterogeneity"])].copy()

    space["radial_distance"] = np.hypot(space["kidney"] - anchor_x, space["heterogeneity"] - anchor_y)
    q1_r, q2_r = space["radial_distance"].quantile([1 / 3, 2 / 3])
    sd_x, sd_y = space["kidney"].std(ddof=1), space["heterogeneity"].std(ddof=1)
    space["z1d"] = ((space["kidney"] - anchor_x) / sd_x + (space["heterogeneity"] - anchor_y) / sd_y) / np.sqrt(2)
    # A raw-space radius r lies at z = r * sqrt(2) / sqrt(sd_x^2 + sd_y^2) on the projection axis.
    q1_z, q2_z = np.array([q1_r, q2_r]) * np.sqrt(2) / np.hypot(sd_x, sd_y)

    values = space[space["category"].isin(list(colors))]
    summary = {
        "all valid scans": len(space), "plotted scans": len(values), "sd kidney": sd_x, "sd heterogeneity": sd_y,
        "radial T1/T2 boundary": q1_r, "radial T2/T3 boundary": q2_r,
        "1D z-score T1/T2 boundary": q1_z, "1D z-score T2/T3 boundary": q2_z,
    }
    groups = [(values[values["category"] == cat], f"{cat} (n={(values['category'] == cat).sum()})", color)
              for cat, color in colors.items()]

    # 2D metabolic space
    fig_space, ax = plt.subplots(figsize=(6.4, 6.4), dpi=220)
    for sub, label, color in groups:
        ax.scatter(sub["kidney"], sub["heterogeneity"], s=24, color=color, edgecolors="none", alpha=0.88, label=label, zorder=3)
    ax.set(xlim=(-1, 11), ylim=(1.5, 19.5), xticks=np.arange(-1, 12, 1), yticks=np.arange(2.5, 20, 2.5),
           xlabel="Clearance", ylabel="Heterogeneity")
    ax.set_box_aspect(1)
    ax.legend(loc="upper left", bbox_to_anchor=(0.01, 0.99), frameon=False, fontsize=9.5)
    fig_space.tight_layout()

    # 1D projection rescaled to 0-10 over all valid scans (metabolic displacement index);
    # white inner tertile, light grey middle, darker grey outer tertile
    z_min, z_max = space["z1d"].min(), space["z1d"].max()
    to_index = lambda z: 10 * (z - z_min) / (z_max - z_min)
    anchor, (t1_lo, t2_lo, t1_hi, t2_hi) = to_index(0.0), to_index(np.array([-q1_z, -q2_z, q1_z, q2_z]))
    fig_1d, ax = plt.subplots(figsize=(11.5, 2.55), dpi=220)
    for x0, x1, color in [(0, t2_lo, "#D0D0D0"), (t2_hi, 10, "#D0D0D0"), (t2_lo, t1_lo, "#ECECEC"), (t1_hi, t2_hi, "#ECECEC")]:
        ax.add_patch(Rectangle((x0, -0.105), x1 - x0, 0.21, facecolor=color, edgecolor="none", zorder=0))
    for x in (t2_lo, t1_lo, t1_hi, t2_hi):
        ax.axvline(x, color="black", linestyle=":", linewidth=0.9, zorder=1)
    ax.axvline(anchor, color="black", linestyle="--", linewidth=1.0, zorder=1)
    rng = np.random.default_rng(20260624)
    for sub, label, color in groups:
        ax.scatter(to_index(sub["z1d"]), rng.uniform(-0.062, 0.062, len(sub)), s=14, color=color, edgecolors="none",
                   alpha=0.90, label=label, zorder=3)
    ax.set(xlim=(0, 10), xticks=np.arange(0, 11, 1), ylim=(-0.145, 0.145), yticks=[],
           xlabel="Metabolic displacement index")
    ax.legend(loc="upper right", fontsize=8.7, edgecolor="#BBBBBB", framealpha=1)
    fig_1d.tight_layout()

    os.makedirs(outdir, exist_ok=True)
    fig_space.savefig(os.path.join(outdir, "metabolic_space_2d.png"), bbox_inches="tight", facecolor="white")
    fig_1d.savefig(os.path.join(outdir, "metabolic_space_1d_projection.png"), bbox_inches="tight", facecolor="white")
    return values, summary, (fig_space, fig_1d)


def test_ssn_analysis():
    """
    Test the SSN analysis with a small example dataset. Showcase the generation of SSN parameters and visualization of the metabolic space.
    """
    organs = ["Fat", "Muscle", "Spleen", "Pancreas",
              "Liver", "Kidneys", "Aorta"]
    data = pd.DataFrame([
        ("S01", "cancer", 0.52, 1.02, 2.65, 2.12, 2.9, 2.99, 2.71),
        ("S02", "cancer", 0.42, 0.61, 1.65, 1.1, 2.15, 2.6, 1.84),
        ("S03", "cancer", 0.53, 0.63, 1.91, 1.75, 2.62, 3.41, 2.27),
        ("S04", "cancer", 0.39, 0.77, 1.97, 1.63, 2.45, 2.11, 1.89),
        ("S05", "cancer", 0.49, 0.64, 1.45, 1.74, 2.56, 3.27, 2.29),
        ("S06", "cancer + dyslipidemia", 0.46, 0.68, 1.48, 1.32, 2.17, 2.71, 1.88),
        ("S07", "cancer + dyslipidemia", 0.18, 0.74, 1.88, 2.33, 2.32, 2.74, 1.92),
        ("S08", "cancer + dyslipidemia", 0.74, 1.29, 2.41, 2.56, 3.08, 3.13, 2.79),
        ("S09", "cancer + dyslipidemia", 0.24, 0.49, 1.72, 1.92, 2.3, 2.81, 1.83),
        ("S10", "cancer + dyslipidemia", 0.27, 0.57, 1.31, 0.96, 1.98, 2.44, 1.69),
        ("S11", "dyslipidemia", 0.28, 0.57, 1.95, 1.63, 2.57, 3.16, 2.23),
        ("S12", "dyslipidemia", 0.35, 0.6, 1.69, 1.43, 2.03, 4.83, 1.84),
        ("S13", "dyslipidemia", 0.32, 0.61, 1.83, 1.24, 2.3, 2.81, 1.83),
        ("S17", "healthy", 0.19, 0.64, 2.43, 2.27, 2.79, 4.2, 2.17),
        ("S18", "healthy", 0.29, 0.6, 1.61, 1.45, 2.13, 2.1, 1.59),
        ("S19", "healthy", 0.07, 0.51, 1.79, 1.42, 2.19, 2.67, 1.54),
        ("S20", "healthy", np.nan, 0.64, 1.94, 1.91, 2.45, 3.15, 2.05),
    ], columns=["ID", "clinical category", *organs])

    ## generate ssn and parameters
    parameters, matrices = generate_ssn(data, organs)


    # Metabolic space: all 16 valid scans are reference and plotted.
    color_scheme = {"cancer": "#000000", "cancer + dyslipidemia": "#8B0000", "dyslipidemia": "#FF3B30", "healthy": "#0066FF"}
    outdir = "test"
    values, summary, figures = visualize_metabolic_space(parameters["clearance"].tolist(), parameters["heterogeneity"].tolist(), data["clinical category"].tolist(), color_scheme, outdir)


#test_ssn_analysis()
