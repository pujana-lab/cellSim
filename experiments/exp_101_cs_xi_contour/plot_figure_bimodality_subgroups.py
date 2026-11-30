#!/usr/bin/env python3
"""
plot_figure_bimodality_subgroups.py — Visualizes:
  Panel a: Horizontal clustered heatmap of posterior particles (4 variables in rows, 100 particles in columns).
  Panel b: Boxplots comparing the actual values of the 4 variables between the two archetypes.
  Panel c: Cumulative penetrance curves for both clusters vs. Kuchenbaecker et al. (2017).
           Demonstrates biological equifinality.
"""

from __future__ import annotations

from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, leaves_list
from sklearn.cluster import KMeans

plt.switch_backend("Agg")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "mathtext.fontset": "dejavusans",
    "axes.edgecolor": "#111827",
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "xtick.color": "#111827",
    "ytick.color": "#111827",
})

SCRIPT_DIR = Path(__file__).resolve().parent
RESULTS_DIR = SCRIPT_DIR / "results_1000cells_final"
POST_CSV = RESULTS_DIR / "posterior_particles.csv"
DESIGN_CSV = RESULTS_DIR / "interception" / "interception_design.csv"
RESULTS_CSV = RESULTS_DIR / "interception" / "interception_results.csv"

AGES_CLINICAL = np.array([30, 40, 50, 60, 70, 80], dtype=int)
OBS_CLINICAL = np.array([4.0, 24.0, 43.0, 56.0, 65.0, 72.0])
CI_LO = np.array([2.0, 20.0, 38.0, 51.0, 60.0, 65.0])
CI_HI = np.array([8.0, 29.0, 48.0, 61.0, 70.0, 79.0])


def main():
    # 1. Load posterior particles
    df_post = pd.read_csv(POST_CSV)
    features = ["xi", "low_delta", "high_delta", "neoplastic_div_rate"]
    feature_labels = [r"$\xi$", r"$\delta_{\rm low}$", r"$\delta_{\rm high}$", r"$\nu$"]

    X = df_post[features].to_numpy()
    # Z-score standardization for heatmap
    X_z = (X - X.mean(axis=0)) / X.std(axis=0)

    # 2-cluster KMeans to classify particles
    kmeans = KMeans(n_clusters=2, random_state=42, n_init=10).fit(X_z)
    cluster_labels = kmeans.labels_

    # Ensure Cluster 0 is "High damage / Moderate nu" and Cluster 1 is "Low damage / High nu"
    if X_z[cluster_labels == 0, 2].mean() < X_z[cluster_labels == 1, 2].mean():
        cluster_labels = 1 - cluster_labels

    df_post["cluster"] = cluster_labels
    df_post["cluster_name"] = np.where(
        cluster_labels == 0,
        "Subgroup 1 (High δ, moderate ν)",
        "Subgroup 2 (Low δ, high ν)"
    )

    # Hierarchical clustering for columns inside each cluster for visual order
    order_0 = leaves_list(linkage(X_z[cluster_labels == 0], method="ward"))
    order_1 = leaves_list(linkage(X_z[cluster_labels == 1], method="ward"))
    idx_0 = np.where(cluster_labels == 0)[0][order_0]
    idx_1 = np.where(cluster_labels == 1)[0][order_1]
    sorted_col_indices = np.concatenate([idx_0, idx_1])

    # Transposed matrix: shape (4 variables, 100 particles)
    X_z_horiz = X_z[sorted_col_indices].T
    n_cl0 = len(idx_0)

    # 2. Compute penetrance curves per cluster from control tissues (3,000 simulations)
    df_des = pd.read_csv(DESIGN_CSV)
    df_res = pd.read_csv(RESULTS_CSV)
    none_des = df_des[df_des["condition"] == "none"].copy()
    none_res = df_res[df_res["condition"] == "none"].copy()
    merged = pd.merge(none_des, none_res[["tissue_id", "onset_year"]], on="tissue_id")

    param_cols = ["brca1_rate", "tp53_rate", "division_rate", "low_delta", "high_delta", "neoplastic_div_rate"]
    merged = pd.merge(merged, df_post[param_cols + ["cluster"]], on=param_cols, how="left")

    cluster_curves = {0: [], 1: []}
    for cl in [0, 1]:
        sub = merged[merged["cluster"] == cl]
        for _, grp in sub.groupby(param_cols):
            c = [(grp["onset_year"].between(1, a)).mean() * 100 for a in AGES_CLINICAL]
            cluster_curves[cl].append(c)
        cluster_curves[cl] = np.array(cluster_curves[cl])

    # 3. Create 3-Panel Publication Figure
    fig = plt.figure(figsize=(15.5, 9.5), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[0.85, 1.15], width_ratios=[1.0, 1.0], hspace=0.38, wspace=0.28)

    # ----------------------------------------------------
    # Panel a: Horizontal Clustered Heatmap (spans entire top row)
    # ----------------------------------------------------
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.text(-0.06, 1.14, "a", transform=ax_a.transAxes, fontsize=15, fontweight="bold", va="top")
    ax_a.set_title("Posterior parameter clustering across archetypes (N=100 particles)", fontsize=11.5, fontweight="bold", pad=12)

    im = ax_a.imshow(X_z_horiz, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5, interpolation="nearest")
    ax_a.set_yticks(range(4))
    ax_a.set_yticklabels(feature_labels, fontsize=12)
    ax_a.set_xlabel("Posterior particles (ordered by archetype)", fontsize=10)

    # Dividing vertical line between Cluster 0 and Cluster 1
    ax_a.axvline(n_cl0 - 0.5, color="#111827", lw=1.8)

    # Archetype bracket / annotations on top
    ax_a.text(n_cl0 / 2.0, -0.65, f"Subgroup 1: High δ, moderate ν (n={n_cl0})",
              ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#1D4ED8")
    ax_a.text(n_cl0 + (len(idx_1) / 2.0), -0.65, f"Subgroup 2: Low δ, high ν (n={len(idx_1)})",
              ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#DC2626")

    cb = fig.colorbar(im, ax=ax_a, fraction=0.015, pad=0.02)
    cb.set_label("Z-score", fontsize=9.0)

    # ----------------------------------------------------
    # Panel b: Boxplots of the 4 parameters by subgroup
    # ----------------------------------------------------
    ax_b = fig.add_subplot(gs[1, 0])
    ax_b.text(-0.14, 1.12, "b", transform=ax_b.transAxes, fontsize=15, fontweight="bold", va="top")
    ax_b.set_title("Parameter distributions across subgroups", fontsize=11.5, fontweight="bold", pad=12)

    # Set up 4 sub-groups of boxplots (one per parameter, normalized to 0-1 for visual side-by-side or scaled)
    # We plot standardized boxplots side by side with true scale annotations
    x_base = np.arange(4)
    width = 0.32

    cl0_vals = [X_z[cluster_labels == 0, j] for j in range(4)]
    cl1_vals = [X_z[cluster_labels == 1, j] for j in range(4)]

    bp0 = ax_b.boxplot(
        cl0_vals, positions=x_base - width/2, widths=width*0.85,
        patch_artist=True, showmeans=True,
        boxprops=dict(facecolor="#DBEAFE", edgecolor="#1D4ED8", lw=1.2),
        medianprops=dict(color="#1D4ED8", lw=1.8),
        meanprops=dict(marker="o", markeredgecolor="#1D4ED8", markerfacecolor="#1D4ED8", markersize=4.5),
        whiskerprops=dict(color="#1D4ED8", lw=1.2),
        capprops=dict(color="#1D4ED8", lw=1.2),
        flierprops=dict(marker=".", markerfacecolor="#1D4ED8", alpha=0.5, markersize=4)
    )

    bp1 = ax_b.boxplot(
        cl1_vals, positions=x_base + width/2, widths=width*0.85,
        patch_artist=True, showmeans=True,
        boxprops=dict(facecolor="#FEE2E2", edgecolor="#DC2626", lw=1.2),
        medianprops=dict(color="#DC2626", lw=1.8),
        meanprops=dict(marker="o", markeredgecolor="#DC2626", markerfacecolor="#DC2626", markersize=4.5),
        whiskerprops=dict(color="#DC2626", lw=1.2),
        capprops=dict(color="#DC2626", lw=1.2),
        flierprops=dict(marker=".", markerfacecolor="#DC2626", alpha=0.5, markersize=4)
    )

    ax_b.set_xticks(x_base)
    ax_b.set_xticklabels(feature_labels, fontsize=12)
    ax_b.set_ylabel("Standardized value (Z-score)", fontsize=10)
    ax_b.axhline(0, color="#9CA3AF", linestyle=":", lw=1.0)
    ax_b.grid(True, linestyle="--", alpha=0.35, axis="y")

    # Add text labels showing actual raw means below the boxes
    for j, (name, lbl) in enumerate(zip(features, feature_labels)):
        m0 = df_post[df_post["cluster"] == 0][name].mean()
        m1 = df_post[df_post["cluster"] == 1][name].mean()
        fmt = "{:.1f}" if name == "xi" else "{:.3f}"
        ax_b.text(j - width/2, -2.6, fmt.format(m0), ha="center", fontsize=7.8, color="#1D4ED8", fontweight="bold")
        ax_b.text(j + width/2, -2.6, fmt.format(m1), ha="center", fontsize=7.8, color="#DC2626", fontweight="bold")

    ax_b.text(0.03, 0.05, "Raw means displayed at bottom", transform=ax_b.transAxes, fontsize=7.5, fontstyle="italic", color="#4B5563")

    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], color="#1D4ED8", lw=4.0, label="Subgroup 1 (High δ, moderate ν)"),
        Line2D([0], [0], color="#DC2626", lw=4.0, label="Subgroup 2 (Low δ, high ν)"),
    ]
    ax_b.legend(handles=legend_elements, loc="upper right", fontsize=8.0, frameon=True, facecolor="white", edgecolor="#D1D5DB")

    # ----------------------------------------------------
    # Panel c: Cumulative Penetrance Equifinality
    # ----------------------------------------------------
    ax_c = fig.add_subplot(gs[1, 1])
    ax_c.text(-0.14, 1.12, "c", transform=ax_c.transAxes, fontsize=15, fontweight="bold", va="top")
    ax_c.set_title("Equifinal penetrance across archetypes", fontsize=11.5, fontweight="bold", pad=12)

    styles = {
        0: {"color": "#1D4ED8", "label": "Subgroup 1 (High δ, moderate ν)", "alpha": 0.20, "marker": "o"},
        1: {"color": "#DC2626", "label": "Subgroup 2 (Low δ, high ν)", "alpha": 0.20, "marker": "^"},
    }

    for cl in [0, 1]:
        arr = cluster_curves[cl]
        med = np.median(arr, axis=0)
        ci_lo = np.percentile(arr, 2.5, axis=0)
        ci_hi = np.percentile(arr, 97.5, axis=0)

        # Credible interval band
        ax_c.fill_between(
            AGES_CLINICAL, ci_lo, ci_hi,
            color=styles[cl]["color"], alpha=styles[cl]["alpha"],
            label=f"{styles[cl]['label']} 95% CrI"
        )
        # Median line
        ax_c.plot(
            AGES_CLINICAL, med,
            color=styles[cl]["color"], lw=2.2, marker=styles[cl]["marker"], markersize=5.0,
            label=f"{styles[cl]['label']} median"
        )

    # Kuchenbaecker et al. (2017) clinical benchmark
    yerr = np.vstack([OBS_CLINICAL - CI_LO, CI_HI - OBS_CLINICAL])
    ax_c.errorbar(
        AGES_CLINICAL, OBS_CLINICAL, yerr=yerr, fmt="s", color="#111827", ecolor="#111827",
        elinewidth=1.3, capsize=4.5, capthick=1.2, markersize=5.5, zorder=10,
        label="Kuchenbaecker et al. (2017) 95% CI"
    )

    ax_c.set_xlabel("Age (years)", fontsize=10)
    ax_c.set_ylabel("Cumulative breast cancer risk (%)", fontsize=10)
    ax_c.set_xlim(25, 85)
    ax_c.set_ylim(-2, 105)
    ax_c.grid(True, linestyle="--", alpha=0.4)
    ax_c.legend(loc="upper left", fontsize=7.8, frameon=True, facecolor="white", edgecolor="#D1D5DB")

    out_png = RESULTS_DIR / "Figure_bimodality_subgroups.png"
    out_pdf = RESULTS_DIR / "Figure_bimodality_subgroups.pdf"
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.savefig(out_pdf, bbox_inches="tight")
    plt.close()

    print(f"[DONE] Figura reorganizada (a=horizontal heatmap, b=boxplots, c=penetrancia) guardada en:\n  -> {out_png}\n  -> {out_pdf}")


if __name__ == "__main__":
    main()
