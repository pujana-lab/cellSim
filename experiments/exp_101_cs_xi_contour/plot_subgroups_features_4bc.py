#!/usr/bin/env python3
"""
plot_subgroups_features_4bc.py — Generates a comparative figure of Figure 4b & 4c
split by the two calibrated archetypes:
  - Subgroup 1: High damage rate (δ_high ≈ 0.384), moderate tumoral division (ν ≈ 0.323)
  - Subgroup 2: Low damage rate (δ_high ≈ 0.300), fast tumoral division (ν ≈ 0.422)

Rows:
  Row 1: Subgroup 1 (Left: BRCA1 Status, Right: Founder Complexity)
  Row 2: Subgroup 2 (Left: BRCA1 Status, Right: Founder Complexity)
"""

from __future__ import annotations
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import kendalltau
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
FEATURES_CSV = RESULTS_DIR / "features_1000.csv"

AGE_ORDER = ["<30", "30-39", "40-49", "50-59", "60-69", "70-80"]


def age_group(onset: int) -> str:
    if onset < 30: return "<30"
    if onset < 40: return "30-39"
    if onset < 50: return "40-49"
    if onset < 60: return "50-59"
    if onset < 70: return "60-69"
    return "70-80"


def map_founder(f: int) -> str:
    if f == 1: return "1"
    elif f == 2: return "2"
    elif f == 3: return "3"
    else: return ">=4"


def main():
    # 1. Cluster posterior particles
    df_post = pd.read_csv(POST_CSV)
    features = ["xi", "low_delta", "high_delta", "neoplastic_div_rate"]
    X = df_post[features].to_numpy()
    X_z = (X - X.mean(axis=0)) / X.std(axis=0)

    kmeans = KMeans(n_clusters=2, random_state=42, n_init=10).fit(X_z)
    cluster_labels = kmeans.labels_
    if X_z[cluster_labels == 0, 2].mean() < X_z[cluster_labels == 1, 2].mean():
        cluster_labels = 1 - cluster_labels

    df_post["cluster"] = cluster_labels
    df_post["particle_idx"] = df_post.index

    # 2. Merge with emergent features (3,000 simulated tissues)
    df_feat = pd.read_csv(FEATURES_CSV)
    df_feat["particle_idx"] = (df_feat["seed"] - 42000) // 30
    merged = pd.merge(df_feat, df_post[["particle_idx", "cluster"]], on="particle_idx")

    df_onset = merged[merged["onset_year"] > 0].copy()
    df_onset["age_cat"] = df_onset["onset_year"].apply(age_group)
    df_onset["frac_mm"] = (df_onset["brca1_mm"] / df_onset["tumoral_cells"]) * 100.0
    df_onset["pure_brca1"] = df_onset["frac_mm"] >= 80.0
    df_onset["status_cat"] = np.where(df_onset["pure_brca1"], "Pure BRCA1-/- (≥80%)", "Mixed BRCA1 (<80%)")
    df_onset["founder_cat"] = df_onset["founder_count"].apply(map_founder)

    # 3. Create 2x2 publication figure
    fig = plt.figure(figsize=(13.5, 9.5), dpi=300)
    gs = fig.add_gridspec(2, 2, hspace=0.38, wspace=0.25, left=0.08, right=0.96, top=0.91, bottom=0.08)

    subgroups = [
        {
            "id": 0,
            "title_prefix": "Subgroup 1: High damage rate, moderate proliferation",
            "subtitle": r"($\delta_{\rm high} \approx 0.384,\; \delta_{\rm low} \approx 0.203,\; \nu \approx 0.323$ | $n=59$ particles, $N_{\rm tumor}=1,361$)",
            "color_tag": "#1D4ED8",
            "panel_letters": ("a", "b"),
            "row": 0
        },
        {
            "id": 1,
            "title_prefix": "Subgroup 2: Low damage rate, fast proliferation",
            "subtitle": r"($\delta_{\rm high} \approx 0.300,\; \delta_{\rm low} \approx 0.161,\; \nu \approx 0.422$ | $n=41$ particles, $N_{\rm tumor}=948$)",
            "color_tag": "#DC2626",
            "panel_letters": ("c", "d"),
            "row": 1
        }
    ]

    founder_colors = {"1": "#F59E0B", "2": "#EA580C", "3": "#DC2626", ">=4": "#7F1D1D"}

    for sg in subgroups:
        cl_id = sg["id"]
        sub = df_onset[df_onset["cluster"] == cl_id]
        row_idx = sg["row"]
        let_left, let_right = sg["panel_letters"]

        # -----------------------------
        # Left Panel: BRCA1 Purity (4b)
        # -----------------------------
        ax_left = fig.add_subplot(gs[row_idx, 0])
        ax_left.text(-0.14, 1.14, let_left, transform=ax_left.transAxes, fontsize=14, fontweight="bold", va="top")
        ax_left.set_title(f"{sg['title_prefix']}\nTumoral BRCA1-/- purity", fontsize=10.5, fontweight="bold", pad=8)

        ct_status_raw = pd.crosstab(sub["age_cat"], sub["status_cat"])
        for ag in AGE_ORDER:
            if ag not in ct_status_raw.index:
                ct_status_raw.loc[ag] = 0
        ct_status_raw = ct_status_raw.reindex(AGE_ORDER).fillna(0)
        for s_col in ["Pure BRCA1-/- (≥80%)", "Mixed BRCA1 (<80%)"]:
            if s_col not in ct_status_raw.columns:
                ct_status_raw[s_col] = 0

        row_sums_b = ct_status_raw.sum(axis=1)
        ct_status = ct_status_raw.div(row_sums_b.replace(0, 1), axis=0) * 100.0

        x_positions = np.arange(len(AGE_ORDER))
        pure_vals = ct_status["Pure BRCA1-/- (≥80%)"].values
        mixed_vals = ct_status["Mixed BRCA1 (<80%)"].values

        ax_left.bar(x_positions, pure_vals, width=0.55, label="Pure BRCA1-/- (≥80%)", color="#2563EB", edgecolor="#111827", linewidth=0.5)
        ax_left.bar(x_positions, mixed_vals, width=0.55, bottom=pure_vals, label="Mixed BRCA1 (<80%)", color="#93C5FD", edgecolor="#111827", linewidth=0.5)

        ax_left.set_xticks(x_positions)
        ax_left.set_xticklabels(AGE_ORDER, fontsize=9)
        ax_left.set_xlabel("Age at diagnosis (years)", fontsize=9.5)
        ax_left.set_ylabel("Proportion of tumors (%)", fontsize=9.5)
        ax_left.set_ylim(0, 108)
        ax_left.grid(True, linestyle="--", alpha=0.3, axis="y")
        ax_left.legend(fontsize=8.0, frameon=True, loc="lower right", edgecolor="#E5E7EB")

        # Annotation of group parameters
        ax_left.text(0.03, 0.06, sg["subtitle"], transform=ax_left.transAxes, fontsize=7.2, fontstyle="italic", color="#374151")

        # ---------------------------------
        # Right Panel: Founder Lineages (4c)
        # ---------------------------------
        ax_right = fig.add_subplot(gs[row_idx, 1])
        ax_right.text(-0.14, 1.14, let_right, transform=ax_right.transAxes, fontsize=14, fontweight="bold", va="top")
        ax_right.set_title(f"{sg['title_prefix']}\nFounder-lineage complexity", fontsize=10.5, fontweight="bold", pad=8)

        ct_found_raw = pd.crosstab(sub["age_cat"], sub["founder_cat"])
        for ag in AGE_ORDER:
            if ag not in ct_found_raw.index:
                ct_found_raw.loc[ag] = 0
        ct_found_raw = ct_found_raw.reindex(AGE_ORDER).fillna(0)
        for f_col in ["1", "2", "3", ">=4"]:
            if f_col not in ct_found_raw.columns:
                ct_found_raw[f_col] = 0

        row_sums_c = ct_found_raw.sum(axis=1)
        ct_found = ct_found_raw.div(row_sums_c.replace(0, 1), axis=0) * 100.0

        bottom_f = np.zeros(len(AGE_ORDER))
        for f_cat in ["1", "2", "3", ">=4"]:
            vals_f = ct_found[f_cat].values
            ax_right.bar(x_positions, vals_f, width=0.55, bottom=bottom_f, label=f_cat, color=founder_colors[f_cat], edgecolor="#111827", linewidth=0.5)
            bottom_f += vals_f

        tau, p_val = kendalltau(sub["onset_year"], sub["founder_count"])
        ax_right.text(0.50, 0.92, f"Kendall's $\\tau_b = {tau:.3f}$ ($P = {p_val:.2f}$)",
                      transform=ax_right.transAxes, fontsize=8.5, fontstyle="italic", ha="center")

        ax_right.set_xticks(x_positions)
        ax_right.set_xticklabels(AGE_ORDER, fontsize=9)
        ax_right.set_xlabel("Age at diagnosis (years)", fontsize=9.5)
        ax_right.set_ylabel("Proportion of tumors (%)", fontsize=9.5)
        ax_right.set_ylim(0, 108)
        ax_right.grid(True, linestyle="--", alpha=0.3, axis="y")
        ax_right.legend(title="Founders (n)", fontsize=8.0, title_fontsize=8.5, frameon=True, loc="upper right", edgecolor="#E5E7EB")

    out_png = RESULTS_DIR / "Figure_subgroups_features_4bc.png"
    out_pdf = RESULTS_DIR / "Figure_subgroups_features_4bc.pdf"
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.savefig(out_pdf, bbox_inches="tight")
    plt.close()
    print(f"Saved subgroups 4b & 4c to:\n  -> {out_png}\n  -> {out_pdf}")


if __name__ == "__main__":
    main()
