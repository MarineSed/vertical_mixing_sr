"""Generate A4-proportioned Supplementary Figure S1: Late Quaternary climate-stage
stratification of site-median older-to-younger power ratios (R24, site-bootstrap
95% CIs) across 2-4, 4-6, and 6-12 kyr.

Reads strictly from `data/processed/stage_stratified.csv`.

Run from repository root:
    python src/plotting/plot_figS1_climate_stages.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = ROOT / "data" / "processed"
OUT_DIR = ROOT / "outputs" / "figures"


def main() -> None:
    st = pd.read_csv(DATA_DIR / "stage_stratified.csv")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.6,
        "axes.labelsize": 8.9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#5E717C",
        "pdf.fonttype": 42,
    })

    slice_order = [
        "Young 8-32 ka",
        "Young 32-56 ka",
        "Young 56-80 ka",
        "Young 80-104 ka",
        "Both <= 130 ka",
        "Both >= 128 ka",
    ]
    slice_labels = [
        "Young 8–32 ka",
        "Young 32–56 ka",
        "Young 56–80 ka",
        "Young 80–104 ka",
        "Both ≤ 130 ka",
        "Both ≥ 128 ka",
    ]

    fig, axes = plt.subplots(3, 1, figsize=(6.8, 7.6), sharex=True, layout="constrained")
    for ax, (band, plbl, bnote, col) in zip(
        axes,
        [
            ("2_4", "(a)", "2–4 kyr", "#B74439"),
            ("4_6", "(b)", "4–6 kyr", "#0072B2"),
            ("6_12", "(c)", "6–12 kyr", "#D55E00"),
        ],
    ):
        sub = st[st["band"] == band].set_index("slice")
        y_pos = np.arange(len(slice_order))[::-1]
        ax.axvline(1.0, color="#222222", ls="--", lw=1.05, zorder=1)
        ax.axvspan(0.35, 1.0, color="#EDF4FB", alpha=0.50, zorder=0)
        for yi, sk in zip(y_pos, slice_order):
            r = sub.loc[sk]
            ax.plot([r["site_med_lo95"], r["site_med_hi95"]], [yi, yi], color=col, lw=2.0, zorder=3)
            ax.scatter([r["site_median_R24"]], [yi], color=col, edgecolor="white", s=50, lw=0.7, zorder=4)
            ax.text(
                2.14, yi, f"{r['site_median_R24']:.3f} (N={int(r['sites'])})",
                va="center", ha="left", fontsize=7.9, color="#222222",
            )
        ax.set_yticks(y_pos, slice_labels, fontsize=8.3)
        ax.set_xlim(0.35, 3.00)
        ax.set_title(plbl, fontsize=10.5, loc="left", fontweight="bold", pad=4)
        ax.text(0.985, 0.94, bnote, transform=ax.transAxes, ha="right", va="top",
                fontsize=8.5, fontweight="bold", color=col)
        ax.grid(axis="x", ls=":", alpha=0.45)

    axes[-1].set_xlabel(r"Site-median older / younger power ratio $R_{24}$ (per 24 kyr)")
    fig.savefig(OUT_DIR / "figS1_climate_stages.png", dpi=300, facecolor="white")
    fig.savefig(OUT_DIR / "figS1_climate_stages.pdf", facecolor="white")
    plt.close(fig)
    print(f"Generated A4 Fig. S1 -> {OUT_DIR / 'figS1_climate_stages.png'}")


if __name__ == "__main__":
    main()
