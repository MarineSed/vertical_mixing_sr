"""Generate A4-proportioned Figure 3: Six-band equal-weight older-to-younger power
ratios (R24, unadjusted vs adjusted) and within-series age-separation multipliers
(e^b per +W, including fixed 56-series matching-threshold comparison).

Reads strictly from `data/processed/bands.csv`, `within_gap.csv`, and
`within_sensitivity.csv`.

Run from repository root:
    python src/plotting/plot_fig3_multiband_within.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
V2_DIR = ROOT / "data" / "processed"
OUT_DIR = ROOT / "outputs" / "figures"

BANDS = ("2_4", "4_6", "6_12", "12_24", "24_48", "48_96")
BAND_LABELS = [
    "2–4 kyr\n(W=24)",
    "4–6 kyr\n(W=24)",
    "6–12 kyr\n(W=24)",
    "12–24 kyr\n(W=96)",
    "24–48 kyr\n(W=192)",
    "48–96 kyr*\n(W=384)",
]


def main() -> None:
    bands = pd.read_csv(V2_DIR / "bands.csv")
    bands = bands[bands["pool"] == "rebuilt_main"].set_index("band")
    within = pd.read_csv(V2_DIR / "within_gap.csv")
    within = within[within["pool"] == "rebuilt_main"].set_index("band")
    wsens = pd.read_csv(V2_DIR / "within_sensitivity.csv").set_index("scenario")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.4,
        "axes.labelsize": 8.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#5E717C",
        "pdf.fonttype": 42,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 5.0), gridspec_kw={"width_ratios": [1.05, 1.0]}, layout="constrained")

    # ── Panel (a): 6-band equal-weight R24 ───────────────────────────────────
    y1 = np.arange(len(BANDS))[::-1].astype(float)
    ax1.axvline(1.0, color="#222222", ls="--", lw=1.05, zorder=1)
    ax1.axhspan(-0.45, 0.45, color="#F3F4F6", alpha=0.85, zorder=0)  # exploratory 48-96 band

    for yi, b in zip(y1, BANDS):
        r = bands.loc[b]
        col = "#6E7B85" if b == "48_96" else "#0072B2"
        # Two-way 95% CI (thin with caps)
        ax1.plot([r["two_lo95"], r["two_hi95"]], [yi, yi], color="#7FAFD0" if b != "48_96" else "#B0B7BC", lw=1.4, zorder=2)
        ax1.plot([r["two_lo95"], r["two_lo95"]], [yi - 0.08, yi + 0.08], color="#7FAFD0" if b != "48_96" else "#B0B7BC", lw=1.2, zorder=2)
        ax1.plot([r["two_hi95"], r["two_hi95"]], [yi - 0.08, yi + 0.08], color="#7FAFD0" if b != "48_96" else "#B0B7BC", lw=1.2, zorder=2)
        # Site 95% CI (thick)
        ax1.plot([r["site_lo95"], r["site_hi95"]], [yi, yi], color=col, lw=2.8, zorder=3)
        # Adjusted point
        ax1.scatter([r["point"]], [yi], s=48, color=col, edgecolor="white", lw=0.7, zorder=4)
        # Unadjusted same-weight point (offset slightly downward)
        ax1.scatter([r["unadjusted_same_weights"]], [yi - 0.22], s=32, marker="s", facecolors="white", edgecolor="#D55E00", lw=1.2, zorder=4)

        ax1.text(
            1.86, yi, f"{r['point']:.3f} (N={int(r['sites'])})",
            va="center", ha="left", fontsize=7.6, color="#222222",
        )

    ax1.set_yticks(y1, BAND_LABELS, fontsize=8.0)
    ax1.set_xlim(0.62, 2.38)
    ax1.set_xticks([0.7, 1.0, 1.3, 1.6])
    ax1.set_ylim(-0.6, 5.6)
    ax1.set_xlabel(r"Older / younger power ratio $R_{24}$ (per 24 kyr)", fontsize=8.7)
    ax1.set_title("(a)", loc="left", fontweight="bold", fontsize=10.5, pad=4)
    ax1.grid(axis="x", ls=":", alpha=0.45)

    # ── Panel (b): Within-series age-separation multiplier e^b per +W ────────
    rows_b = [
        ("2–4 kyr\n(all 18 sites)", within.loc["2_4"], "#B74439"),
        ("4–6 kyr\n(all 37 sites)", within.loc["4_6"], "#176D98"),
        ("6–12 kyr\n(all 62 sites)", within.loc["6_12"], "#176D98"),
        ("2–4: fixed 56 ser.\n(match ≤ 1.50×)", wsens.loc["same_strict_series_loose_1.50"], "#A46112"),
        ("2–4: fixed 56 ser.\n(gap-bal. 1.50×)", wsens.loc["same_strict_series_gap_balanced_1.50"], "#A46112"),
        ("2–4: fixed 56 ser.\n(strict ≤ 1.25×)", wsens.loc["strict_1.25"], "#317A68"),
    ]
    y2 = np.array([5.1, 4.1, 3.1, 1.8, 0.9, 0.0])
    ax2.axvline(1.0, color="#222222", ls="--", lw=1.05, zorder=1)
    ax2.axhline(2.45, color="#B0BEC5", ls="-", lw=0.8, zorder=1)

    for yi, (lbl, r, col) in zip(y2, rows_b):
        # Two-way 95% CI
        ax2.plot([r["two_lo95"], r["two_hi95"]], [yi, yi], color=col, alpha=0.42, lw=1.5, zorder=2)
        ax2.plot([r["two_lo95"], r["two_lo95"]], [yi - 0.08, yi + 0.08], color=col, alpha=0.55, lw=1.2, zorder=2)
        ax2.plot([r["two_hi95"], r["two_hi95"]], [yi - 0.08, yi + 0.08], color=col, alpha=0.55, lw=1.2, zorder=2)
        # Site 95% CI
        ax2.plot([r["site_lo95"], r["site_hi95"]], [yi, yi], color=col, lw=2.8, zorder=3)
        ax2.scatter([r["point"]], [yi], s=48, color=col, edgecolor="white", lw=0.7, zorder=4)
        ax2.text(
            1.51, yi, f"{r['point']:.3f} (n={int(r['pairs'])})",
            va="center", ha="left", fontsize=7.6, color="#222222",
        )

    ax2.set_yticks(y2, [x[0] for x in rows_b], fontsize=7.8)
    ax2.set_xlim(0.66, 1.98)
    ax2.set_xticks([0.7, 1.0, 1.3, 1.5])
    ax2.set_ylim(-0.6, 5.7)
    ax2.set_xlabel(r"Within-series multiplier $e^b$ per $+W$", fontsize=8.7)
    ax2.set_title("(b)", loc="left", fontweight="bold", fontsize=10.5, pad=4)
    ax2.grid(axis="x", ls=":", alpha=0.45)

    handles = [
        Line2D([], [], marker="o", color="#0072B2", lw=2.6, ms=5.5, label="Adjusted estimate & site 95% CI"),
        Line2D([], [], color="#7FAFD0", lw=1.5, label="Two-way (site × age) 95% CI"),
        Line2D([], [], marker="s", ls="", markerfacecolor="white", markeredgecolor="#D55E00", ms=5.2, lw=1.2, label="Unadjusted (same weights)"),
    ]
    fig.legend(handles=handles, loc="outside lower center", ncol=3, frameon=False, fontsize=7.8)

    fig.savefig(OUT_DIR / "fig3_multiband_and_within.png", dpi=300, facecolor="white")
    fig.savefig(OUT_DIR / "fig3_multiband_and_within.pdf", facecolor="white")
    plt.close(fig)
    print(f"Generated A4 Fig. 3 -> {OUT_DIR / 'fig3_multiband_and_within.png'}")


if __name__ == "__main__":
    main()
