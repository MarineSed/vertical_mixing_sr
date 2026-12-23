"""Generate A4-proportioned Figure 5: Same-window short-to-long-period power-ratio contrasts
across millennial and orbital bands (testing the continuous-diffusion f^2 prediction).

Reads strictly from `data/processed/freq_contrasts.csv` and `within_sensitivity.csv`.

Run from repository root:
    python src/plotting/plot_fig5_freq_sensitivity.py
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


def main() -> None:
    fc = pd.read_csv(V2_DIR / "freq_contrasts.csv").set_index("contrast")
    ws = pd.read_csv(V2_DIR / "within_sensitivity.csv").set_index("scenario")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.6,
        "axes.labelsize": 9.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#5E717C",
        "pdf.fonttype": 42,
    })

    fig, ax = plt.subplots(figsize=(6.8, 4.3), layout="constrained")

    rows = [
        ("2–4 / 6–12 kyr\n(cross-band, W = 24 kyr)", fc.loc["2_4/6_12"], "#B74439"),
        ("2–4 / 4–6 kyr\n(adjacent, W = 24 kyr)", fc.loc["2_4/4_6"], "#176D98"),
        ("4–6 / 6–12 kyr\n(adjacent, W = 24 kyr)", fc.loc["4_6/6_12"], "#176D98"),
        ("6–12 / 12–24 kyr\n(adjacent, W = 96 kyr)", fc.loc["6_12/12_24"], "#317A68"),
        ("12–24 / 24–48 kyr\n(adjacent, W = 192 kyr)", fc.loc["12_24/24_48"], "#317A68"),
        ("2–4 / 6–12 kyr\n(within-series $e^b$)", ws.loc["frequency_contrast_2_4_over_6_12"], "#A46112"),
    ]
    y_pos = np.array([5.3, 4.25, 3.25, 2.25, 1.25, 0.0])

    ax.axvspan(0.50, 1.0, color="#FDECEC", alpha=0.35, zorder=0)
    ax.axvline(1.0, color="#222222", ls="--", lw=1.1, zorder=1)
    ax.axhline(0.62, color="#B0BEC5", ls="-", lw=0.85, zorder=1)

    for yi, (lbl, r, col) in zip(y_pos, rows):
        hi_clip = min(float(r["two_hi95"]), 1.52)
        ax.plot([r["two_lo95"], hi_clip], [yi, yi], color=col, alpha=0.40, lw=1.6, zorder=2)
        ax.plot([r["two_lo95"], r["two_lo95"]], [yi - 0.10, yi + 0.10], color=col, alpha=0.55, lw=1.2, zorder=2)
        if float(r["two_hi95"]) <= 1.52:
            ax.plot([hi_clip, hi_clip], [yi - 0.10, yi + 0.10], color=col, alpha=0.55, lw=1.2, zorder=2)
        else:
            ax.annotate("", xy=(1.55, yi), xytext=(1.49, yi),
                        arrowprops=dict(arrowstyle="->", color=col, alpha=0.7, lw=1.2))
        ax.plot([r["site_lo95"], min(float(r["site_hi95"]), 1.52)], [yi, yi], color=col, lw=3.0, zorder=3)
        ax.scatter([r["point"]], [yi], s=54, color=col, edgecolor="white", lw=0.75, zorder=4)
        ax.text(
            1.60, yi,
            f"{r['point']:.3f}  (N = {int(r['sites'])}, n = {int(r['pairs']):,})",
            va="center", ha="left", fontsize=7.9, color="#222222",
        )

    # Clear interpretive direction annotations at top (zero overlap with x = 1.0 line)
    ax.text(0.96, 6.08, "← Shorter loses more\n(diffusion < 1)",
            ha="right", va="bottom", fontsize=7.3, color="#8E2A23", style="italic")
    ax.text(1.04, 6.08, "Shorter retains more →\n(contrast > 1)",
            ha="left", va="bottom", fontsize=7.3, color="#2E5A4C", style="italic")
    ax.text(1.00, 5.72, "= 1 (equal)", ha="center", va="center", fontsize=7.2, fontweight="bold",
            color="#222222", bbox=dict(facecolor="white", edgecolor="none", alpha=0.92, pad=1.5))

    ax.set_yticks(y_pos, [x[0] for x in rows], fontsize=8.1)
    ax.set_xlim(0.48, 2.28)
    ax.set_xticks([0.6, 0.8, 1.0, 1.2, 1.4])
    ax.set_ylim(-0.65, 6.75)
    ax.set_xlabel(r"Same-window short-period / long-period power-ratio contrast ($R_{24,\mathrm{short}} / R_{24,\mathrm{long}}$)", fontsize=8.6)
    ax.grid(axis="x", ls=":", alpha=0.45)

    handles = [
        Line2D([], [], marker="o", color="#176D98", lw=2.8, ms=5.8, label="Adjusted contrast ratio & site 95% CI"),
        Line2D([], [], color="#7FAFD0", lw=1.6, label="Two-way (site × age) 95% CI"),
    ]
    fig.legend(handles=handles, loc="outside lower center", ncol=2, frameon=False, fontsize=8.1)

    fig.savefig(OUT_DIR / "fig5_frequency_and_sensitivity.png", dpi=300, facecolor="white")
    fig.savefig(OUT_DIR / "fig5_frequency_and_sensitivity.pdf", facecolor="white")
    plt.close(fig)
    print(f"Generated A4 Fig. 5 -> {OUT_DIR / 'fig5_frequency_and_sensitivity.png'}")


if __name__ == "__main__":
    main()
