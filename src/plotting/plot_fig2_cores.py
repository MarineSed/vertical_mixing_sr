"""Generate A4-proportioned Figure 2: Two illustrative marine proxy records
(MD01-2380 G. ruber d18O and GeoB4317-2 XRF Ti) with paired-window power ratios
and adjusted proxy-group estimates across 2-4, 4-6, and 6-12 kyr.

Reads strictly from `data/processed/` and read-only `data/raw/pangaea_global_cache/`,
locating series deterministically by DOI, site key, and column name.

Run from repository root:
    python src/plotting/plot_fig2_cores.py
"""

from __future__ import annotations

import io
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from scipy.signal import detrend, periodogram

ROOT = Path(__file__).resolve().parents[2]
V2_DIR = ROOT / "data" / "processed"
CACHE_DIR = ROOT / "data" / "raw" / "pangaea_global_cache"
OUT_DIR = ROOT / "outputs" / "figures"

BANDS = ("2_4", "4_6", "6_12")
BAND_LABELS = ["2–4", "4–6", "6–12"]


def read_pangaea_series(doi_num: int, age_col_hint: str, val_col_exact: str) -> tuple[np.ndarray, np.ndarray]:
    path = CACHE_DIR / f"doi_10.1594_PANGAEA.{doi_num}.txt"
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    body = text.split("*/", 1)[1].strip()
    df = pd.read_csv(io.StringIO(body), sep="\t")
    age_col = next(c for c in df.columns if age_col_hint.lower() in c.lower())
    val_col = next(c for c in df.columns if c.strip() == val_col_exact)
    sub = df[[age_col, val_col]].apply(pd.to_numeric, errors="coerce").dropna()
    sub = sub.sort_values(age_col)
    return sub[age_col].to_numpy(dtype=float), sub[val_col].to_numpy(dtype=float)


def window_band_power(t: np.ndarray, v: np.ndarray, w_start: float, band: str) -> float:
    lo, hi = map(int, band.split("_"))
    dt = min(1.0, lo / 4.0)
    ed = np.arange(w_start, w_start + 24.0 + 1e-6, dt)
    k = np.union1d(ed, t[(t > w_start) & (t < w_start + 24.0)])
    vv = np.interp(k, t, v)
    integ = np.r_[0.0, np.cumsum(np.diff(k) * (vv[1:] + vv[:-1]) / 2.0)]
    binned = np.diff(integ[np.searchsorted(k, ed)]) / dt
    f, P = periodogram(detrend(binned), fs=1.0 / dt, window="hann", detrend=False)
    mask = (f >= 1.0 / hi - 1e-10) & (f < 1.0 / lo - 1e-10)
    if lo <= 4:
        mask |= np.isclose(f, 1.0 / lo)
    if lo == 2:
        mask &= ~np.isclose(f, 1.0 / hi)
    return float(P[mask].sum() / 24.0)


def main() -> None:
    pairs_all = pd.read_csv(V2_DIR / "pairs.csv")
    pairs = pairs_all[pairs_all["offset"] == 0].copy()
    proxy_est = pd.read_csv(V2_DIR / "proxy_estimates.csv")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": "#677984",
        "axes.linewidth": 0.70,
        "pdf.fonttype": 42,
        "xtick.labelsize": 7.9,
        "ytick.labelsize": 7.9,
    })

    specs = [
        {
            "series_key": "PANGAEA|md012380|P983460|G. ruber δ18O [‰ PDB]",
            "doi_num": 983460,
            "val_col": "G. ruber δ18O [‰ PDB]",
            "proxy_key": "d18O",
            "core_note": "MD01-2380 (Banda Sea)",
            "proxy_note": r"$G.\ ruber$ $\delta^{18}$O",
            "ylabel": r"$\delta^{18}$O (‰ PDB)",
            "xlim": (0, 820),
            "invert_y": True,
            "panels": ("(a)", "(b)"),
        },
        {
            "series_key": "PANGAEA|geob43172|P184609|Ti [cps]",
            "doi_num": 184609,
            "val_col": "Ti [cps]",
            "proxy_key": "Ti",
            "core_note": "GeoB4317-2 (Mid-Atlantic Ridge)",
            "proxy_note": "XRF Ti",
            "ylabel": "Ti (cps)",
            "xlim": (0, 510),
            "invert_y": False,
            "panels": ("(c)", "(d)"),
        },
    ]

    fig = plt.figure(figsize=(7.4, 5.1))
    summary_rows = []

    for i, sp in enumerate(specs):
        q = pairs[(pairs["series_key"] == sp["series_key"]) & (pairs["metric"].isin(BANDS))].copy()
        assert not q.empty, f"No pairs found for {sp['series_key']}"
        t, v = read_pangaea_series(sp["doi_num"], "age", sp["val_col"])

        # Independent exact spectral reproduction check
        errs = [
            abs(np.log(window_band_power(t, v, r.old, r.metric) / window_band_power(t, v, r.young, r.metric)) - r.log_ratio)
            for r in q.itertuples()
        ]
        max_err = max(errs)
        assert max_err < 1e-4, f"Spectral mismatch {max_err} for {sp['series_key']}"

        y_bot = 0.585 - 0.445 * i
        ax_ts = fig.add_axes([0.10, y_bot, 0.47, 0.30])
        ax_rt = fig.add_axes([0.695, y_bot, 0.275, 0.30])

        ax_ts.plot(t, v, color="#243E4D", lw=0.62, zorder=3)

        # Highlight one concrete 2-4 kyr matched window pair on the raw series
        ex = q[q["metric"] == "2_4"].iloc[0]
        y0, o0 = float(ex["young"]), float(ex["old"])
        ax_ts.axvspan(y0, y0 + 24.0, color="#16749B", alpha=0.22, zorder=1)
        ax_ts.axvspan(o0, o0 + 24.0, color="#C05314", alpha=0.22, zorder=1)
        ax_ts.axvline(y0, color="#16749B", lw=0.6, ls="--", alpha=0.65, zorder=2)
        ax_ts.axvline(y0 + 24.0, color="#16749B", lw=0.6, ls="--", alpha=0.65, zorder=2)
        ax_ts.axvline(o0, color="#C05314", lw=0.6, ls="--", alpha=0.65, zorder=2)
        ax_ts.axvline(o0 + 24.0, color="#C05314", lw=0.6, ls="--", alpha=0.65, zorder=2)

        p_raw = float(np.exp(ex["log_ratio"]))
        r24_ex = float(np.exp(ex["log_ratio_per24"]))
        gap_ex = int(round(float(ex["gap"])))
        callout = (
            f"2–4 kyr pair ($\\Delta t={gap_ex}$ kyr; $S$ in cm kyr$^{{-1}}$):\n"
            f"Young {int(y0)}–{int(y0+24)} ka: $S={ex['sar_young']:.1f}$, $q_{{50}}={ex['p50_young']:.2f}$ kyr\n"
            f"Old {int(o0)}–{int(o0+24)} ka: $S={ex['sar_old']:.1f}$, $q_{{50}}={ex['p50_old']:.2f}$ kyr\n"
            f"$P_o/P_y={p_raw:.2f}$, $R_{{24}}={r24_ex:.2f}$"
        )
        box_xy = (0.98, 0.05) if i == 0 else (0.02, 0.96)
        box_ha = "right" if i == 0 else "left"
        box_va = "bottom" if i == 0 else "top"
        ax_ts.text(
            box_xy[0], box_xy[1], callout,
            transform=ax_ts.transAxes, ha=box_ha, va=box_va,
            fontsize=6.5, color="#1F2D35", linespacing=1.26,
            bbox=dict(facecolor="white", edgecolor="#B8C7D1", alpha=0.94, pad=2.3),
            zorder=5,
        )

        ax_ts.set_xlim(*sp["xlim"])
        if sp["invert_y"]:
            ax_ts.invert_yaxis()
        else:
            ax_ts.set_ylim(-5, 255)
        ax_ts.set_ylabel(sp["ylabel"], fontsize=8.6)
        ax_ts.set_xlabel("Age (ka BP)", fontsize=8.6, labelpad=2)
        ax_ts.set_title(f"{sp['panels'][0]}  {sp['core_note']}", loc="left", fontsize=9.4, fontweight="bold", pad=4, color="#1F2D35")
        ax_ts.grid(axis="y", lw=0.45, color="#DFE5E8")
        ax_ts.tick_params(length=3, pad=3, width=0.7)

        ax_rt.axvline(1.0, color="#627582", ls="--", lw=0.9)
        for j, band in enumerate(BANDS):
            h = q[q["metric"] == band]
            ref = proxy_est[(proxy_est["proxy"] == sp["proxy_key"]) & (proxy_est["band"] == band)].iloc[0]
            core_val = float(np.exp(h["log_ratio_per24"].mean()))
            y_pos = 2 - j

            ax_rt.plot([ref["site_lo95"], ref["site_hi95"]], [y_pos - 0.11, y_pos - 0.11], lw=1.7, color="#16749B")
            ax_rt.plot(ref["point"], y_pos - 0.11, "o", ms=5.0, color="#16749B", markeredgecolor="white", markeredgewidth=0.5)
            ax_rt.plot(core_val, y_pos + 0.11, "D", ms=4.8, color="#C05314", markeredgecolor="white", markeredgewidth=0.5)
            ax_rt.text(2.02, y_pos, str(len(h)), va="center", ha="center", fontsize=7.8, color="#26343D")

            summary_rows.append({
                "series_key": sp["series_key"],
                "proxy": sp["proxy_key"],
                "band": band,
                "pairs": len(h),
                "core_R24": round(core_val, 4),
                "proxy_R24": round(float(ref["point"]), 4),
                "proxy_site_lo95": round(float(ref["site_lo95"]), 4),
                "proxy_site_hi95": round(float(ref["site_hi95"]), 4),
            })

        ax_rt.text(2.02, 2.52, "n", ha="center", va="bottom", fontsize=8.2, style="italic", color="#26343D")
        ax_rt.set_xlim(0.55, 2.18)
        ax_rt.set_xticks([0.6, 1.0, 1.4, 1.8])
        ax_rt.set_ylim(-0.55, 2.65)
        ax_rt.set_yticks([2, 1, 0], BAND_LABELS)
        ax_rt.set_ylabel("Period (kyr)", fontsize=8.6, labelpad=2)
        ax_rt.set_xlabel("Power ratio per 24 kyr", fontsize=8.6, labelpad=2)
        ax_rt.set_title(sp["panels"][1], loc="left", fontsize=10.2, fontweight="bold", pad=4)
        ax_rt.text(
            0.79, 0.96, sp["proxy_note"],
            transform=ax_rt.transAxes, ha="right", va="top",
            fontsize=8.0, fontweight="bold", color="#16749B",
        )
        ax_rt.grid(axis="x", ls=":", lw=0.45, color="#DFE5E8")
        ax_rt.tick_params(length=3, pad=3, width=0.7)

    fig.legend(
        handles=[
            Patch(facecolor="#16749B", alpha=0.25, edgecolor="#16749B", label="Example young window (24 kyr)"),
            Patch(facecolor="#C05314", alpha=0.25, edgecolor="#C05314", label="Example old window (24 kyr)"),
            Line2D([], [], ls="", marker="D", color="#C05314", ms=5.0, label="Core geometric mean"),
            Line2D([], [], lw=1.7, marker="o", color="#16749B", ms=5.2, label="Adjusted proxy estimate (site 95% CI)"),
        ],
        loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.51, -0.005), fontsize=7.6,
        columnspacing=1.4, handletextpad=0.5,
    )

    fig.savefig(OUT_DIR / "fig2_core_examples.png", dpi=300, facecolor="white")
    fig.savefig(OUT_DIR / "fig2_core_examples.pdf", facecolor="white")
    plt.close(fig)

    out_csv = ROOT / "data" / "processed" / "fig2_core_ratios.csv"
    pd.DataFrame(summary_rows).to_csv(out_csv, index=False)
    print(f"Generated A4 Fig. 2 -> {OUT_DIR / 'fig2_core_examples.png'} (verified <1e-4 spectral match)")


if __name__ == "__main__":
    main()
