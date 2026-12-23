"""P0-2 & P0-3: Core statistical and physical hypothesis tests on the rebuilt
v2 pure-marine dataset (`data/processed/pairs.csv`).

Computes (strictly hypothesis-neutral, equal site weighting):
  1. `bands.csv`             : 6-band equal-weight unadjusted vs WLS-adjusted R_24,
                               site-median, site 95% CI, two-way (site x young) 95% CI,
                               old-window two-way (site x old) 95% CI, 5 km spatial-cluster 95% CI,
                               beta_S +/- SE, actual median gap & raw unscaled ratio,
                               plus legacy site-priority comparison.
  2. `within_gap.csv`        : Within-series fixed-effects age-separation multiplier exp(b)
                               per +W (all 6 bands; two-way bootstrap for millennial bands).
  3. `within_sensitivity.csv`: Fixed-series 1.50 vs 1.25 comparison WITH paired identical-draw
                               bootstrap delta (b_1.25 - b_1.50) AND gap-distribution-balanced
                               comparison, plus young>=128, stable-SAR, omit-KX, omit-LV,
                               old-window clustering, and leave-one-site-out.
  4. `sar_scaling.csv`       : Joint single-stage WLS 1/S^2 test across all 6 bands
                               (both site_median S and pair_geom S; full & omit KX21-2/KX22-4).
  5. `sar_leverage_2_4.csv`  : Per-site 1/S^2 sum-of-squares leverage share (2-4 kyr).
  6. `sar_loo_2_4.csv`       : Leave-one-site-out gamma estimates for 2-4 kyr.
  7. `sar_bins.csv`          : Stratified S-bin distributions (<4, 4-8, 8-15, >15 cm/kyr).
  8. `mixed_layer_fit.json`  : Surface mixed-layer L fit from multi-band beta_S(f) (absolute_sigma=True).
  9. `freq_contrasts.csv`    : Exact same-window cross-band frequency contrasts (including
                               within-series age-separation contrast for 2-4 / 6-12 kyr).
 10. `proxy_estimates.csv`   : Carrier-stratified WLS estimates (Table 3) + Holm correction
                               + LV28-34-2 & MD98-2162 sensitivity.
 11. `proxy_contrasts.csv`   : Same-hole, same-window paired carrier contrasts (strict 1.05x
                               and same_windows) + Holm correction (Table S4).
 12. `stage_stratified.csv`  : Late Quaternary age-block stratification (shared source for text & Fig. S1).
 13. `sar_depth_stratified.csv`: Apparent S_old/S_young ratio stratification.
 14. `subset_robustness.csv` : Basin leave-one-out, shifted grid, older-no-coarser, repository,
                               5 km spatial cluster, and PalMod 100-member age-model ensemble.
 15. `wls_decomposition.csv` : Stepwise WLS decomposition (Unadjusted -> +SAR -> +q50/q90 -> Full).
 16. `p0_summary.json`       : Master structured summary for P0 Results Audit Gate.

Run from repository root:
    python src/analysis/stats_core.py
    python src/analysis/stats_core.py --out-dir outputs/recomputed_check --skip-raw-ensembles
"""

from __future__ import annotations

import argparse
import json
import math
import os
import pickle
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
from scipy import optimize, stats
from zipfile import BadZipFile

sys.path.insert(0, str(Path(__file__).resolve().parent))

from analyze import archive_age_models  # noqa: E402
from config import (  # noqa: E402
    HOLE_TO_SITE,
    N_BOOT,
    OUT_DIR,
    PALMOD_ENSEMBLES,
    PRIMARY_BANDS,
    SEED,
    canonical,
)
from rebuild_raw import band_bounds, compute_candidates, grid_for, make_pairs_for_record  # noqa: E402

B = N_BOOT


def haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    R = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2.0 * R * math.asin(min(1.0, math.sqrt(a)))


def build_spatial_clusters(meta: pd.DataFrame, radius_km: float = 5.0) -> dict[str, str]:
    """Single-linkage spatial clustering of marine sites within `radius_km`."""
    sites = meta["site"].tolist()
    parent = {s: s for s in sites}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    rows = meta[["site", "lat", "lon"]].to_dict("records")
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            a, b = rows[i], rows[j]
            if np.isfinite(a["lat"]) and np.isfinite(b["lat"]):
                if haversine_km(a["lat"], a["lon"], b["lat"], b["lon"]) <= radius_km:
                    ra, rb = find(a["site"]), find(b["site"])
                    if ra != rb:
                        lo, hi = sorted((ra, rb))
                        parent[hi] = lo
    return {s: find(s) for s in sites}


def equal_site_weights(g: pd.DataFrame, cluster_col: str = "site", group_col: str = "group") -> np.ndarray:
    """Equal weight 1 per site, subdivided equally across proxy groups, series, and pairs."""
    w = (
        1.0
        / g.groupby([cluster_col, group_col, "series_key"])["series_key"].transform("size")
        / g.groupby([cluster_col, group_col])["series_key"].transform("nunique")
        / g.groupby(cluster_col)[group_col].transform("nunique")
    )
    sums = w.groupby(g[cluster_col]).sum()
    np.testing.assert_allclose(sums.to_numpy(), 1.0, rtol=1e-10, atol=1e-10)
    return w.to_numpy()


def wls_design(g: pd.DataFrame, cluster_col: str = "site", group_col: str = "group"):
    scale = 24.0 / g["gap"].to_numpy()
    X = np.column_stack([
        np.ones(len(g)),
        np.log(g[["sar_ratio", "p50_ratio", "p90_ratio"]].to_numpy()) * scale[:, None],
    ])
    y = g["log_ratio_per24"].to_numpy()
    w = equal_site_weights(g, cluster_col=cluster_col, group_col=group_col)
    return X, y, w


def fit_wls_bootstrap(
    g: pd.DataFrame,
    extra_col: np.ndarray | None = None,
    cluster_col: str = "site",
    group_col: str = "group",
    compute_old_tw: bool = False,
) -> dict:
    """Fit WLS and compute site-clustered, two-way (site x young), and optional
    two-way (site x old) 5,000-draw percentile bootstrap intervals."""
    X, y, w = wls_design(g, cluster_col=cluster_col, group_col=group_col)
    if extra_col is not None:
        X = np.column_stack([X, extra_col])
    k = X.shape[1]
    j = 0 if extra_col is None else k - 1
    is_ratio = extra_col is None

    _, s_idx = np.unique(g[cluster_col].to_numpy(), return_inverse=True)
    _, y_idx = np.unique(g["young"].to_numpy(), return_inverse=True)
    _, o_idx = np.unique(g["old"].to_numpy(), return_inverse=True)
    ns, ny, no = int(s_idx.max() + 1), int(y_idx.max() + 1), int(o_idx.max() + 1)

    rec: dict = {
        "sites": ns,
        "holes": int(g["hole"].nunique()),
        "series": int(g["series_key"].nunique()),
        "pairs": int(len(g)),
        "young_blocks": ny,
        "old_blocks": no,
    }
    if ns < 5:
        return rec

    cells, c_idx = np.unique(np.column_stack([s_idx, y_idx]), axis=0, return_inverse=True)
    M = np.zeros((len(cells), k, k))
    v = np.zeros((len(cells), k))
    np.add.at(M, c_idx, w[:, None, None] * X[:, :, None] * X[:, None, :])
    np.add.at(v, c_idx, (w * y)[:, None] * X)
    if np.linalg.matrix_rank(M.sum(0)) < k:
        return rec
    beta = np.linalg.solve(M.sum(0), v.sum(0))

    val_fn = (lambda a: np.exp(a)) if is_ratio else (lambda a: a)
    rec["point"] = float(val_fn(beta[j]))
    rec["beta_S"] = float(beta[1])
    rec["beta_50"] = float(beta[2])
    rec["beta_90"] = float(beta[3])

    if is_ratio:
        rec["unadjusted_same_weights"] = float(np.exp(np.average(y, weights=w)))
        rec["raw_unscaled_same_weights"] = float(np.exp(np.average(g["log_ratio"].to_numpy(), weights=w)))
        rec["median_actual_gap_kyr"] = float(g.groupby(cluster_col)["gap"].median().median())
        s_med = (
            g.groupby([cluster_col, group_col, "series_key"])["log_ratio_per24"]
            .median()
            .groupby(level=[0, 1])
            .median()
            .groupby(level=0)
            .median()
        )
        rec["site_median"] = float(np.exp(np.median(s_med)))
        rec["n_sites_below_1"] = int((s_med < 0).sum())
        rec["sar_med_cm_kyr"] = float(g.groupby(cluster_col)["sar_geom"].median().median())

    rng = np.random.default_rng(SEED)
    u = rng.multinomial(ns, np.full(ns, 1.0 / ns), size=B)[:, cells[:, 0]]
    t = rng.multinomial(ny, np.full(ny, 1.0 / ny), size=B)[:, cells[:, 1]]

    for name, mult in [("site", u), ("two", u * t)]:
        A = np.einsum("bc,cij->bij", mult, M)
        ok = np.linalg.matrix_rank(A) == k
        sol = np.linalg.solve(A[ok], (mult @ v)[ok, :, None])[:, :, 0]
        est = sol[:, j]
        rec[f"{name}_valid"] = int(ok.sum())
        rec[f"{name}_lo95"], rec[f"{name}_hi95"] = [float(x) for x in val_fn(np.quantile(est, [0.025, 0.975]))]
        rec[f"{name}_lo90"], rec[f"{name}_hi90"] = [float(x) for x in val_fn(np.quantile(est, [0.05, 0.95]))]
        rec[f"{name}_p_two"] = float(min(1.0, 2.0 * (min((est <= 0).sum(), (est >= 0).sum()) + 1) / (len(est) + 1)))
        rec[f"{name}_p_neg"] = float(((est >= 0).sum() + 1) / (len(est) + 1))
        if name == "site":
            rec["beta_S_se"] = float(np.std(sol[:, 1]))
            rec["beta_S_lo95"], rec["beta_S_hi95"] = [float(x) for x in np.quantile(sol[:, 1], [0.025, 0.975])]

    if compute_old_tw:
        ocells, oc_idx = np.unique(np.column_stack([s_idx, o_idx]), axis=0, return_inverse=True)
        Mo = np.zeros((len(ocells), k, k))
        vo = np.zeros((len(ocells), k))
        np.add.at(Mo, oc_idx, w[:, None, None] * X[:, :, None] * X[:, None, :])
        np.add.at(vo, oc_idx, (w * y)[:, None] * X)
        rng_o = np.random.default_rng(SEED + 7)
        uo = rng_o.multinomial(ns, np.full(ns, 1.0 / ns), size=B)[:, ocells[:, 0]]
        to = rng_o.multinomial(no, np.full(no, 1.0 / no), size=B)[:, ocells[:, 1]]
        Ao = np.einsum("bc,cij->bij", uo * to, Mo)
        oko = np.linalg.matrix_rank(Ao) == k
        esto = np.linalg.solve(Ao[oko], ((uo * to) @ vo)[oko, :, None])[:, j, 0]
        rec["two_old_valid"] = int(oko.sum())
        rec["two_old_lo95"], rec["two_old_hi95"] = [float(x) for x in val_fn(np.quantile(esto, [0.025, 0.975]))]

    return rec


def fit_within_series_gap(
    g: pd.DataFrame,
    tw: bool = False,
    tw_age_col: str = "young",
    custom_weights: np.ndarray | None = None,
    return_draws: bool = False,
    site_order: list[str] | None = None,
    age_order: list[int] | None = None,
):
    """Within-series fixed-effects regression:
        ln(P_o/P_y)_ij = a_j + b * (gap_ij / W) + beta^T ln(q_o/q_y)_ij + eps_ij
    Removes series-specific intercepts via weighted demeaning (re-centered inside each
    two-way bootstrap draw).
    """
    q = g[g.groupby("series_key")["gap"].transform("nunique") >= 2].copy()
    if q.empty:
        return ({"sites": 0, "series": 0, "pairs": 0}, None, None) if return_draws else {"sites": 0, "series": 0, "pairs": 0}

    w = equal_site_weights(q) if custom_weights is None else custom_weights
    v = np.column_stack([
        (q["gap"] / q["window"]).to_numpy(),
        np.log(q[["sar_ratio", "p50_ratio", "p90_ratio"]].to_numpy()),
        q["log_ratio"].to_numpy(),
    ])
    _, gi = np.unique(q["series_key"].to_numpy(), return_inverse=True)
    ng = int(gi.max() + 1)

    # Weighted within-series demeaning for point estimate
    den0 = np.bincount(gi, weights=w, minlength=ng)
    means0 = np.column_stack([np.bincount(gi, weights=w * v[:, c], minlength=ng) / np.where(den0 > 0, den0, 1.0) for c in range(5)])
    mat = v - means0[gi]
    X, y = mat[:, :4], mat[:, 4]

    if site_order is not None:
        s_map = {s: i for i, s in enumerate(site_order)}
        s_idx = q["site"].map(s_map).to_numpy()
        ns = len(site_order)
    else:
        _, s_idx = np.unique(q["site"].to_numpy(), return_inverse=True)
        ns = int(s_idx.max() + 1)

    res: dict = {
        "sites": int(q["site"].nunique()),
        "series": int(q["series_key"].nunique()),
        "pairs": int(len(q)),
        "window_kyr": int(q["window"].iloc[0]),
    }
    if res["sites"] < 5:
        return (res, None, None) if return_draws else res

    M = np.zeros((ns, 4, 4))
    b_vec = np.zeros((ns, 4))
    np.add.at(M, s_idx, w[:, None, None] * X[:, :, None] * X[:, None, :])
    np.add.at(b_vec, s_idx, (w * y)[:, None] * X)
    if np.linalg.matrix_rank(M.sum(0)) < 4:
        return (res, None, None) if return_draws else res

    b_hat = float(np.linalg.solve(M.sum(0), b_vec.sum(0))[0])
    res["b_slope"] = b_hat
    res["point"] = float(np.exp(b_hat))

    u = np.random.default_rng(SEED).multinomial(ns, np.full(ns, 1.0 / ns), size=B)
    A = np.einsum("bc,cij->bij", u, M)
    ok = np.linalg.matrix_rank(A, tol=1e-10) == 4
    site_draws = np.full(B, np.nan)
    site_draws[ok] = np.linalg.solve(A[ok], (u @ b_vec)[ok, :, None])[:, 0, 0]
    valid_s = site_draws[np.isfinite(site_draws)]
    res["site_valid"] = int(len(valid_s))
    res["site_lo95"], res["site_hi95"] = [float(x) for x in np.exp(np.quantile(valid_s, [0.025, 0.975]))]

    tw_draws = None
    if tw:
        if age_order is not None:
            a_map = {a: i for i, a in enumerate(age_order)}
            ai = q[tw_age_col].map(a_map).to_numpy()
            na = len(age_order)
        else:
            _, ai = np.unique(q[tw_age_col].to_numpy(), return_inverse=True)
            na = int(ai.max() + 1)
        m_age = np.random.default_rng(SEED + 1).multinomial(na, np.full(na, 1.0 / na), size=B)
        tw_draws = np.full(B, np.nan)
        for start in range(0, B, 64):
            stop = min(B, start + 64)
            W = u[start:stop, s_idx] * m_age[start:stop, ai] * w
            bsz = len(W)
            groups = (gi[None, :] + np.arange(bsz)[:, None] * ng).ravel()

            def _tot(arr: np.ndarray) -> np.ndarray:
                return np.bincount(groups, weights=arr.ravel(), minlength=bsz * ng).reshape(bsz, ng)

            den = _tot(W)
            sums = np.stack([_tot(W * v[:, c]) for c in range(5)], axis=2)
            cross = np.einsum("bi,ij,ik->bjk", W, v, v, optimize=True)
            cross -= np.einsum("bij,bik->bjk", sums, sums / np.where(den > 0, den, 1.0)[:, :, None])
            At = cross[:, :4, :4]
            okt = np.linalg.matrix_rank(At, tol=1e-10) == 4
            if okt.any():
                vals = np.linalg.solve(At[okt], cross[okt, :4, 4:])[:, 0, 0]
                idxs = np.arange(start, stop)[okt]
                tw_draws[idxs] = vals
        valid_t = tw_draws[np.isfinite(tw_draws)]
        res["two_valid"] = int(len(valid_t))
        res["two_lo95"], res["two_hi95"] = [float(x) for x in np.exp(np.quantile(valid_t, [0.025, 0.975]))]

    return (res, site_draws, tw_draws) if return_draws else res


def holm_adjust(pvals: pd.Series) -> pd.Series:
    out = pd.Series(np.nan, index=pvals.index, dtype=float)
    valid = pvals.dropna().sort_values()
    if valid.empty:
        return out
    adj = np.minimum(1.0, np.maximum.accumulate(valid.to_numpy() * np.arange(len(valid), 0, -1)))
    out.loc[valid.index] = adj
    return out


def run_palmod_ensemble_v2(p0: pd.DataFrame, in_dir: Path = OUT_DIR) -> pd.DataFrame:
    """Re-run PalMod 100-member age-model ensemble sensitivity on rebuilt marine series."""
    with open(in_dir / "raw_series_cache.pkl", "rb") as fh:
        cache = pickle.load(fh)
    # Build canonical lookup for ensemble archives
    ens_paths = {}
    for fp in sorted(PALMOD_ENSEMBLES.glob("*.lpd")):
        k = canonical(fp.stem)
        ens_paths[k] = fp
        ens_paths[HOLE_TO_SITE.get(k, k)] = fp

    rows_out = []
    for length, bands_here in [(24, ("2_4", "4_6", "6_12")), (96, ("12_24",)), (192, ("24_48",))]:
        sub_all = p0[(p0["source"] == "PALMOD") & (p0["metric"].isin(bands_here))].copy()
        if sub_all.empty:
            continue
        grid = grid_for(length, 0)
        metrics_d = {b: band_bounds(b) for b in bands_here}
        draw_records = []
        compat_sites = 0
        for hole, hgrp in sub_all.groupby("hole"):
            site = hgrp["site"].iloc[0]
            fp = ens_paths.get(hole) or ens_paths.get(site)
            if fp is None:
                continue
            try:
                depth, ages, numbers = archive_age_models(fp, 100)
            except (ValueError, KeyError, BadZipFile):
                continue
            if np.any(np.diff(depth) <= 0):
                continue
            compat_sites += 1
            for sk, srows in hgrp.groupby("series_key"):
                rec = cache[sk]
                bounds = set(srows["young"]) | set(srows["old"])
                local_grid = [w for w in grid if w[0] in bounds]
                obs_mask = np.logical_or.reduce([(rec["age"] >= a) & (rec["age"] < b) for a, b, _ in local_grid])
                med_age = np.interp(rec["depth"][obs_mask], depth, np.median(ages, axis=1), left=np.nan, right=np.nan)
                diff = np.abs(rec["age"][obs_mask] - med_age)
                fin = np.isfinite(diff)
                if fin.mean() < 0.9 or np.nanmedian(diff) > 0.75:
                    continue
                orig_keys = set(srows[["metric", "young", "old"]].itertuples(index=False, name=None))
                for idx_d, draw_id in enumerate(numbers):
                    sim_age = np.interp(rec["depth"], depth, ages[:, idx_d], left=np.nan, right=np.nan)
                    sim_rec = {**rec, "age": sim_age}
                    cands = compute_candidates(sim_rec, local_grid, metrics_d)
                    for pr in make_pairs_for_record(sim_rec, cands, length, 0, 4 * length):
                        if (pr["metric"], pr["young"], pr["old"]) in orig_keys:
                            draw_records.append({
                                "site": site,
                                "series_key": sk,
                                "group": rec["group"],
                                "metric": pr["metric"],
                                "young": pr["young"],
                                "old": pr["old"],
                                "draw": draw_id,
                                "log_ratio_per24": pr["log_ratio_per24"],
                            })
        if not draw_records:
            continue
        ddf = pd.DataFrame(draw_records)
        for band in bands_here:
            bd = ddf[ddf["metric"] == band]
            if bd.empty:
                continue
            # Retain pairs present in >= 50% of 100 age draws
            cnts = bd.groupby(["series_key", "young", "old"])["draw"].nunique().rename("n_draws").reset_index()
            stable = bd.merge(cnts[cnts["n_draws"] >= 50], on=["series_key", "young", "old"])
            if stable.empty:
                continue
            by_draw = (
                stable.groupby(["draw", "site", "group", "series_key"])["log_ratio_per24"]
                .median()
                .groupby(level=["draw", "site", "group"])
                .median()
                .groupby(level=["draw", "site"])
                .median()
            )
            n_sites = by_draw.index.get_level_values("site").nunique()
            n_pairs = stable[["series_key", "young", "old"]].drop_duplicates().shape[0]
            # Baseline on exact same stable pairs
            base_sub = sub_all[sub_all["metric"] == band].merge(
                stable[["series_key", "young", "old"]].drop_duplicates(), on=["series_key", "young", "old"]
            )
            base_site = (
                base_sub.groupby(["site", "group", "series_key"])["log_ratio_per24"]
                .median()
                .groupby(level=["site", "group"])
                .median()
                .groupby(level="site")
                .median()
            )
            rng = np.random.default_rng(SEED)
            samples = [grp.to_numpy()[rng.integers(len(grp), size=4000)] for _, grp in by_draw.groupby(level="site")]
            q025, q50, q975 = np.exp(np.quantile(np.median(samples, axis=0), [0.025, 0.5, 0.975]))
            rows_out.append({
                "band": band,
                "sites": n_sites,
                "stable_pairs": n_pairs,
                "baseline_ratio": float(np.exp(np.median(base_site))),
                "ensemble_median": float(q50),
                "ensemble_lo95": float(q025),
                "ensemble_hi95": float(q975),
            })
    return pd.DataFrame(rows_out)


def run_stats(in_dir: Path = OUT_DIR, out_dir: Path = OUT_DIR, skip_raw_ensembles: bool = False) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    pairs = pd.read_csv(in_dir / "pairs.csv")
    pairs_nb = pd.read_csv(in_dir / "pairs_same_window_neighbors.csv")
    meta = pd.read_csv(in_dir / "site_metadata.csv")
    p0 = pairs[pairs["offset"] == 0].copy()
    p_shf = pairs[pairs["offset"] > 0].copy()

    # Build 5 km spatial cluster mapping
    sp_map = build_spatial_clusters(meta[meta["in_6band_main"]], radius_km=5.0)
    p0["spatial_5km"] = p0["site"].map(sp_map).fillna(p0["site"])
    n_sp_clusters = p0["spatial_5km"].nunique()
    print(f"[P0-2] Loaded {len(p0)} primary 6-band marine pairs ({p0['site'].nunique()} sites -> {n_sp_clusters} spatial 5km clusters).", flush=True)

    # 1. Main 6-band equal-weight comparison (rebuilt main + legacy site-priority comparison)
    band_rows = []
    for pool_name, df_pool in [("rebuilt_main", p0), ("legacy_site_priority", p0[p0["in_legacy_site_priority"]].copy())]:
        for b in PRIMARY_BANDS:
            g = df_pool[df_pool["metric"] == b].copy()
            r = fit_wls_bootstrap(g, compute_old_tw=(pool_name == "rebuilt_main"))
            # Add 5 km spatial clustering for rebuilt_main
            if pool_name == "rebuilt_main":
                rsp = fit_wls_bootstrap(g, cluster_col="spatial_5km")
                r["spatial5km_clusters"] = rsp.get("sites", 0)
                r["spatial5km_point"] = rsp.get("point", np.nan)
                r["spatial5km_site_lo95"] = rsp.get("site_lo95", np.nan)
                r["spatial5km_site_hi95"] = rsp.get("site_hi95", np.nan)
                r["spatial5km_two_lo95"] = rsp.get("two_lo95", np.nan)
                r["spatial5km_two_hi95"] = rsp.get("two_hi95", np.nan)
                # Model-conditional D_max from site 95% CI lower limit (strictly labeled conditional)
                t_lo, t_hi = band_bounds(b)
                f_mid = 1.0 / math.sqrt(t_lo * t_hi)
                s_med = r.get("sar_med_cm_kyr", np.nan)
                lo95_s = r.get("site_lo95", np.nan)
                if np.isfinite(lo95_s) and lo95_s < 1.0:
                    r["D_max_cond_site95_cm2_yr"] = float(-math.log(lo95_s) * (s_med ** 2) / (8.0 * (math.pi ** 2) * (f_mid ** 2) * 24000.0))
                else:
                    r["D_max_cond_site95_cm2_yr"] = np.nan
            band_rows.append({"pool": pool_name, "band": b, "window_kyr": int(g["window"].iloc[0]), **r})
    bands_df = pd.DataFrame(band_rows)
    bands_df.to_csv(out_dir / "bands.csv", index=False, encoding="utf-8-sig")

    # 2. Within-series fixed-effects age-separation slope (all 6 bands)
    wg_rows = []
    for pool_name, df_pool in [("rebuilt_main", p0), ("legacy_site_priority", p0[p0["in_legacy_site_priority"]].copy())]:
        for b in PRIMARY_BANDS:
            g = df_pool[df_pool["metric"] == b].copy()
            r = fit_within_series_gap(g, tw=(b in PRIMARY_BANDS[:3]))
            wg_rows.append({"pool": pool_name, "band": b, **r})
    wg_df = pd.DataFrame(wg_rows)
    wg_df.to_csv(out_dir / "within_gap.csv", index=False, encoding="utf-8-sig")

    # 3. Detailed within-series sensitivity on 2-4 kyr (including PAIRED bootstrap delta for 1.50 vs 1.25
    #    AND gap-distribution balanced 1.50 vs 1.25!)
    g24 = p0[p0["metric"] == "2_4"].copy()
    strict_24 = g24[g24["balance"] <= 1.25].copy()
    elig_strict = strict_24[strict_24.groupby("series_key")["gap"].transform("nunique") >= 2].copy()
    same_ser_loose = g24[g24["series_key"].isin(elig_strict["series_key"].unique())].copy()
    same_site_loose = g24[g24["site"].isin(elig_strict["site"].unique())].copy()

    # Exact paired bootstrap delta (b_1.25 - b_1.50) using identical site & age draws on the same 55+ series
    shared_sites = sorted(same_ser_loose["site"].unique())
    shared_ages = sorted(set(same_ser_loose["young"].unique()) | set(elig_strict["young"].unique()))
    res_loose, s_d_loose, t_d_loose = fit_within_series_gap(
        same_ser_loose, tw=True, return_draws=True, site_order=shared_sites, age_order=shared_ages
    )
    res_strict, s_d_strict, t_d_strict = fit_within_series_gap(
        elig_strict, tw=True, return_draws=True, site_order=shared_sites, age_order=shared_ages
    )
    paired_delta_info = {}
    if s_d_loose is not None and s_d_strict is not None:
        ds = s_d_strict - s_d_loose
        ds_ok = ds[np.isfinite(ds)]
        paired_delta_info["delta_b_point"] = float(res_strict["b_slope"] - res_loose["b_slope"])
        paired_delta_info["ratio_strict_over_loose"] = float(np.exp(res_strict["b_slope"] - res_loose["b_slope"]))
        paired_delta_info["site_delta_lo95"], paired_delta_info["site_delta_hi95"] = [float(x) for x in np.quantile(ds_ok, [0.025, 0.975])]
        paired_delta_info["site_delta_p_two"] = float(min(1.0, 2.0 * (min((ds_ok <= 0).sum(), (ds_ok >= 0).sum()) + 1) / (len(ds_ok) + 1)))
        if t_d_loose is not None and t_d_strict is not None:
            dt = t_d_strict - t_d_loose
            dt_ok = dt[np.isfinite(dt)]
            paired_delta_info["two_delta_lo95"], paired_delta_info["two_delta_hi95"] = [float(x) for x in np.quantile(dt_ok, [0.025, 0.975])]
            paired_delta_info["two_delta_p_two"] = float(min(1.0, 2.0 * (min((dt_ok <= 0).sum(), (dt_ok >= 0).sum()) + 1) / (len(dt_ok) + 1)))

    # Gap-distribution-balanced reweighting of same_ser_loose to match elig_strict's gap distribution
    w_loose_base = equal_site_weights(same_ser_loose)
    w_strict_base = equal_site_weights(elig_strict)
    gap_target = pd.Series(w_strict_base).groupby(elig_strict["gap"].to_numpy()).sum()
    gap_source = pd.Series(w_loose_base).groupby(same_ser_loose["gap"].to_numpy()).sum()
    gap_mult = (gap_target / gap_source).to_dict()
    w_gap_bal = w_loose_base * same_ser_loose["gap"].map(lambda gp: gap_mult.get(gp, 0.0)).to_numpy()
    # Renormalize per site so site weights stay comparable
    s_sums = pd.Series(w_gap_bal).groupby(same_ser_loose["site"].to_numpy()).transform("sum").to_numpy()
    w_gap_bal = np.where(s_sums > 0, w_gap_bal / s_sums, 0.0)
    res_gap_bal = fit_within_series_gap(same_ser_loose, tw=True, custom_weights=w_gap_bal)

    # Same-window 2-4 vs 6-12 frequency contrast for within-series test
    pairkey = ["hole", "site", "source", "series_key", "young", "old", "window"]
    g612 = p0[p0["metric"] == "6_12"][pairkey + ["log_ratio", "log_ratio_per24"]]
    z24_612 = g24.merge(g612, on=pairkey, suffixes=("", "_long"), validate="one_to_one")
    z24_612["log_ratio"] = z24_612["log_ratio"] - z24_612["log_ratio_long"]
    z24_612["log_ratio_per24"] = z24_612["log_ratio_per24"] - z24_612["log_ratio_per24_long"]

    ws_rows = [
        {"scenario": "primary_2_4_full", **fit_within_series_gap(g24, tw=True)},
        {"scenario": "primary_2_4_old_window_tw", **fit_within_series_gap(g24, tw=True, tw_age_col="old")},
        {"scenario": "same_strict_sites_loose_1.50", **fit_within_series_gap(same_site_loose, tw=True)},
        {"scenario": "same_strict_series_loose_1.50", **res_loose},
        {"scenario": "same_strict_series_gap_balanced_1.50", **res_gap_bal},
        {"scenario": "strict_1.25", **res_strict},
        {"scenario": "stable_sar_0.15", **fit_within_series_gap(g24[np.abs(np.log(g24["sar_ratio"])) <= 0.15], tw=True)},
        {"scenario": "young_ge_128ka", **fit_within_series_gap(g24[g24["young"] >= 128], tw=True)},
        {"scenario": "omit_both_KX", **fit_within_series_gap(g24[~g24["site"].isin(["kx212", "kx224"])], tw=True)},
        {"scenario": "omit_LV28_34_2", **fit_within_series_gap(g24[g24["site"] != "lv28342"], tw=True)},
        {"scenario": "frequency_contrast_2_4_over_6_12", **fit_within_series_gap(z24_612, tw=True)},
    ]
    for s_omit in sorted(g24[g24.groupby("series_key")["gap"].transform("nunique") >= 2]["site"].unique()):
        ws_rows.append({"scenario": f"loo_omit_{s_omit}", **fit_within_series_gap(g24[g24["site"] != s_omit], tw=False)})
    ws_df = pd.DataFrame(ws_rows)
    ws_df.to_csv(out_dir / "within_sensitivity.csv", index=False, encoding="utf-8-sig")

    # 4. 1/S^2 Sedimentation-rate scaling test (joint WLS across all 6 bands + leverage + LOO + S-bins)
    sar_rows = []
    for b in PRIMARY_BANDS:
        gb = p0[p0["metric"] == b].copy()
        S_site = gb.groupby("site")["sar_geom"].median()
        for mode in ("site_median", "pair_geom"):
            omit_opts = [([], "none"), (["kx212", "kx224"], "omit_both_KX")] if b in ("2_4", "4_6", "6_12") else [([], "none")]
            for drop, dlabel in omit_opts:
                q = gb[~gb["site"].isin(drop)].copy()
                S_vec = q["site"].map(S_site).to_numpy() if mode == "site_median" else q["sar_geom"].to_numpy()
                inv_s2 = 1.0 / (S_vec ** 2)
                r = fit_wls_bootstrap(q, extra_col=inv_s2)
                # Also compute two-stage site-level Spearman(S_site, y_adj)
                X0, y0, w0 = wls_design(q)
                beta0 = np.linalg.solve((X0.T * w0) @ X0, (X0.T * w0) @ y0)
                q["y_adj"] = y0 - X0[:, 1:] @ beta0[1:]
                sc = q.groupby("site").agg(S=("sar_geom", "median"), y_adj=("y_adj", "median")).reset_index()
                rho_s, p_rho = stats.spearmanr(sc["S"], sc["y_adj"]) if len(sc) >= 5 else (np.nan, np.nan)
                sar_rows.append({
                    "band": b, "rate_mode": mode, "omit": dlabel,
                    "spearman_S_yadj": float(rho_s), "spearman_p": float(p_rho), **r,
                })
    sar_df = pd.DataFrame(sar_rows)
    sar_df.to_csv(out_dir / "sar_scaling.csv", index=False, encoding="utf-8-sig")

    # Leverage, LOO, and S-bin distributions for 2-4 kyr (and 4-6 kyr)
    S24 = g24.groupby("site")["sar_geom"].median()
    inv24 = 1.0 / (S24 ** 2)
    dev24 = (inv24 - inv24.mean()) ** 2
    X24, y24, w24 = wls_design(g24)
    b24_0 = np.linalg.solve((X24.T * w24) @ X24, (X24.T * w24) @ y24)
    g24["y_adj"] = y24 - X24[:, 1:] @ b24_0[1:]
    lev_df = pd.DataFrame({
        "site": S24.index,
        "S_med_cm_kyr": S24.values,
        "inv_S2": inv24.values,
        "x_ss_share": (dev24 / dev24.sum()).values,
        "y_raw_med": g24.groupby("site")["log_ratio_per24"].median().reindex(S24.index).values,
        "y_adj_med": g24.groupby("site")["y_adj"].median().reindex(S24.index).values,
        "n_pairs": g24.groupby("site").size().reindex(S24.index).values,
    }).sort_values("S_med_cm_kyr")
    lev_df.to_csv(out_dir / "sar_leverage_2_4.csv", index=False, encoding="utf-8-sig")

    loo_rows = []
    for s_omit in S24.index:
        q = g24[g24["site"] != s_omit]
        Xq, yq, wq = wls_design(q)
        Xq = np.column_stack([Xq, 1.0 / (q["site"].map(S24).to_numpy() ** 2)])
        gam = float(np.linalg.solve((Xq.T * wq) @ Xq, (Xq.T * wq) @ yq)[-1])
        loo_rows.append({"omit_site": s_omit, "S_med_cm_kyr": float(S24.loc[s_omit]), "gamma": gam})
    pd.DataFrame(loo_rows).sort_values("gamma").to_csv(out_dir / "sar_loo_2_4.csv", index=False, encoding="utf-8-sig")

    # S-bin stratified summary for 2-4 kyr & 4-6 kyr
    bin_rows = []
    edges_bins = [(0, 4, "<4"), (4, 8, "4-8"), (8, 15, "8-15"), (15, 1e6, ">15")]
    for b in ("2_4", "4_6"):
        gb = p0[p0["metric"] == b].copy()
        Xb, yb, wb = wls_design(gb)
        bb0 = np.linalg.solve((Xb.T * wb) @ Xb, (Xb.T * wb) @ yb)
        gb["y_adj"] = yb - Xb[:, 1:] @ bb0[1:]
        S_b = gb.groupby("site")["sar_geom"].median()
        gb["S_site"] = gb["site"].map(S_b)
        for lo_s, hi_s, blbl in edges_bins:
            sub = gb[(gb["S_site"] >= lo_s) & (gb["S_site"] < hi_s)]
            if sub.empty:
                continue
            sc = sub.groupby("site")["y_adj"].median()
            sc_raw = sub.groupby("site")["log_ratio_per24"].median()
            bin_rows.append({
                "band": b, "S_bin_cm_kyr": blbl, "sites": len(sc), "pairs": len(sub),
                "S_median": float(sub.groupby("site")["S_site"].first().median()),
                "R24_raw_site_med": float(np.exp(sc_raw.median())),
                "R24_adj_site_med": float(np.exp(sc.median())),
                "R24_adj_iqr_lo": float(np.exp(sc.quantile(0.25))),
                "R24_adj_iqr_hi": float(np.exp(sc.quantile(0.75))),
                "y_adj_median": float(sc.median()),
            })
    pd.DataFrame(bin_rows).to_csv(out_dir / "sar_bins.csv", index=False, encoding="utf-8-sig")

    # 5. Surface mixed-layer beta_S(f) fit (absolute_sigma=True) on rebuilt 6 bands
    mb = bands_df[bands_df["pool"] == "rebuilt_main"].copy()
    mb["f_mid"] = [1.0 / math.sqrt(band_bounds(b)[0] * band_bounds(b)[1]) for b in mb["band"]]
    fit_sub = mb[mb["sites"] >= 18].copy()  # Well-sampled bands (2-4 to 24-48 kyr)
    f_arr = fit_sub["f_mid"].to_numpy()
    s_arr = fit_sub["sar_med_cm_kyr"].to_numpy()
    bS_arr = fit_sub["beta_S"].to_numpy()
    se_arr = fit_sub["beta_S_se"].to_numpy()

    def _ml_model(f_s_pair, L_cm):
        f_v, s_v = f_s_pair
        x = 2.0 * np.pi * f_v * L_cm / s_v
        return 2.0 * (x ** 2) / (1.0 + x ** 2)

    popt, pcov = optimize.curve_fit(_ml_model, (f_arr, s_arr), bS_arr, p0=[8.0], sigma=se_arr, absolute_sigma=True, bounds=(0.1, 60.0))
    L_fit, L_se = float(popt[0]), float(np.sqrt(pcov[0, 0]))
    chi2_null = float(np.sum((bS_arr / se_arr) ** 2))
    chi2_fit = float(np.sum(((bS_arr - _ml_model((f_arr, s_arr), L_fit)) / se_arr) ** 2))
    ml_json = {
        "bands_used": fit_sub["band"].tolist(),
        "L_fit_cm": L_fit,
        "L_se_abs_cm": L_se,
        "chi2_null": chi2_null,
        "chi2_fit": chi2_fit,
        "delta_chi2": chi2_null - chi2_fit,
        "delta_aic": (chi2_null - chi2_fit) - 2.0,
    }
    (out_dir / "mixed_layer_fit.json").write_text(json.dumps(ml_json, indent=2), encoding="utf-8")

    # 6. Same-window frequency contrasts (using EXACT same window lengths!)
    fc_rows = []
    # Millennial contrasts on W=24
    for s_b, l_b in [("2_4", "6_12"), ("2_4", "4_6"), ("4_6", "6_12")]:
        a_df = p0[p0["metric"] == s_b].copy()
        b_df = p0[p0["metric"] == l_b][pairkey + ["log_ratio", "log_ratio_per24"]]
        m_df = a_df.merge(b_df, on=pairkey, suffixes=("", "_long"), validate="one_to_one")
        m_df["log_ratio"] = m_df["log_ratio"] - m_df["log_ratio_long"]
        m_df["log_ratio_per24"] = m_df["log_ratio_per24"] - m_df["log_ratio_per24_long"]
        fc_rows.append({"contrast": f"{s_b}/{l_b}", "window_kyr": 24, **fit_wls_bootstrap(m_df)})
    # Longer adjacent contrasts from pairs_same_window_neighbors (same window length!)
    if not pairs_nb.empty:
        for win, s_b, l_b in [(96, "6_12", "12_24"), (192, "12_24", "24_48"), (384, "24_48", "48_96")]:
            sub_nb = pairs_nb[pairs_nb["window"] == win]
            a_df = sub_nb[sub_nb["metric"] == s_b].copy()
            b_df = sub_nb[sub_nb["metric"] == l_b][pairkey + ["log_ratio", "log_ratio_per24"]]
            m_df = a_df.merge(b_df, on=pairkey, suffixes=("", "_long"), validate="one_to_one")
            if not m_df.empty:
                m_df["log_ratio"] = m_df["log_ratio"] - m_df["log_ratio_long"]
                m_df["log_ratio_per24"] = m_df["log_ratio_per24"] - m_df["log_ratio_per24_long"]
                fc_rows.append({"contrast": f"{s_b}/{l_b}", "window_kyr": win, **fit_wls_bootstrap(m_df)})
    pd.DataFrame(fc_rows).to_csv(out_dir / "freq_contrasts.csv", index=False, encoding="utf-8-sig")

    # 7. Proxy carrier classification (Table 3) + same-hole paired contrasts (Table S4) + Holm
    proxy_groups = {
        "Detrital": ["Ti", "Al", "K", "Zr"],
        "Redox": ["Fe", "Mn"],
        "Foram_isotopes": ["d18O", "d13C"],
        **{k: [k] for k in ["Ti", "Fe", "Mn", "Al", "K", "Zr", "d18O", "d13C", "d13C_org", "CaCO3", "MgCa", "TOC", "kappa", "Opal", "Ca", "UK37"]},
    }
    pe_rows = []
    for b in PRIMARY_BANDS:
        pool_b = p0[p0["metric"] == b]
        for pname, kinds in proxy_groups.items():
            sub_p = pool_b[pool_b["carrier_kind"].isin(kinds)].copy()
            if sub_p.empty:
                continue
            r = fit_wls_bootstrap(sub_p, group_col="carrier_kind")
            pe_rows.append({"band": b, "proxy": pname, **r})
    pe_df = pd.DataFrame(pe_rows)
    if "site_p_two" in pe_df.columns:
        pe_df["p_Holm_site"] = holm_adjust(pe_df["site_p_two"])
    pe_df.to_csv(out_dir / "proxy_estimates.csv", index=False, encoding="utf-8-sig")

    # Proxy sensitivity: Mn omit LV28-34-2; d18O omit MD98-2162 (St. gigas taxon typo check)
    psens_rows = []
    for b in PRIMARY_BANDS[:3]:
        mn_sub = p0[(p0["metric"] == b) & (p0["carrier_kind"] == "Mn") & (p0["site"] != "lv28342")].copy()
        if not mn_sub.empty:
            psens_rows.append({"check": "Mn_omit_LV28_34_2", "band": b, **fit_wls_bootstrap(mn_sub, group_col="carrier_kind")})
        o18_sub = p0[(p0["metric"] == b) & (p0["carrier_kind"] == "d18O") & (p0["site"] != "md982162")].copy()
        if not o18_sub.empty:
            psens_rows.append({"check": "d18O_omit_MD98_2162", "band": b, **fit_wls_bootstrap(o18_sub, group_col="carrier_kind")})
    pd.DataFrame(psens_rows).to_csv(out_dir / "proxy_sensitivity.csv", index=False, encoding="utf-8-sig")

    # Same-hole, same-window paired carrier contrasts
    pair_tests = [("Mn", "Fe"), ("Fe", "d18O"), ("Fe", "Ti"), ("Mn", "Ti"), ("Redox", "Detrital"), ("Foram_isotopes", "Detrital"), ("d18O", "d13C")]
    pc_rows = []
    sh_keys = ["site", "hole", "metric", "young", "old"]
    for b in PRIMARY_BANDS[:4]:
        pool_b = p0[p0["metric"] == b]
        for a_name, b_name in pair_tests:
            qa = pool_b[pool_b["carrier_kind"].isin(proxy_groups[a_name])]
            qb = pool_b[pool_b["carrier_kind"].isin(proxy_groups[b_name])]
            q = qa.merge(qb, on=sh_keys)
            if q.empty:
                for mode in ("strict_1.05", "same_windows"):
                    pc_rows.append({"band": b, "contrast": f"{a_name}/{b_name}", "mode": mode, "sites": 0, "windows": 0})
                continue
            good = np.ones(len(q), dtype=bool)
            for col_k in ("sar_young", "sar_old", "p50_young", "p50_old"):
                good &= np.abs(np.log(q[f"{col_k}_x"] / q[f"{col_k}_y"])) <= np.log(1.05)
            q["diff"] = q["log_ratio_per24_x"] - q["log_ratio_per24_y"]
            for mode, z in [("strict_1.05", q[good]), ("same_windows", q)]:
                if z.empty:
                    pc_rows.append({"band": b, "contrast": f"{a_name}/{b_name}", "mode": mode, "sites": 0, "windows": 0})
                    continue
                h = z.groupby(sh_keys)["diff"].median().reset_index()
                v_site = h.groupby("site")["diff"].median().to_numpy()
                rec = {"band": b, "contrast": f"{a_name}/{b_name}", "mode": mode, "sites": len(v_site), "windows": len(h), "lower_sites": int((v_site < 0).sum())}
                if len(v_site) >= 5:
                    bs = np.median(np.random.default_rng(SEED).choice(v_site, (B, len(v_site))), axis=1)
                    lo, hi = np.exp(np.quantile(bs, [0.025, 0.975]))
                    rec.update(
                        R=float(np.exp(np.median(v_site))),
                        lo95=float(lo),
                        hi95=float(hi),
                        p_two=float(stats.wilcoxon(v_site, alternative="two-sided").pvalue),
                        p_less=float(stats.wilcoxon(v_site, alternative="less").pvalue),
                    )
                pc_rows.append(rec)
    pc_df = pd.DataFrame(pc_rows)
    if "p_two" in pc_df.columns:
        pc_df["p_Holm_two"] = holm_adjust(pc_df["p_two"])
    pc_df.to_csv(out_dir / "proxy_contrasts.csv", index=False, encoding="utf-8-sig")

    # 8. Climate-stage stratification (Fig. S3 & Sec 3.4 unified source!)
    stage_rows = []
    slices = [
        ("Young 8-32 ka", lambda d: d["young"] == 8),
        ("Young 32-56 ka", lambda d: d["young"] == 32),
        ("Young 56-80 ka", lambda d: d["young"] == 56),
        ("Young 80-104 ka", lambda d: d["young"] == 80),
        ("Both <= 130 ka", lambda d: (d["old"] + d["window"]) <= 130),
        ("Both >= 128 ka", lambda d: d["young"] >= 128),
    ]
    for b in ("2_4", "4_6", "6_12"):
        gb = p0[p0["metric"] == b]
        for slbl, pred in slices:
            sub = gb[pred(gb)]
            if sub.empty:
                continue
            cv = sub.groupby(["site", "group", "series_key"])["log_ratio_per24"].median().groupby(level=[0, 1]).median().groupby(level=0).median().to_numpy()
            w_sub = equal_site_weights(sub)
            wmean = float(np.exp(np.average(sub["log_ratio_per24"].to_numpy(), weights=w_sub)))
            lo, hi = (np.nan, np.nan)
            if len(cv) >= 5:
                draws = np.random.default_rng(SEED).integers(len(cv), size=(B, len(cv)))
                lo, hi = [float(x) for x in np.exp(np.quantile(np.median(cv[draws], axis=1), [0.025, 0.975]))]
            stage_rows.append({
                "band": b, "slice": slbl, "sites": len(cv), "pairs": len(sub),
                "site_median_R24": float(np.exp(np.median(cv))), "site_med_lo95": lo, "site_med_hi95": hi,
                "same_weight_unadj_R24": wmean,
            })
    pd.DataFrame(stage_rows).to_csv(out_dir / "stage_stratified.csv", index=False, encoding="utf-8-sig")

    # 9. Depth/age stratification of apparent sedimentation-rate ratio (diagnostic check)
    sdep_rows = []
    for b in ("2_4", "4_6", "6_12"):
        gb = p0[p0["metric"] == b]
        intervals = [("All primary pairs", lambda d: np.ones(len(d), dtype=bool))]
        if b == "2_4":
            intervals += [("Young window 8-32 ka", lambda d: d["young"] == 8), ("Young window 32-56 ka", lambda d: d["young"] == 32)]
        intervals += [("Young window >= 128 ka", lambda d: d["young"] >= 128)]
        for ilbl, pred in intervals:
            sub = gb[pred(gb)]
            sr = sub.groupby(["site", "group", "series_key"])["sar_ratio"].median().groupby(level=[0, 1]).median().groupby(level=0).median()
            p_w = float(stats.wilcoxon(np.log(sr.to_numpy()), alternative="less").pvalue) if len(sr) >= 5 and ilbl == "All primary pairs" else np.nan
            sdep_rows.append({
                "band": b, "interval": ilbl, "sites": len(sr),
                "median_S_old_over_S_young": float(sr.median()),
                "pct_sites_S_old_lt_S_young": float(100.0 * (sr < 1.0).mean()),
                "wilcoxon_p_less": p_w,
            })
    pd.DataFrame(sdep_rows).to_csv(out_dir / "sar_depth_stratified.csv", index=False, encoding="utf-8-sig")

    # 10. Stepwise WLS decomposition (Unadjusted -> +SAR -> +q50/q90 -> Full)
    decomp_rows = []
    for b in PRIMARY_BANDS:
        gb = p0[p0["metric"] == b]
        X, y, w = wls_design(gb)
        for step_name, cols_idx in [("Unadjusted_same_w", [0]), ("SAR_only", [0, 1]), ("Spacing_only", [0, 2, 3]), ("Full_WLS", [0, 1, 2, 3])]:
            Xs = X[:, cols_idx]
            coef = np.linalg.solve((Xs.T * w) @ Xs, (Xs.T * w) @ y)
            decomp_rows.append({"band": b, "model": step_name, "R24": float(np.exp(coef[0]))})
    pd.DataFrame(decomp_rows).to_csv(out_dir / "wls_decomposition.csv", index=False, encoding="utf-8-sig")

    # 11. Subset robustness (shifted grid, older-no-coarser, basin LOO, source-age splits)
    p0_meta = p0.merge(meta[["site", "basin"]], on="site", how="left")
    rob_rows = []
    for b in ("2_4", "4_6", "6_12", "24_48"):
        gb = p0_meta[p0_meta["metric"] == b]
        # Shifted grid
        sh = p_shf[p_shf["metric"] == b]
        if not sh.empty:
            rob_rows.append({"subset": "Shifted grid (+W/2)", "band": b, **fit_wls_bootstrap(sh)})
        # Older at least as well resolved
        old_ok = gb[(gb["sar_ratio"] >= 1.0 - 1e-8) & (gb["p50_ratio"] <= 1.0 + 1e-8) & (gb["p90_ratio"] <= 1.0 + 1e-8)]
        if old_ok["site"].nunique() >= 5:
            rob_rows.append({"subset": "Older >= younger resolution", "band": b, **fit_wls_bootstrap(old_ok)})
        # Strict 1.25 balance
        st125 = gb[gb["balance"] <= 1.25]
        if st125["site"].nunique() >= 5:
            rob_rows.append({"subset": "Strict matching (<=1.25x)", "band": b, **fit_wls_bootstrap(st125)})
        # Leave-largest-basin-out
        top_basin = gb.groupby("basin")["site"].nunique().idxmax()
        no_top = gb[gb["basin"] != top_basin]
        if no_top["site"].nunique() >= 5:
            rob_rows.append({"subset": f"Excl. largest basin ({top_basin})", "band": b, **fit_wls_bootstrap(no_top)})
    # Source-age splits in 2-4 kyr
    for lbl_s, cond in [
        ("PANGAEA only (>=128 ka)", (p0["source"] == "PANGAEA") & (p0["young"] >= 128)),
        ("PANGAEA only (<128 ka)", (p0["source"] == "PANGAEA") & (p0["young"] < 128)),
        ("PalMod 130k v2.0 (<128 ka)", (p0["source"] == "PALMOD") & (p0["young"] < 128)),
    ]:
        sub = p0[(p0["metric"] == "2_4") & cond]
        if sub["site"].nunique() >= 5:
            rob_rows.append({"subset": lbl_s, "band": "2_4", **fit_wls_bootstrap(sub)})
    pd.DataFrame(rob_rows).to_csv(out_dir / "subset_robustness.csv", index=False, encoding="utf-8-sig")

    # 12. PalMod 100-member age-model ensemble check on rebuilt data
    cache_exists = (in_dir / "raw_series_cache.pkl").exists()
    ens_exists = PALMOD_ENSEMBLES.exists() and any(PALMOD_ENSEMBLES.glob("*.lpd"))
    if skip_raw_ensembles or not (cache_exists and ens_exists):
        print(
            "[P0-2] Skipping PalMod 100-member age-model ensemble check "
            "(requires raw_series_cache.pkl and data/raw/palmod/ensembles/*.lpd; see data/raw/README.md).",
            flush=True,
        )
    else:
        print("[P0-2] Running PalMod 100-member age-model ensemble check...", flush=True)
        ens_df = run_palmod_ensemble_v2(p0, in_dir=in_dir)
        ens_df.to_csv(out_dir / "palmod_ensemble_v2.csv", index=False, encoding="utf-8-sig")

    # Save master JSON summary
    summary_payload = {
        "n_sites_6band": int(p0["site"].nunique()),
        "n_spatial5km_clusters": int(n_sp_clusters),
        "n_holes_6band": int(p0["hole"].nunique()),
        "n_series_6band": int(p0["series_key"].nunique()),
        "n_pairs_6band": int(len(p0)),
        "max_window_end_6band_ka": float((p0["old"] + p0["window"]).max()),
        "paired_150_vs_125_delta": paired_delta_info,
        "mixed_layer_fit": ml_json,
    }
    (out_dir / "p0_summary.json").write_text(json.dumps(summary_payload, indent=2), encoding="utf-8")

    # Print key results immediately
    print("\n=== [P0-2] 6-BAND REBUILT MARINE RESULTS ===")
    print(bands_df[bands_df["pool"] == "rebuilt_main"][
        ["band", "sites", "pairs", "unadjusted_same_weights", "point", "site_lo95", "site_hi95", "two_lo95", "two_hi95", "two_old_lo95", "two_old_hi95", "beta_S", "two_valid"]
    ].round(4).to_string(index=False))

    print("\n=== [P0-2] WITHIN-SERIES AGE-SEPARATION MULTIPLIER exp(b) ===")
    print(wg_df[wg_df["pool"] == "rebuilt_main"][["band", "sites", "series", "pairs", "point", "site_lo95", "site_hi95", "two_lo95", "two_hi95"]].round(4).to_string(index=False))

    print("\n=== [P0-2] 2-4 KYR WITHIN-SERIES SENSITIVITY (KEY ROWS) ===")
    print(ws_df[~ws_df["scenario"].str.startswith("loo_")][["scenario", "sites", "series", "pairs", "point", "site_lo95", "site_hi95", "two_lo95", "two_hi95"]].round(4).to_string(index=False))
    print("  Paired 1.25 - 1.50 bootstrap delta:", json.dumps(paired_delta_info, indent=2))

    print("\n=== [P0-3] 1/S^2 JOINT WLS SCALING ===")
    print(sar_df[sar_df["rate_mode"] == "site_median"][["band", "omit", "sites", "point", "site_lo95", "site_hi95", "two_lo95", "two_hi95", "spearman_S_yadj", "spearman_p"]].round(4).to_string(index=False))
    print("\n  Mixed-layer fit:", json.dumps(ml_json, indent=2))


def main() -> None:
    parser = argparse.ArgumentParser(description="Compute primary statistical tables from pairs.csv")
    parser.add_argument("--in-dir", type=Path, default=OUT_DIR, help="Directory containing pairs.csv & site_metadata.csv")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR, help="Directory for output CSV/JSON tables")
    parser.add_argument("--skip-raw-ensembles", action="store_true", help="Skip raw PalMod age-model ensemble recomputation")
    args = parser.parse_args()
    run_stats(in_dir=args.in_dir, out_dir=args.out_dir, skip_raw_ensembles=args.skip_raw_ensembles)


if __name__ == "__main__":
    main()
