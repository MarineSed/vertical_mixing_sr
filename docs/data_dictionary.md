# Data Dictionary (`data/processed/`)

## Primary Manuscript Datasets & Statistical Tables

| File | Description & Manuscript Reference |
|---|---|
| `SI_dataset_dois.csv` | Dataset S1 listing all 1,127 screened PANGAEA DOIs, metadata, and inclusion flags (66 contributing to the 129-site primary compilation; Section 2.2, Text S1). |
| `SI_excluded_dois.csv` | Logged PANGAEA exclusions (non-marine lacustrine sites, age-unit/range checks, non-proxy columns; Text S1). |
| `excluded_records.csv` | Screening log of 254 excluded PANGAEA entries across 232 DOIs; 66 DOIs are flagged by the non-marine filter (Text S1). |
| `manual_audit_8series.csv` | Forensic audit trace of all 188 rows carrying an `audit_note`, including the 8 borderline proxy columns flagged during classification (Text S1). |
| `site_metadata.csv` & `series_inventory.csv` | Site coordinates, water depth, ocean basin, source archive, and screened series inventory (130 site rows total, 129 with `in_6band_main == True`; 457 series rows total, 455 with `in_6band_main == True`; Fig. 1, Section 2.2). |
| `fig2_core_ratios.csv` | Geometric-mean older-to-younger power ratios and matched pair counts for the two illustrative cores MD01-2380 and GeoB4317-2 (Fig. 2, Section 3.1). |
| `pairs.csv` | Matched older–younger window pairs across 6 bands (11,034 rows total: 5,749 primary pairs with `offset == 0`, plus 5,285 shifted-grid pairs with `offset > 0` used in Table S3), with power ratios, age separations $\Delta t_i$, $S$, $q_{50}$, and $q_{90}$ (Section 2.3, Eqs. (4)–(10)). Equal-site weights are calculated for each analysis subset by `equal_site_weights()` in `stats_core.py`. They are not stored in the CSV. |
| `pairs_all_7bands.csv` | Extended window-pair table spanning all 7 bands, including the sparse 96–192 kyr band ($W=768$ kyr; 3 sites, omitted per Text S1). |
| `pairs_same_window_neighbors.csv` | Same-record, identical-window multi-band neighbor pairs supporting frequency contrasts (Fig. 5, Section 2.4). |
| `bands.csv` | Equal-site WLS estimates across all 6 period bands ($R_{24}$, $\beta_S$, SEs, site & two-way bootstrap 95% CIs, unscaled geometric means, site-median $\Delta t$, and band-median $S_b$; Table 2, Fig. 3a, Fig. 4b, Eqs. (8)–(10)). |
| `within_gap.csv` & `within_sensitivity.csv` | Within-series fixed-effects age-separation multipliers ($e^b$ per $+W$) and sensitivity checks on the fixed 56 multi-gap series including paired $\Delta b$ (Fig. 3b, Table S2, Eq. (11)). |
| `sar_scaling.csv` | Joint WLS $1/S_{\mathrm{rep}}^2$ slope estimates ($\hat{\gamma}$), site & two-way 95% CIs, and omit-KX21-2/KX22-4 sensitivity runs (Section 3.3, Fig. 4a, Eqs. (8)–(9)). |
| `sar_leverage_2_4.csv` & `sar_loo_2_4.csv` | Site-level 2–4 kyr adjusted medians, $S_{\mathrm{rep}}$, pair counts, $1/S_{\mathrm{rep}}^2$ leverage shares, and leave-one-site-out $\hat{\gamma}$ checks (Fig. 4a, Section 3.3). |
| `sar_bins.csv` & `sar_depth_stratified.csv` | Sedimentation-rate-class medians and IQRs (`<4`, `4–8`, `8–15`, `>15 cm kyr^-1`; Fig. 4a) and older/younger apparent $S$ ratio stratification. |
| `mixed_layer_fit.json` | Approximate 5-band surface mixed-layer thickness fit ($L$, $\pm 1$ SE, $\chi^2_{\mathrm{null}}$, $\chi^2_{\mathrm{fit}}$, $\Delta\chi^2$, $\Delta\mathrm{AIC}$; Eqs. (1)–(2), Fig. 4b, Section 3.3). |
| `freq_contrasts.csv` | Same-window short-to-long-period standardized power-ratio contrasts $R_{24,\mathrm{short}}/R_{24,\mathrm{long}}$ with site & two-way 95% CIs (Fig. 5, Section 3.2). |
| `proxy_estimates.csv` & `proxy_sensitivity.csv` | Proxy-type WLS estimates ($R_{24}$, site 95% CIs, Holm-adjusted $p_{\mathrm{Holm}}$ across 59 estimable proxy-by-band tests, and LV28-34-2 leave-out check; Table 3, Section 3.3). |
| `proxy_contrasts.csv` | Within-hole, same-window, resolution-matched ($\le 1.05\times$ in $S$ and $q_{50}$) paired proxy contrasts with Wilcoxon $p$ and Holm $p_{\mathrm{Holm}}$ across 36 estimable contrasts (56 rows total across `strict_1.05` and `same_windows` modes; Table S4, Section 2.4). |
| `wls_decomposition.csv` | Stepwise covariate decomposition of equal-site weighted $R_{24}$ across all six bands; Table S1 presents the three millennial bands (Eq. (9)). |
| `subset_robustness.csv` & `palmod_ensemble_v2.csv` | Spatial 5 km cluster, shifted-grid ($+W/2$), older $\ge$ younger resolution, strict $\le 1.25\times$, Pacific-excluded, repository/age-split, and PalMod 100-member age-model ensemble robustness tests (Table S3). |
| `stage_stratified.csv` | Late Quaternary climate-stage stratification of site-median $R_{24}$ across 2–4, 4–6, and 6–12 kyr (Fig. S1, Section 3.1). |
| `p0_summary.json`, `key_numbers.json`, & `key_numbers.tex` | Master structured summaries and machine-readable numerical contract exported from the processed tables above. |

## Key fields in `pairs.csv`

| Field | Meaning |
|---|---|
| `site`, `hole`, `series_key`, `group` | Geographic site, physical hole, individual proxy series, and proxy group used for pairing and hierarchical weighting. |
| `metric`, `window`, `offset` | Target period band, window length (kyr), and age-grid shift (kyr). |
| `young`, `old`, `gap` | Younger and older window start ages (ka BP), and their difference (kyr). |
| `sar_young`, `sar_old`, `sar_geom` | Apparent linear sedimentation rates (cm/kyr) and their geometric mean. |
| `p50_young`, `p50_old`, `p90_young`, `p90_old` | Median and 90th-percentile sample spacings (kyr). |
| `sar_ratio`, `p50_ratio`, `p90_ratio` | Older-to-younger covariate ratios (dimensionless). |
| `balance` | Largest fold difference among the three matching covariates (dimensionless). |
| `log_ratio`, `log_ratio_per24` | Natural logarithm of older-to-younger band power and the same quantity multiplied by 24 divided by `gap`. |

For the WLS analysis, each site receives equal total weight, divided equally among its proxy groups, series within each group, and matched pairs within each series. The code assigns total weight 1 per site, which is equivalent to Eq. (10) up to a common normalization factor.
