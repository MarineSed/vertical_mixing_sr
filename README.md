# Data and Code Companion: Burial Attenuation of Paleoclimate Signals in Marine Sediments

Reproducible analysis scripts, plotting modules, derived datasets, DOI metadata, and final figure PNGs supporting **"Does Burial Progressively Attenuate Paleoclimate Signals in Marine Sediments?"**

> **Note:** This archive contains **code, derived data tables, metadata, and final figure images**.

## Repository Structure

```text
vertical_mixing_code_data/
├── README.md                              # Overview, environment & reproduction guide
├── requirements.txt                       # Python runtime dependencies
├── .gitignore                             # Ignores caches, large raw archives, and draft files
├── data/
│   ├── raw/
│   │   └── README.md                      # Read-only guardrail & external raw archive layout (PANGAEA / PalMod v2.0)
│   └── processed/                         # 30 bundled derived CSV/JSON/TeX tables
│       ├── SI_dataset_dois.csv            # Dataset S1: 1,127 screened PANGAEA DOIs (66 contributing)
│       ├── SI_excluded_dois.csv           # Logged PANGAEA exclusions
│       ├── fig2_core_ratios.csv           # Summary ratios for Fig. 2 illustrative cores
│       ├── key_numbers.json / .tex        # Canonical numerical contract
│       └── *.csv / *.json                 # Primary analysis tables (pairs, bands, SAR scaling, etc.)
├── src/
│   ├── analysis/
│   │   ├── config.py                      # Repository-relative paths, read-only guardrail & proxy rules
│   │   ├── analyze.py                     # PalMod LiPD archive/ensemble downloader & spectral helpers
│   │   ├── rebuild_raw.py                 # Full raw PANGAEA + PalMod v2.0 compilation & window-pair extraction
│   │   ├── stats_core.py                  # Core WLS, bootstrap, 1/S_rep^2 scaling, mixed-layer fit & robustness tests
│   │   ├── recompute_from_pairs.py        # Direct reviewer entrypoint: recompute main stats from bundled pairs.csv
│   │   └── verify_p0.py                   # Structural-invariant verification script
│   └── plotting/
│       ├── plot_fig1_site_map.py          # Fig. 1 global 129-site distribution map & basin counts
│       ├── plot_fig2_cores.py             # Fig. 2 illustrative marine proxy cores (MD01-2380, GeoB4317-2)
│       ├── plot_fig3_multiband_within.py  # Fig. 3 six-band R24 & within-series age-separation multipliers
│       ├── plot_fig4_sar_and_mixedlayer.py# Fig. 4 site-level R24 vs S_rep & surface mixed-layer beta_S(f) fit
│       ├── plot_fig5_freq_sensitivity.py  # Fig. 5 same-window short-to-long-period power-ratio contrasts
│       └── plot_figS1_climate_stages.py   # Fig. S1 late Quaternary climate-stage stratification
├── outputs/
│   └── figures/                           # Final rendered figure PNGs matching the manuscript (fig1–fig5, figS1)
├── docs/
│   └── data_dictionary.md                 # Field definitions & manuscript cross-references for data/processed/
└── tests/
    └── test_data_integrity.py             # Automated checks on processed tables, metadata, scripts & figures
```

## Environment Setup

- **Python**: `3.10+` (tested with `3.13`)

```bash
pip install -r requirements.txt
```

Optional mapping packages (`cartopy`, `geopandas`, `pyogrio`) are listed in `requirements.txt` for high-resolution Robinson coastlines in `src/plotting/plot_fig1_site_map.py`. Without these optional packages, `plot_fig1_site_map.py` still runs using fallback rendering, and the high-resolution final PNG is already included in `outputs/figures/fig1_global_sites.png`.

## Verification & Reproduction

### 1. Run Automated Data, Invariant & Figure Integrity Tests
Runs immediately with the bundled files (no external raw archives required):

```bash
python -m unittest discover -s tests -v
python src/analysis/verify_p0.py
```

### 2. Recompute Primary Statistical Tables Directly from Bundled `pairs.csv`
Reviewers can recompute all primary statistical tables (`bands.csv`, `within_gap.csv`, `within_sensitivity.csv`, `sar_scaling.csv`, `sar_leverage_2_4.csv`, `sar_bins.csv`, `mixed_layer_fit.json`, `freq_contrasts.csv`, `proxy_estimates.csv`, `proxy_contrasts.csv`, `wls_decomposition.csv`, `subset_robustness.csv`, `stage_stratified.csv`) directly from the bundled `data/processed/pairs.csv` without downloading raw archives or overwriting bundled files:

```bash
python src/analysis/recompute_from_pairs.py --out-dir outputs/recomputed_check --verify
```

*(Note: Recomputing the PalMod 100-member age-model ensemble rows in Table S3 / `palmod_ensemble_v2.csv` requires the raw PalMod ensemble `.lpd` files and `raw_series_cache.pkl` produced by step 4 below.)*

### 3. Regenerate Manuscript Figures from Bundled Processed Tables
These scripts reproduce the exact final manuscript figures directly from `data/processed/`:

```bash
python src/plotting/plot_fig1_site_map.py
python src/plotting/plot_fig3_multiband_within.py
python src/plotting/plot_fig4_sar_and_mixedlayer.py
python src/plotting/plot_fig5_freq_sensitivity.py
python src/plotting/plot_figS1_climate_stages.py
```

Notes:
- `outputs/figures/fig1_global_sites.png` through `fig5_frequency_and_sensitivity.png` and `figS1_climate_stages.png` are the exact final PNGs accompanying the manuscript.
- `src/plotting/plot_fig2_cores.py` reads the raw PANGAEA text files for MD01-2380 (`PANGAEA.983460`) and GeoB4317-2 (`PANGAEA.184609`) from `data/raw/pangaea_global_cache/`.

### 4. Full Pipeline Rebuild from Original External Archives
After placing the unmodified PANGAEA downloads, `PalMod2_0_0.zip`, and the required PalMod age-model ensemble files (`data/raw/palmod/ensembles/*.lpd`) under `data/raw/` (see [`data/raw/README.md`](data/raw/README.md)):

```bash
python src/analysis/rebuild_raw.py
python src/analysis/stats_core.py
python src/analysis/verify_p0.py
```

## License

- **Code** (`src/`, `tests/`): MIT License.
- **Derived data and documentation** (`data/processed/`, `docs/`): Creative Commons Attribution 4.0 International (CC BY 4.0).
- **Rendered manuscript figures** (`outputs/figures/`): Excluded from CC BY 4.0; provided for peer review and reproducibility verification only and governed by the associated article's publishing agreement upon acceptance.
- **Upstream paleoclimate records** remain governed by their respective PANGAEA / PalMod v2.0 archive terms and original citations. See [`LICENSE`](LICENSE).

## Data Sources & Citation

Original paleoclimate records remain the property of their respective authors and public repositories:
- **PANGAEA**: Diepenbroek et al. (2002); cite individual dataset DOIs listed in `data/processed/SI_dataset_dois.csv`.
- **PalMod 130k marine palaeoclimate data synthesis v2.0**: Jonkers et al. (2026a, https://doi.org/10.5194/essd-18-3013-2026; 2026b, https://doi.org/10.1594/PANGAEA.984602).
