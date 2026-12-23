# Raw Data Directory (Read-Only)

This directory is reserved for **read-only external source archives**. Do **not** modify, overwrite, or commit large raw downloads. All processed tables are written exclusively to `data/processed/` (enforced by `src/analysis/config.py:ensure_writable_output()`).

## Expected Layout for Full Raw-Archive Rebuilds

To rerun `src/analysis/rebuild_raw.py`, `src/analysis/stats_core.py` (including the PalMod 100-member age-model ensemble sensitivity analysis), or `src/plotting/plot_fig2_cores.py` from original public records, place the unmodified downloads at:

```text
data/raw/
├── pangaea_global_cache/              # Tab-delimited PANGAEA downloads named doi_10.1594_PANGAEA.<ID>.txt
└── palmod/
    ├── PalMod2_0_0.zip                # PalMod 130k marine paleoclimate synthesis v2.0 (Jonkers et al., 2026a, 2026b)
    └── ensembles/                     # REQUIRED for PalMod 100-member age-model ensemble sensitivity (Table S3)
```

## Primary External Data Sources & Acquisition

1. **PANGAEA** (1,127 screened tab-delimited paleoclimate datasets; Diepenbroek et al., 2002)
   - Complete DOI manifest: `../processed/SI_dataset_dois.csv` (Dataset S1; 66 DOIs contribute to the 129-site pure-marine compilation)
   - Logged exclusions: `../processed/SI_excluded_dois.csv`
   - For each row in `SI_dataset_dois.csv`, download the tab-delimited text version of the `doi` (for example, `https://doi.pangaea.de/10.1594/PANGAEA.983460?format=textfile`), retaining the original metadata header and saving it under the exact `filename` in the manifest in `pangaea_global_cache/`. The complete rebuild uses all 1,127 listed files. Figure 2 requires the two downloads for PANGAEA.983460 and PANGAEA.184609.
2. **PalMod 130k Marine Palaeoclimate Data Synthesis v2.0** (475 LiPD marine archives; Jonkers et al., 2026a, 2026b)
   - Data paper: https://doi.org/10.5194/essd-18-3013-2026
   - Dataset DOI: https://doi.org/10.1594/PANGAEA.984602
   - Official LiPD archive: https://lipdverse.org/PalMod/2_0_0/PalMod2_0_0.zip
3. **PalMod Bacon Age-Model Ensemble Files (`data/raw/palmod/ensembles/*.lpd`) — Required for Table S3 Chronology-Ensemble Sensitivity**
   - Reproducing the PalMod 100-member age-model ensemble rows in Table S3 (`data/processed/palmod_ensemble_v2.csv`) requires the per-site Bacon posterior chronology ensemble LiPD files (`<site>.lpd`, hosted at `<lipdverseLink>/<archive_stem>-ensemble.lpd` as recorded in each record's `metadata.jsonld` inside `PalMod2_0_0.zip` and archived via https://doi.org/10.1594/PANGAEA.984602).
   - From the repository root, with `curl` available, fetch `PalMod2_0_0.zip` and the matched-site ensemble archives into `data/raw/palmod/` via the following command. It also downloads two auxiliary PANGAEA files used by the PalMod screening script.
     ```bash
     python src/analysis/analyze.py --download --download-ensembles
     ```
   - The full statistical rebuild requires both the raw-series cache and the ensemble files. If either is missing, `stats_core.py` skips the chronology-ensemble check. The other primary statistical analyses can be recomputed from the bundled `pairs.csv`, `pairs_same_window_neighbors.csv`, and `site_metadata.csv` using `python src/analysis/recompute_from_pairs.py --verify`.

## Why Raw Archives Are Not Bundled

The original external downloads are several hundred megabytes in total and are already permanently archived at PANGAEA and LiPDverse/PalMod. The derived statistical tables required to inspect and reproduce the main statistical results are bundled under `../processed/`. Figure 2 and the chronology-ensemble rebuild additionally require the external source files described above.
