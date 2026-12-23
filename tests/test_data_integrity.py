"""Automated integrity checks for the manuscript-free code & data release.

Run from repository root:
    python -m unittest discover -s tests -v
"""

from __future__ import annotations

import json
import re
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = REPO_ROOT / "data" / "processed"
FIG_DIR = REPO_ROOT / "outputs" / "figures"

sys.path.insert(0, str(REPO_ROOT / "src" / "analysis"))
import config  # noqa: E402
from stats_core import equal_site_weights  # noqa: E402


class TestReleaseCleanliness(unittest.TestCase):
    def test_no_manuscript_or_draft_files(self) -> None:
        forbidden_suffixes = {".docx", ".doc", ".html", ".htm", ".bib", ".pkl", ".zip"}
        forbidden_dirs = {"manuscript", "export"}
        offenders = []
        for path in REPO_ROOT.rglob("*"):
            rel = path.relative_to(REPO_ROOT)
            if "__pycache__" in rel.parts or ".git" in rel.parts:
                continue
            if any(part in forbidden_dirs for part in rel.parts):
                offenders.append(str(rel))
            elif path.is_file() and (
                path.suffix.lower() in forbidden_suffixes or path.name.startswith("~$")
            ):
                offenders.append(str(rel))
        self.assertEqual(offenders, [], f"Forbidden manuscript/artifact files found: {offenders}")

    def test_no_legacy_paths_in_src(self) -> None:
        bad_pat = re.compile(r"step1/|step2/|pilot_palmod|v2_marine|manuscript/figures|manuscript/data_contract")
        hits = []
        for py in (REPO_ROOT / "src").rglob("*.py"):
            text = py.read_text(encoding="utf-8")
            for idx, line in enumerate(text.splitlines(), 1):
                if bad_pat.search(line):
                    hits.append(f"{py.relative_to(REPO_ROOT)}:{idx}: {line.strip()}")
        self.assertEqual(hits, [], f"Legacy workspace paths remain: {hits}")

    def test_all_python_modules_compile(self) -> None:
        py_files = sorted((REPO_ROOT / "src").rglob("*.py"))
        self.assertGreaterEqual(len(py_files), 15)
        for py in py_files:
            compile(py.read_text(encoding="utf-8"), str(py), "exec")

    def test_raw_directory_write_guardrail(self) -> None:
        with self.assertRaises(PermissionError):
            config.ensure_writable_output(REPO_ROOT / "data" / "raw" / "should_fail.csv")
        allowed = config.ensure_writable_output(PROC_DIR / "test_ok.csv")
        self.assertEqual(allowed, (PROC_DIR / "test_ok.csv").resolve())


class TestProcessedDataIntegrity(unittest.TestCase):
    def test_doi_manifest_and_exclusions(self) -> None:
        dois = pd.read_csv(PROC_DIR / "SI_dataset_dois.csv")
        excl = pd.read_csv(PROC_DIR / "SI_excluded_dois.csv")
        self.assertEqual(len(dois), 1127)
        self.assertEqual(int(dois["in_primary_pairs"].sum()), 66)
        self.assertEqual(len(excl), 232)

    def test_pairs_and_site_invariants(self) -> None:
        pairs = pd.read_csv(PROC_DIR / "pairs.csv")
        p0 = pairs[pairs["offset"] == 0].copy()
        meta = pd.read_csv(PROC_DIR / "site_metadata.csv")
        self.assertEqual(int(p0["site"].nunique()), 129)
        self.assertEqual(len(p0), 5749)
        self.assertEqual(set(meta["site"]) & config.KNOWN_NON_MARINE_SITES, set())
        pos_elev = meta[meta["elev_m"].notna() & (meta["elev_m"] >= 0)]
        self.assertTrue(pos_elev.empty)

        for band in config.PRIMARY_BANDS:
            gb = p0[p0["metric"] == band]
            self.assertFalse(gb.empty, f"Missing band {band}")
            w = equal_site_weights(gb)
            sums = pd.Series(w).groupby(gb["site"].to_numpy()).sum()
            self.assertTrue(np.allclose(sums.to_numpy(), 1.0, atol=1e-10))

    def test_summary_tables_and_json_contracts(self) -> None:
        bands = pd.read_csv(PROC_DIR / "bands.csv")
        rebuilt = bands[bands["pool"] == "rebuilt_main"]
        self.assertEqual(set(rebuilt["band"]), set(config.PRIMARY_BANDS))

        ml = json.loads((PROC_DIR / "mixed_layer_fit.json").read_text(encoding="utf-8"))
        self.assertIn("delta_chi2", ml)
        self.assertIn("delta_aic", ml)

        kn = json.loads((PROC_DIR / "key_numbers.json").read_text(encoding="utf-8"))
        self.assertIn("bands", kn)
        self.assertIn("sar_scaling_2_4", kn)

    def test_expected_processed_table_count(self) -> None:
        files = sorted(p.name for p in PROC_DIR.iterdir() if p.is_file())
        self.assertEqual(len(files), 30, f"Unexpected file count in data/processed/: {files}")


class TestFiguresIntegrity(unittest.TestCase):
    def test_all_six_manuscript_figures_valid(self) -> None:
        expected = (
            "fig1_global_sites.png",
            "fig2_core_examples.png",
            "fig3_multiband_and_within.png",
            "fig4_sar_and_mixedlayer.png",
            "fig5_frequency_and_sensitivity.png",
            "figS1_climate_stages.png",
        )
        actual_pngs = sorted(p.name for p in FIG_DIR.glob("*.png"))
        self.assertEqual(actual_pngs, sorted(expected))
        for name in expected:
            path = FIG_DIR / name
            self.assertTrue(path.is_file(), f"Missing figure: {path}")
            self.assertGreater(path.stat().st_size, 10_000, f"Figure too small: {path}")
            with Image.open(path) as img:
                w, h = img.size
                self.assertGreater(w, 800, f"Unexpectedly narrow figure {name}: {w}x{h}")
                self.assertGreater(h, 600, f"Unexpectedly short figure {name}: {w}x{h}")


if __name__ == "__main__":
    unittest.main()
