"""Thin CLI entrypoint to recompute primary statistical tables directly from the
bundled processed datasets (`data/processed/pairs.csv`,
`data/processed/pairs_same_window_neighbors.csv`, and
`data/processed/site_metadata.csv`) without requiring raw external archives.

Run from repository root:
    python src/analysis/recompute_from_pairs.py --out-dir outputs/recomputed_check --verify
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config  # noqa: E402
import stats_core  # noqa: E402


def compare_tables(ref_dir: Path, new_dir: Path) -> None:
    """Compare key recomputed point estimates against bundled reference tables."""
    ref_b = pd.read_csv(ref_dir / "bands.csv").query("pool == 'rebuilt_main'").set_index("band")
    new_b = pd.read_csv(new_dir / "bands.csv").query("pool == 'rebuilt_main'").set_index("band")
    max_diff_r24 = float(np.max(np.abs(ref_b["point"] - new_b["point"])))
    max_diff_bs = float(np.max(np.abs(ref_b["beta_S"] - new_b["beta_S"])))

    ref_wg = pd.read_csv(ref_dir / "within_gap.csv").query("pool == 'rebuilt_main'").set_index("band")
    new_wg = pd.read_csv(new_dir / "within_gap.csv").query("pool == 'rebuilt_main'").set_index("band")
    max_diff_eb = float(np.max(np.abs(ref_wg["point"] - new_wg["point"])))

    ref_ml = json.loads((ref_dir / "mixed_layer_fit.json").read_text(encoding="utf-8"))
    new_ml = json.loads((new_dir / "mixed_layer_fit.json").read_text(encoding="utf-8"))
    diff_L = abs(float(ref_ml["L_fit_cm"]) - float(new_ml["L_fit_cm"]))

    print("\n=== Reproducibility Comparison vs Bundled data/processed/ ===")
    print(f"  Max |Δ R_24| (6 bands)    : {max_diff_r24:.3e}")
    print(f"  Max |Δ beta_S| (6 bands)  : {max_diff_bs:.3e}")
    print(f"  Max |Δ exp(b)| (within)   : {max_diff_eb:.3e}")
    print(f"  |Δ L_fit| (mixed layer)   : {diff_L:.3e} cm")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=config.ROOT / "outputs" / "recomputed_check",
        help="Output directory for recomputed CSV/JSON tables (must not be inside data/raw/).",
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Compare recomputed headline statistics against bundled data/processed/ tables.",
    )
    args = parser.parse_args()
    out_dir = config.ensure_writable_output(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    stats_core.run_stats(in_dir=config.OUT_DIR, out_dir=out_dir, skip_raw_ensembles=True)
    if args.verify:
        compare_tables(config.OUT_DIR, out_dir)


if __name__ == "__main__":
    main()
