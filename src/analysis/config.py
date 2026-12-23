"""Shared configuration, read-only guardrails, site/hole mappings, and audited
proxy/carrier classification rules for the v2 pure-marine P0 rebuild.

Raw directories (`data/raw/pangaea_global_cache/`, `data/raw/palmod/`) are strictly
read-only; all v2 outputs are written exclusively to `data/processed/`.
"""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW_DIR = ROOT / "data" / "raw"
CACHE = RAW_DIR / "pangaea_global_cache"
PALMOD_ZIP = RAW_DIR / "palmod" / "PalMod2_0_0.zip"
PALMOD_ENSEMBLES = RAW_DIR / "palmod" / "ensembles"
OUT_DIR = ROOT / "data" / "processed"
FIG_DIR = ROOT / "outputs" / "figures"


def ensure_writable_output(path: Path) -> Path:
    """Guardrail preventing any write operation inside read-only `data/raw/`."""
    resolved = path.resolve()
    raw_resolved = RAW_DIR.resolve()
    if resolved == raw_resolved or raw_resolved in resolved.parents:
        raise PermissionError(f"Refusing to write inside read-only raw directory: {resolved}")
    return resolved

SEED = 20261122
N_BOOT = 5000

# Primary 6 period bands (2-96 kyr); 96_192 is computed only for transparent audit
PRIMARY_BANDS = ("2_4", "4_6", "6_12", "12_24", "24_48", "48_96")
AUDIT_ALL_BANDS = ("2_4", "4_6", "6_12", "12_24", "24_48", "48_96", "96_192")

# Window configurations: (window_kyr, primary_bands, neighbor_bands_on_same_window)
BAND_CONFIG = (
    (24, ("2_4", "4_6", "6_12"), ()),
    (96, ("12_24",), ("6_12",)),
    (192, ("24_48",), ("12_24",)),
    (384, ("48_96",), ("24_48",)),
    (768, ("96_192",), ("48_96",)),
)

MAX_AGE_GRID = 5200  # Upper scan ceiling (pure-marine records end naturally ~3.85 Ma)

# Verified same-site drilling holes and cross-repository identical-core aliases.
# Original physical holes (`hole`) are ALWAYS preserved; `site` is used for equal
# site weighting and site-clustered inference.
HOLE_TO_SITE = {
    "363u1483a": "363u1483",
    "363u1483b": "363u1483",
    "363u1483c": "363u1483",
    "361u1475b": "361u1475",
    "361u1475e": "361u1475",
    "361u1475f": "361u1475",
    "353u1448": "u1448",
    "kx973212": "kx212",
    "md063047b": "md063047",
}

# Explicit non-marine keywords in PANGAEA metadata headers (checked alongside elevation >= 0)
NON_MARINE_HEADER_RE = re.compile(
    r"\b(lake\s+water\s+depth|lacustrine|crater\s+lake|crater\s+basin|paleolake|palaeolake|"
    r"maar|peat|bog|mire|loess|speleothem|stalagmite|ice\s+core|lake\s+[a-z]+|icdp)\b",
    re.I,
)
# Known continental/lacustrine canonical keys (verified from raw PANGAEA headers)
KNOWN_NON_MARINE_SITES = {
    "asea1",
    "co1202",
    "co1412",
    "icdp200403pi7",
    "icdp50451",
    "orakeibasin2016",
    "rod11",
    "rze17",
}

# Ocean basin lookup overrides (for sites near boundaries)
MANUAL_COORDS = {
    # IODP Site 353-U1446 (Mahanadi Basin, Bay of Bengal, -1430 m; PANGAEA header omitted elev)
    "353u1446": (19.0840, 85.7350, -1430.0),
}


def canonical(name: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(name).lower())


def classify_series(source: str, hole: str, doi: str, raw_group: str, proxy_name: str) -> dict:
    """Apply the audited two-tier inclusion contract:
      - `main_eligible`: True for all genuine primary solid-phase paleoclimate proxies.
      - `carrier_kind`: Geochemical carrier label for proxy-stratified & paired tests
        ('Excluded' if not eligible for single-carrier proxy tests).

    Incorporates the complete manual forensic audit of all 8 previously screened-out series:
      1. `SR [cm/ka]` (1751075a, ew950417pc): Sedimentation Rate -> EXCLUDE both.
      2. `δ18Osw [‰]` (so25758): Derived 2-proxy seawater d18O -> EXCLUDE both.
      3. `δ13C Corg [‰ PDB]` (1751075a, geob10163): Organic carbon d13C -> KEEP main (`composition`), carrier `d13C_org`.
      4. `G_ruber_d13C_per_mil_PDB` (md052897): Mislabeled PalMod variableName='d18O' -> KEEP both, fix `group='d13C'`, `carrier_kind='d13C'`.
      5. `St. gigas δ18O [‰ PDB]` (md982162, PANGAEA.950060): Planktic foram d18O with PANGAEA taxon typo -> KEEP main (`d18O`), carrier `d18O` (flagged `audit_note` for sensitivity).
      6. `merged` (geob44112, PalMod TS_014): Merged multi-species benthic foram d18O -> KEEP both (`d18O`).
    """
    p = str(proxy_name).strip()
    pl = p.lower().replace("δ", "d").replace("′", "'")
    g = str(raw_group).strip()

    # 1. Hard exclusions (non-proxy physical rates, derived multi-proxy reconstructions, deltas)
    if re.match(r"^SR\s*\[", p):
        return {
            "main_eligible": False,
            "group": "excluded",
            "carrier_kind": "Excluded",
            "audit_note": "sedimentation_rate_not_Sr",
        }
    if re.search(r"18osw|d18osw|seawater", pl):
        return {
            "main_eligible": False,
            "group": "excluded",
            "carrier_kind": "Excluded",
            "audit_note": "derived_two_proxy_seawater_d18O",
        }
    if re.search(r"Δδ|delta\s*d18o|gradient|diff", p, re.I):
        return {
            "main_eligible": False,
            "group": "excluded",
            "carrier_kind": "Excluded",
            "audit_note": "derived_isotope_difference",
        }

    # 2. Organic carbon d13C (valid paleoclimate proxy, distinct carrier from foram carbonate d13C)
    if ("13c" in pl) and re.search(r"corg|org", pl):
        return {
            "main_eligible": True,
            "group": "composition",
            "carrier_kind": "d13C_org",
            "audit_note": "reclassified_organic_carbon_d13C",
        }

    # 3. Mislabeled PalMod d13C sitting in d18O group (e.g., MD05_2897 G_ruber_d13C_per_mil_PDB)
    if g == "d18O" and ("13c" in pl) and ("18o" not in pl):
        return {
            "main_eligible": True,
            "group": "d13C",
            "carrier_kind": "d13C",
            "audit_note": "fixed_palmod_d13C_mislabeled_as_d18O",
        }

    # 4. MD98-2162 PANGAEA curation typo ('St. gigas δ18O' for Jian et al. 2022 planktic foram d18O)
    if "st. gigas" in pl and "18o" in pl:
        return {
            "main_eligible": True,
            "group": "d18O",
            "carrier_kind": "d18O",
            "audit_note": "verified_planktic_foram_d18O_pangaea_taxon_typo",
        }

    # 5. GeoB4411_2 PalMod merged multi-species benthic foram d18O
    if g == "d18O" and pl == "merged":
        return {
            "main_eligible": True,
            "group": "d18O",
            "carrier_kind": "d18O",
            "audit_note": "verified_palmod_merged_benthic_d18O",
        }

    # 6. Standard verified paleoclimate proxies
    if g == "d18O":
        return {"main_eligible": True, "group": "d18O", "carrier_kind": "d18O", "audit_note": ""}
    if g == "d13C":
        return {"main_eligible": True, "group": "d13C", "carrier_kind": "d13C", "audit_note": ""}
    if pl.startswith(("caco3", "carbpercent", "tic_percent", "tic ")):
        return {"main_eligible": True, "group": "composition", "carrier_kind": "CaCO3", "audit_note": ""}
    if pl.startswith(("toc", "corg", "oc_mar_percent", "organic carbon")):
        return {"main_eligible": True, "group": "composition", "carrier_kind": "TOC", "audit_note": ""}
    if pl.startswith(("bsio2", "opal")):
        return {"main_eligible": True, "group": "composition", "carrier_kind": "Opal", "audit_note": ""}
    if re.search(r"mg\s*/?\s*_?\s*ca", pl):
        return {"main_eligible": True, "group": "composition", "carrier_kind": "MgCa", "audit_note": ""}
    if re.match(r"^u'?k'?37|^u37k", pl):
        return {"main_eligible": True, "group": "composition", "carrier_kind": "UK37", "audit_note": ""}
    if g == "texture":
        if "kappa" in pl or "suscept" in pl:
            return {"main_eligible": True, "group": "texture", "carrier_kind": "kappa", "audit_note": ""}
        return {"main_eligible": True, "group": "texture", "carrier_kind": p.split()[0], "audit_note": ""}

    # Elements (case-sensitive token extraction, already excluding SR [cm/ka] above)
    elem_tok = p.split()[0].split("[")[0]
    elem_norm = re.sub(r"(?:2O3|O2|O)$", "", elem_tok, flags=re.I)
    if len(elem_norm) in (1, 2):
        elem_norm = elem_norm[0].upper() + elem_norm[1:].lower()
    return {"main_eligible": True, "group": g, "carrier_kind": elem_norm, "audit_note": ""}


def normalize_proxy_for_dedup(source: str, group: str, carrier_kind: str, proxy_name: str) -> str:
    """Create a cross-repository proxy key so PANGAEA & PalMod deduplicate ONLY
    when they measure the exact same proxy & taxon (e.g. C. wuellerstorfi d18O,
    G. ruber d18O), while preserving independent proxies (e.g. XRF Ti/Fe/Ca or
    N. dutertrei isotopes) at the same site."""
    pl = str(proxy_name).lower().replace("δ", "d").replace("′", "'").replace("_", " ")
    if carrier_kind in ("d18O", "d13C"):
        # Identify species/benthic-planktic tag
        if re.search(r"wuellerstorfi|cibicid|c\.?\s*wuel|c\.?\s*mund", pl):
            sp = "cibicidoides"
        elif re.search(r"uvigerina|u\.?\s*pereg|u\.?\s*sent", pl):
            sp = "uvigerina"
        elif re.search(r"ruber|g\.?\s*rub", pl):
            sp = "gruber"
        elif re.search(r"bulloides|g\.?\s*bull", pl):
            sp = "gbulloides"
        elif re.search(r"dutertrei|n\.?\s*dut", pl):
            sp = "ndutertrei"
        elif re.search(r"pachyderma|n\.?\s*pach", pl):
            sp = "npachyderma"
        elif re.search(r"sacculifer|trilobus", pl):
            sp = "gsacculifer"
        elif re.search(r"truncatulinoides", pl):
            sp = "gtruncatulinoides"
        elif re.search(r"inflata", pl):
            sp = "ginflata"
        elif re.search(r"menardii", pl):
            sp = "gmenardii"
        elif re.search(r"tumida", pl):
            sp = "gtumida"
        elif re.search(r"obliquiloculata|p\.?\s*obliq", pl):
            sp = "pobliquiloculata"
        elif re.search(r"benth|bent|merged", pl):
            sp = "benthic"
        elif re.search(r"plank", pl):
            sp = "planktic"
        else:
            sp = canonical(pl)[:24]
        return f"{carrier_kind}|{sp}"
    return f"{carrier_kind}|{canonical(proxy_name.split('[')[0])}"


def classify_ocean_basin(lat: float, lon: float) -> str:
    if lat is None or lon is None or (lat != lat) or (lon != lon):
        return "Unknown"
    if lat < -45.0:
        return "Southern Ocean"
    # Marginal seas (Mediterranean, Black, Red, South China, Japan, Okhotsk, Bering, Caribbean/Gulf)
    if (30 <= lat <= 46 and -6 <= lon <= 42) or (12 <= lat <= 30 and 32 <= lon <= 44):
        return "Marginal Seas"
    if (2 <= lat <= 25 and 105 <= lon <= 122) or (33 <= lat <= 52 and 127 <= lon <= 143):
        return "Marginal Seas"
    if 10 <= lat <= 30 and -98 <= lon <= -62:
        return "Marginal Seas"
    # Indian Ocean
    if 20 <= lon <= 120 and lat <= 30:
        return "Indian Ocean"
    # Atlantic Ocean
    if -70 <= lon <= 20:
        if lat >= 0:
            return "North Atlantic"
        return "South Atlantic"
    if lon < -70 and lat >= 18 and lon >= -85:
        return "North Atlantic"
    return "Pacific Ocean"
