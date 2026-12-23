"""P0-1 & P0-2a: Clean raw-archive rebuild of the global marine sediment compilation.

Reads strictly read-only from `data/raw/pangaea_global_cache/` and `data/raw/palmod/PalMod2_0_0.zip`
and writes versioned outputs exclusively to `data/processed/`:
  - `pairs.csv`               : Primary (offset=0) + shifted (offset=W/2) + same-window neighbor pairs
  - `series_inventory.csv`    : All retained & eligible series with stable keys, carrier labels, audit notes
  - `site_metadata.csv`       : Exact per-Event coordinates, water depth, ocean basin, holes, bands, max age
  - `excluded_records.csv`    : Transparent audit log of every excluded non-marine, unit-error, or non-proxy record
  - `manual_audit_8series.csv`: Explicit trace of the 8 previously screened-out series
  - `raw_series_cache.pkl`    : Exact (depth, age, values) arrays keyed by `series_key` for PalMod chronology-ensemble checks (Table S3)

Run from repository root:
    python src/analysis/rebuild_raw.py
"""

from __future__ import annotations

import io
import json
import pickle
import re
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy import signal

sys.path.insert(0, str(Path(__file__).resolve().parent))

from analyze import get_series, time_bins  # noqa: E402
from config import (  # noqa: E402
    BAND_CONFIG,
    CACHE,
    HOLE_TO_SITE,
    KNOWN_NON_MARINE_SITES,
    MANUAL_COORDS,
    MAX_AGE_GRID,
    NON_MARINE_HEADER_RE,
    OUT_DIR,
    PALMOD_ZIP,
    PRIMARY_BANDS,
    canonical,
    classify_ocean_basin,
    classify_series,
    normalize_proxy_for_dedup,
)

AGE_RE = re.compile(
    r"^(?P<name>age(?: model(?: opt)?| median)?|cal age(?: mean| median)?)\s*\[(?P<unit>[^]]+)\](?P<extra>.*)$",
    re.I,
)
DEPTH_RE = re.compile(
    r"^(?:depth(?: sed| comp(?: r| corr| adj)?| corr(?: cr)?| revised)?|reconstr depth)\s*\[(m|cm|(?:r|c-)?mcd)\]",
    re.I,
)
# Case-sensitive element regex so uppercase `SR [cm/ka]` (Sedimentation Rate) is NEVER matched as Strontium (`Sr`)
ELEMENT_RE = re.compile(
    r"^(?:Al|Si|Ti|Zr|Fe|Mn|K|Rb|Ba|Ca|Sr|Cu|Zn|Br|S|U|Mo)(?:2O3|O2|O)?(?:\s|\[|$)"
)


def parse_event_metadata(header_text: str) -> tuple[list[tuple[str, list[str]]], dict[str, dict]]:
    """Extract per-Event canonical names, aliases, and EXACT per-Event lat/lon/elevation."""
    block = re.search(r"^Event\(s\):[ \t]*(.*)\n((?:\t[^\n]*\n)*)", header_text, re.M)
    if block is None:
        return [], {}
    entries = []
    event_coords: dict[str, dict] = {}
    for line in [block.group(1), *block.group(2).splitlines()]:
        if " * " not in line:
            continue
        prefix, rest = line.split(" * ", 1)
        prefix = prefix.strip()
        main = prefix.split(" (", 1)[0].strip()
        aliases = []
        for item in re.findall(r"\(([^()]*)\)", prefix):
            aliases.extend(
                part.strip()
                for part in item.split(",")
                if re.fullmatch(r"(?=.*\d)[A-Za-z][A-Za-z0-9_./ -]{2,34}", part.strip())
            )
        entries.append((main, aliases))

        lat_m = re.search(r"LATITUDE:\s*([+-]?\d+(?:\.\d+)?)", rest)
        lon_m = re.search(r"LONGITUDE:\s*([+-]?\d+(?:\.\d+)?)", rest)
        elev_m = re.search(r"ELEVATION:\s*([+-]?\d+(?:\.\d+)?)\s*m", rest)
        loc_m = re.search(r"LOCATION:\s*([^*]+)", rest)
        lake_m = re.search(r"LAKE WATER DEPTH:", rest, re.I)

        info = {
            "event_label": main,
            "lat": float(lat_m.group(1)) if lat_m else np.nan,
            "lon": float(lon_m.group(1)) if lon_m else np.nan,
            "elev_m": float(elev_m.group(1)) if elev_m else np.nan,
            "location": loc_m.group(1).strip() if loc_m else "",
            "has_lake_depth": bool(lake_m),
        }
        event_coords[canonical(main)] = info
        for a in aliases:
            event_coords.setdefault(canonical(a), info)
    return entries, event_coords


def build_alias_lookup(metadata_events: list[tuple[str, list[str]]]) -> dict[str, str]:
    primaries = {canonical(name) for name, _ in metadata_events}
    owners: dict[str, set[str]] = defaultdict(set)
    for name, aliases in metadata_events:
        for alias in aliases:
            owners[canonical(alias)].add(canonical(name))
    parents = {name: name for name in primaries}

    def root(name: str) -> str:
        while parents[name] != name:
            name = parents[name]
        return name

    for alias, names in sorted(owners.items()):
        if alias in primaries and len(names) == 1:
            owner = next(iter(names))
            left, right = sorted((root(alias), root(owner)))
            parents[right] = left
    lookup = {name: root(name) for name in primaries}
    for alias, names in owners.items():
        if alias not in lookup and len(names) == 1:
            lookup[alias] = root(next(iter(names)))
    return lookup


def classify_pangaea_column(column: str) -> str | None:
    """Identify paleoclimate proxy columns from raw PANGAEA headers.
    Explicitly blocks Sedimentation Rate (`SR [cm/ka]`) and derived seawater d18O (`d18Osw`)."""
    name = column.lower().replace("δ", "d").replace("′", "'")
    if re.search(
        r"\b(?:age|uncertainty|precision|error|std|flux|acc rate|accumulation|normaliz|seawater)\b|"
        r"(?:^|\s)e\s*(?:\[|rel)|^log\(|^ln\(|18osw|d18osw|^sr\s*\[",
        name,
    ):
        return None
    if re.search(r"d\s*18o|\b18o\b", name) and "smow" not in name:
        return "d18O"
    if re.search(r"d\s*13c|\b13c\b", name):
        return "d13C"
    if re.match(r"^(?:caco3|toc|corg|organic carbon|bsio2|opal|mg\s*/\s*ca|uk'?37|u37k)", name):
        return "composition"
    if ELEMENT_RE.match(column) and re.search(r"\[|peak area|count", name) and not re.search(r"\s*/\s*[a-z]", name.split("[")[0]):
        return "elements"
    if re.match(r"^(?:sand|silt|clay|kappa|magnetic suscept|grain size|median grain)", name):
        return "texture"
    return None


def select_age_column(columns: list[str]):
    choices = []
    for col in columns:
        match = AGE_RE.match(col)
        if not match or re.search(r"upper|lower|limit|error|st\.dev", match["extra"], re.I):
            continue
        label, unit, detail = (match[k].strip().lower() for k in ("name", "unit", "extra"))
        if unit in {"ka", "ka bp", "kyr", "kyr bp", "cal ka bp"}:
            factor, offset, is_ka_unit = 1.0, 0.0, True
        elif unit in {"ma", "ma bp"}:
            factor, offset, is_ka_unit = 1000.0, 0.0, False
        elif unit in {"a bp", "yr bp", "cal a bp", "a cal bp", "years bp"}:
            factor, offset, is_ka_unit = 0.001, 0.0, False
        elif unit in {"a ad/ce", "a ad", "ad", "ce"}:
            factor, offset, is_ka_unit = -0.001, 1.95, False
        else:
            continue
        priority = 0 if "median" in label + detail else 1 if label == "age model" else 2 if label == "age" else 3
        if detail and "median" not in detail:
            priority += 1
        choices.append((priority, col, factor, offset, is_ka_unit))
    return min(choices, default=None, key=lambda c: c[0])


def deduplicate_depth(depth: np.ndarray, age: np.ndarray, value: np.ndarray):
    table = pd.DataFrame({"depth": depth, "age": age, "value": value}).dropna()
    if len(table) < 45:
        return None
    if table.depth.duplicated().any():
        by_depth = table.groupby("depth", sort=True)
        if (by_depth.age.max() - by_depth.age.min()).max() > 0.05:
            return None
        table = by_depth.median().reset_index()
    table = table.sort_values("depth")
    if (table.age.diff() < -1e-6).any():
        return None
    table = table.groupby("age", as_index=False).median()
    if len(table) < 45 or table.age.iloc[-1] - table.age.iloc[0] < 48:
        return None
    return table[["depth", "age", "value"]].to_numpy().T


def measurement_key(column: str) -> str:
    base, _, extra = column.partition("[")
    size = re.search(r"\d+\s*[-–]\s*\d+\s*[µμu]m", extra, re.I)
    normalized = base.lower().replace("δ", "d")
    return canonical(normalized) + (canonical(size[0].replace("µ", "u").replace("μ", "u")) if size else "")


def load_all_marine_sources():
    """Scan PANGAEA + PalMod raw archives with non-marine & age-unit guardrails,
    per-Event exact coordinates, audited proxy classification, and stable series keys."""
    excluded_log: list[dict] = []
    coord_registry: dict[str, dict] = {}

    # Pass 1: Read PANGAEA metadata headers
    files = []
    all_events = []
    for path in sorted(CACHE.glob("*.txt")):
        with path.open(encoding="utf-8-sig", errors="replace") as handle:
            lines = []
            for line in handle:
                if line.startswith("*/"):
                    break
                lines.append(line)
            header_cols = handle.readline().strip().split("\t")
        hdr_text = "".join(lines)
        ev_list, ev_coords = parse_event_metadata(hdr_text)
        cit = next((l.split("Citation:", 1)[1].strip() for l in lines if "Citation:" in l), "")
        files.append((path, ev_list, ev_coords, hdr_text, cit, len(lines) + 1, header_cols))
        all_events.extend(ev_list)

    aliases = build_alias_lookup(all_events)

    # Pass 2: Parse PANGAEA data tables with guardrails
    records: list[dict] = []
    for path, ev_list, ev_coords, hdr_text, cit, skip_rows, columns in files:
        doi = path.stem.replace("doi_", "doi:", 1).replace("_PANGAEA.", "/PANGAEA.")
        doi_short = doi.split("PANGAEA.")[-1]
        has_event = "Event" in columns
        axis = select_age_column(columns)
        depth_options = [(col, DEPTH_RE.match(col)) for col in columns if DEPTH_RE.match(col)]
        depth_axes = sorted(depth_options, key=lambda item: not item[0].lower().startswith("depth sed"))
        variables = {col: role for col in columns if (role := classify_pangaea_column(col))}

        # Log any explicitly rejected columns (like SR [cm/ka], d18Osw) for audit transparency
        for col in columns:
            if re.match(r"^SR\s*\[", col) or re.search(r"18osw|d18osw", col, re.I):
                excluded_log.append({
                    "stage": "raw_column_filter",
                    "source": "PANGAEA",
                    "hole": ev_list[0][0] if ev_list else "",
                    "doi": doi,
                    "proxy": col,
                    "reason": "sedimentation_rate_not_Sr" if re.match(r"^SR\s*\[", col) else "derived_seawater_d18O",
                    "citation": cit[:160],
                })

        if (not has_event and len(ev_list) != 1) or not axis or not depth_axes or not variables:
            continue

        _, age_col, factor, offset, is_ka_unit = axis
        depth_col, depth_info = depth_axes[0]
        needed = {age_col, depth_col, *variables}
        if has_event:
            needed.add("Event")
        table = pd.read_csv(
            path, sep="\t", skiprows=skip_rows, usecols=list(needed),
            encoding="utf-8-sig", encoding_errors="replace", low_memory=False, on_bad_lines="error",
        )
        if not has_event:
            table["Event"] = ev_list[0][0]
        for col in needed - {"Event"}:
            table[col] = pd.to_numeric(table[col], errors="coerce").replace([np.inf, -np.inf], np.nan)

        holocene_title = bool(re.search(r"\bholocene\b", cit, re.I))
        hdr_nonmarine_hits = sorted(set(x.lower() for x in NON_MARINE_HEADER_RE.findall(hdr_text)))

        for label, block in table.groupby("Event", sort=True):
            raw_lbl = str(label).split(" (", 1)[0].strip()
            key = canonical(raw_lbl)
            if not key or len(block) < 45:
                continue
            hole = aliases.get(key, key)
            site = HOLE_TO_SITE.get(hole, hole)

            # Exact per-Event coordinates & elevation
            cinfo = ev_coords.get(key) or ev_coords.get(hole) or {}
            lat = cinfo.get("lat", np.nan)
            lon = cinfo.get("lon", np.nan)
            elev = cinfo.get("elev_m", np.nan)
            if hole in MANUAL_COORDS:
                lat, lon, elev = MANUAL_COORDS[hole]

            # Guardrail 1: Non-marine exclusion
            is_pos_elev = np.isfinite(elev) and elev >= 0.0
            is_known_nm = hole in KNOWN_NON_MARINE_SITES or site in KNOWN_NON_MARINE_SITES
            is_lake_hdr = bool(cinfo.get("has_lake_depth", False)) or (bool(hdr_nonmarine_hits) and not (np.isfinite(elev) and elev < -20.0))
            if is_pos_elev or is_known_nm or is_lake_hdr:
                reasons = []
                if is_pos_elev:
                    reasons.append(f"elev={elev:+.1f}m")
                if is_known_nm:
                    reasons.append("verified_lacustrine_site")
                if hdr_nonmarine_hits:
                    reasons.append(f"header_kw={','.join(hdr_nonmarine_hits[:4])}")
                excluded_log.append({
                    "stage": "non_marine_filter",
                    "source": "PANGAEA",
                    "hole": hole,
                    "doi": doi,
                    "proxy": f"{len(variables)} cols",
                    "reason": "; ".join(reasons),
                    "citation": cit[:160],
                })
                continue

            depth = block[depth_col].to_numpy() * (0.01 if depth_info[1].lower() == "cm" else 1.0)
            age = block[age_col].to_numpy() * factor + offset
            fin_age = age[np.isfinite(age)]
            if len(fin_age) < 45:
                continue

            # Guardrail 2: Age-unit sanity check (yr BP mislabeled as ka BP -> min_age < -2 or Holocene > 500)
            if is_ka_unit and (fin_age.min() < -2.0 or (holocene_title and fin_age.max() > 500.0)):
                excluded_log.append({
                    "stage": "age_unit_guardrail",
                    "source": "PANGAEA",
                    "hole": hole,
                    "doi": doi,
                    "proxy": age_col,
                    "reason": f"suspected_yr_as_ka (min={fin_age.min():.2f}, max={fin_age.max():.2f})",
                    "citation": cit[:160],
                })
                continue

            # Store exact per-Event coordinates
            if np.isfinite(lat) and np.isfinite(lon):
                coord_registry.setdefault(hole, {"lat": lat, "lon": lon, "elev_m": elev, "label": raw_lbl})
                coord_registry.setdefault(site, {"lat": lat, "lon": lon, "elev_m": elev, "label": raw_lbl})

            for variable, raw_role in variables.items():
                cls = classify_series("PANGAEA", hole, doi, raw_role, variable)
                if not cls["main_eligible"]:
                    excluded_log.append({
                        "stage": "proxy_audit_filter",
                        "source": "PANGAEA",
                        "hole": hole,
                        "doi": doi,
                        "proxy": variable,
                        "reason": cls["audit_note"],
                        "citation": cit[:160],
                    })
                    continue
                parsed = deduplicate_depth(depth, age, block[variable].to_numpy())
                if parsed is None:
                    continue
                d_vals, a_vals, p_vals = parsed
                if not np.isfinite(np.std(p_vals)) or np.std(p_vals) <= 0:
                    continue
                series_key = f"PANGAEA|{hole}|P{doi_short}|{variable}"
                records.append({
                    "series_key": series_key,
                    "source": "PANGAEA",
                    "hole": hole,
                    "site": site,
                    "label": raw_lbl,
                    "doi": doi,
                    "proxy": variable,
                    "raw_group": raw_role,
                    "group": cls["group"],
                    "carrier_kind": cls["carrier_kind"],
                    "audit_note": cls["audit_note"],
                    "measurement": measurement_key(variable),
                    "dedup_proxy_key": normalize_proxy_for_dedup("PANGAEA", cls["group"], cls["carrier_kind"], variable),
                    "depth_column": depth_col,
                    "age_column": age_col,
                    "depth": d_vals,
                    "age": a_vals,
                    "values": p_vals,
                    "lat": lat,
                    "lon": lon,
                    "elev_m": elev,
                })

    # Pass 3: Parse PalMod 130k v2.0 LiPD archives
    with ZipFile(PALMOD_ZIP) as archive:
        for member in sorted(archive.namelist()):
            if not member.endswith(".lpd"):
                continue
            raw_bytes = archive.read(member)
            with ZipFile(io.BytesIO(raw_bytes)) as dataset:
                _, entries, _ = get_series(dataset, member)
                # Extract exact geo metadata from jsonld
                jf = next((n for n in dataset.namelist() if n.endswith(".jsonld")), None)
                lat, lon, elev, arch_type = np.nan, np.nan, np.nan, "MarineSediment"
                if jf:
                    meta_j = json.loads(dataset.read(jf))
                    arch_type = str(meta_j.get("archiveType", "MarineSediment"))
                    geo = meta_j.get("geo", {})
                    coords = geo.get("geometry", {}).get("coordinates", [])
                    if len(coords) >= 2:
                        try:
                            lon, lat = float(coords[0]), float(coords[1])
                        except (TypeError, ValueError):
                            pass
                    if len(coords) >= 3 and coords[2] is not None:
                        try:
                            elev = float(coords[2])
                        except (TypeError, ValueError):
                            pass
                    if not np.isfinite(elev) and "elevation" in geo.get("properties", {}):
                        try:
                            elev = float(geo["properties"]["elevation"])
                        except (TypeError, ValueError):
                            pass
            for row in entries:
                name = row["site"]
                alias_k = canonical(name)
                hole = aliases.get(alias_k, alias_k)
                site = HOLE_TO_SITE.get(hole, hole)
                raw_group = row["proxy"].split("_")[-1] if "_" in row["proxy"] else "composition"
                proxy_name = row["description"] or row["species"] or row["tsid"]
                doi_val = str(row.get("original_data", "") or "")
                cls = classify_series("PALMOD", hole, doi_val, raw_group, proxy_name)
                if not cls["main_eligible"]:
                    excluded_log.append({
                        "stage": "proxy_audit_filter",
                        "source": "PALMOD",
                        "hole": hole,
                        "doi": doi_val,
                        "proxy": proxy_name,
                        "reason": cls["audit_note"],
                        "citation": member,
                    })
                    continue
                if np.isfinite(lat) and np.isfinite(lon):
                    coord_registry[hole] = {"lat": lat, "lon": lon, "elev_m": elev, "label": name}
                    coord_registry.setdefault(site, {"lat": lat, "lon": lon, "elev_m": elev, "label": name})
                series_key = f"PALMOD|{hole}|{row['tsid']}"
                records.append({
                    "series_key": series_key,
                    "source": "PALMOD",
                    "hole": hole,
                    "site": site,
                    "label": name,
                    "doi": doi_val,
                    "proxy": proxy_name,
                    "raw_group": raw_group,
                    "group": cls["group"],
                    "carrier_kind": cls["carrier_kind"],
                    "audit_note": cls["audit_note"],
                    "measurement": row["tsid"],
                    "dedup_proxy_key": normalize_proxy_for_dedup("PALMOD", cls["group"], cls["carrier_kind"], proxy_name),
                    "depth_column": "depth_m",
                    "age_column": "age_ka",
                    "depth": row["depth"],
                    "age": row["age"],
                    "values": row["value"],
                    "lat": lat,
                    "lon": lon,
                    "elev_m": elev,
                })

    return records, aliases, excluded_log, coord_registry


def grid_for(length: int, offset: int) -> list[tuple[int, int, int]]:
    if length == 24 and offset == 0:
        starts = [8, 32, 56, 80, 104, *range(128, MAX_AGE_GRID - length + 1, length)]
    else:
        starts = list(range(8 + offset, MAX_AGE_GRID - length + 1, length))
    return [(s, s + length, 0) for s in starts]


def band_bounds(name: str) -> tuple[int, int]:
    a, b = name.split("_")
    return int(a), int(b)


def compute_candidates(record: dict, grid: list[tuple[int, int, int]], metrics: dict[str, tuple[int, int]]):
    ages = record["age"]
    finite = np.isfinite(ages)
    if finite.sum() < 24 or np.any(np.diff(ages[finite]) <= 0):
        return []
    time, depth, values = ages[finite], record["depth"][finite], record["values"][finite]
    scale = np.std(values)
    if scale <= 0 or not np.isfinite(scale):
        return []
    out = []
    for start, end, stage in grid:
        if time[0] > start or time[-1] < end:
            continue
        left = np.searchsorted(time, start, side="right") - 1
        right = np.searchsorted(time, end, side="left")
        steps = np.diff(time[left : right + 1])
        top, bottom = np.interp([start, end], time, depth)
        if top < 0.4 or bottom <= top or len(steps) < 12 or np.ptp(values[left : right + 1]) <= 0:
            continue
        p50, p90 = np.quantile(steps, [0.5, 0.9])
        powers = {}
        for metric, (short, long) in metrics.items():
            if p50 > short / 5 or p90 > 3 * short / 8 or steps.max() > 5 * short / 8:
                continue
            step = short / 4 if short <= 4 else 1.0
            edges = np.linspace(start, end, int(round((end - start) / step)) + 1)
            vgrid = signal.detrend(time_bins(time, values / scale, edges))
            freq, pwr = signal.periodogram(vgrid, fs=1.0 / step, window="hann", detrend=False)
            bins = (freq >= 1.0 / long - 1e-10) & (freq < 1.0 / short - 1e-10)
            if short in (2, 4):
                bins |= np.isclose(freq, 1.0 / short)
                if short == 2:
                    bins &= ~np.isclose(freq, 1.0 / long)
            est = float(pwr[bins].sum() / (end - start))
            if est > 0 and np.isfinite(est):
                powers[metric] = est
        if powers:
            out.append((start, stage, (bottom - top) * 100.0 / (end - start), p50, p90, powers))
    return out


def make_pairs_for_record(record: dict, blocks: list, length: int, offset: int, max_gap: int):
    rows = []
    for young, old in combinations(blocks, 2):
        start, stage, sar, p50, p90, early = young
        stop, ostage, dsar, dp50, dp90, late = old
        gap = stop - start
        if gap > max_gap:
            continue
        controls = np.array([dsar / sar, dp50 / p50, dp90 / p90])
        balance = float(np.maximum(controls, 1.0 / controls).max())
        if balance > 1.5:
            continue
        for metric in sorted(early.keys() & late.keys()):
            lr = float(np.log(late[metric] / early[metric]))
            rows.append({
                "site": record["site"],
                "hole": record["hole"],
                "label": record["label"],
                "source": record["source"],
                "series_key": record["series_key"],
                "group": record["group"],
                "carrier_kind": record["carrier_kind"],
                "audit_note": record.get("audit_note", ""),
                "proxy": record.get("proxy", ""),
                "dedup_proxy_key": record.get("dedup_proxy_key", ""),
                "measurement": record.get("measurement", ""),
                "doi": record["doi"],
                "metric": metric,
                "young": start,
                "old": stop,
                "gap": gap,
                "balance": balance,
                "sar_young": sar,
                "sar_old": dsar,
                "sar_geom": float(np.sqrt(sar * dsar)),
                "p50_young": p50,
                "p50_old": dp50,
                "p90_young": p90,
                "p90_old": dp90,
                "sar_ratio": float(controls[0]),
                "p50_ratio": float(controls[1]),
                "p90_ratio": float(controls[2]),
                "log_ratio": lr,
                "log_ratio_per24": lr * 24.0 / gap,
                "window": length,
                "offset": offset,
            })
    return rows


def choose_versions_per_hole(records: list[dict], length: int, names: tuple[str, ...], offset: int) -> pd.DataFrame:
    """Within each (hole, source, measurement, metric), select the best version
    (most matched pairs, lowest median balance, deterministic series_key)."""
    grid = grid_for(length, offset)
    max_gap = 4 * length
    metrics = {n: band_bounds(n) for n in names}
    options = defaultdict(list)
    for rec in records:
        rows = make_pairs_for_record(rec, compute_candidates(rec, grid, metrics), length, offset, max_gap)
        by_m = defaultdict(list)
        for r in rows:
            by_m[r["metric"]].append(r)
        for m, subset in by_m.items():
            key = (rec["hole"], rec["source"], rec["measurement"], m)
            options[key].append(subset)
    selected = [
        row
        for versions in options.values()
        for row in min(
            versions,
            key=lambda v: (-len(v), float(np.median([x["balance"] for x in v])), v[0]["series_key"]),
        )
    ]
    return pd.DataFrame(selected)


def deduplicate_sources_measurement_level(df: pd.DataFrame) -> pd.DataFrame:
    """Prefer PalMod over PANGAEA ONLY when both repositories measure the exact same
    (site, dedup_proxy_key, metric, window, offset), preserving independent proxies
    (e.g., XRF Ti/Fe/Ca alongside PalMod foram isotopes) at the same site.
    Also attaches `in_legacy_site_priority` for transparent comparison with old site-band priority."""
    if df.empty:
        return df
    out = df.copy()
    has_palmod_proxy = out.groupby(["site", "dedup_proxy_key", "metric", "window", "offset"])["source"].transform(
        lambda s: s.eq("PALMOD").any()
    )
    out = out[~has_palmod_proxy | out["source"].eq("PALMOD")].copy()

    # Flag whether each row also survives coarser legacy site-band PalMod priority
    has_palmod_site = out.groupby(["site", "metric", "window", "offset"])["source"].transform(
        lambda s: s.eq("PALMOD").any()
    )
    out["in_legacy_site_priority"] = (~has_palmod_site) | out["source"].eq("PALMOD")
    return out


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("[P0-1] Scanning raw PANGAEA & PalMod archives with guardrails...", flush=True)
    records, aliases, excluded_log, coord_registry = load_all_marine_sources()
    rec_by_key = {r["series_key"]: r for r in records}
    print(f"  Loaded {len(records)} eligible marine raw series | Logged {len(excluded_log)} exclusions.", flush=True)

    # Build primary (offset=0), shifted (offset=W//2), and same-window neighbor pairs
    all_frames = []
    neighbor_frames = []
    for length, primary, neighbor in BAND_CONFIG:
        names = (*neighbor, *primary)
        std_full = choose_versions_per_hole(records, length, names, 0)
        shf = choose_versions_per_hole(records, length, primary, length // 2)
        if not std_full.empty:
            std_full = deduplicate_sources_measurement_level(std_full)
            std_primary = std_full[std_full["metric"].isin(primary)].copy()
            all_frames.append(std_primary)
            if neighbor:
                neighbor_frames.append(std_full.copy())
        if not shf.empty:
            shf = deduplicate_sources_measurement_level(shf)
            all_frames.append(shf)
        n_prim = len(std_primary) if not std_full.empty else 0
        s_cnt = std_primary.groupby("metric")["site"].nunique().to_dict() if not std_full.empty else {}
        print(f"  Window W={length:3d} kyr: {n_prim:5d} primary pairs | sites={s_cnt}", flush=True)

    pairs_all = pd.concat(all_frames, ignore_index=True)
    pairs_neighbor = pd.concat(neighbor_frames, ignore_index=True) if neighbor_frames else pd.DataFrame()

    # Separate primary 6-band pairs vs 96_192 audit-only pairs
    p0_all = pairs_all[pairs_all["offset"] == 0].copy()
    p0_6 = p0_all[p0_all["metric"].isin(PRIMARY_BANDS)].copy()

    # Save main pair tables
    pairs_all.to_csv(OUT_DIR / "pairs_all_7bands.csv", index=False, encoding="utf-8-sig")
    pairs_6 = pairs_all[pairs_all["metric"].isin(PRIMARY_BANDS)].copy()
    pairs_6.to_csv(OUT_DIR / "pairs.csv", index=False, encoding="utf-8-sig")
    pairs_neighbor.to_csv(OUT_DIR / "pairs_same_window_neighbors.csv", index=False, encoding="utf-8-sig")

    # Save exclusions
    excl_df = pd.DataFrame(excluded_log)
    excl_df.to_csv(OUT_DIR / "excluded_records.csv", index=False, encoding="utf-8-sig")

    # Build series inventory (all series appearing in primary 6-band offset=0 pairs)
    inv_rows = []
    for sk, grp in p0_all.groupby("series_key"):
        r = rec_by_key[sk]
        inv_rows.append({
            "series_key": sk,
            "site": r["site"],
            "hole": r["hole"],
            "label": r["label"],
            "source": r["source"],
            "doi": r["doi"],
            "proxy": r["proxy"],
            "raw_group": r["raw_group"],
            "group": r["group"],
            "carrier_kind": r["carrier_kind"],
            "audit_note": r["audit_note"],
            "in_6band_main": bool(grp["metric"].isin(PRIMARY_BANDS).any()),
            "bands": ",".join(sorted(grp["metric"].unique())),
            "n_pairs_6band": int(grp["metric"].isin(PRIMARY_BANDS).sum()),
            "n_pairs_total": int(len(grp)),
            "age_min_ka": float(r["age"].min()),
            "age_max_ka": float(r["age"].max()),
            "depth_min_m": float(r["depth"].min()),
            "depth_max_m": float(r["depth"].max()),
            "lat": r["lat"],
            "lon": r["lon"],
            "elev_m": r["elev_m"],
        })
    inv_df = pd.DataFrame(inv_rows).sort_values(["site", "hole", "source", "series_key"])
    inv_df.to_csv(OUT_DIR / "series_inventory.csv", index=False, encoding="utf-8-sig")

    # Save explicit trace of the 8 manually audited series (kept + excluded)
    audit_8 = inv_df[inv_df["audit_note"].astype(str).str.len() > 0][
        ["site", "hole", "source", "doi", "proxy", "raw_group", "group", "carrier_kind", "audit_note", "bands", "n_pairs_6band"]
    ].copy()
    audit_8["decision"] = "RETAINED_RECLASSIFIED"
    excl_8 = excl_df[excl_df["stage"].isin(["raw_column_filter", "proxy_audit_filter"])].copy()
    if not excl_8.empty:
        excl_8_clean = excl_8[["hole", "source", "doi", "proxy", "reason"]].drop_duplicates().rename(columns={"reason": "audit_note"})
        excl_8_clean["site"] = excl_8_clean["hole"].map(lambda h: HOLE_TO_SITE.get(canonical(h), canonical(h)))
        excl_8_clean["decision"] = "EXCLUDED_AT_SOURCE"
        audit_8_full = pd.concat([audit_8, excl_8_clean], ignore_index=True, sort=False)
    else:
        audit_8_full = audit_8
    audit_8_full.to_csv(OUT_DIR / "manual_audit_8series.csv", index=False, encoding="utf-8-sig")

    # Build site_metadata.csv (exact per-Event coordinates, distinguishing total marine vs 6-band main)
    meta_rows = []
    for site, sgrp in p0_all.groupby("site"):
        cinfo = coord_registry.get(site, {})
        # Fallback to first valid lat/lon among site's series
        lats = [rec_by_key[k]["lat"] for k in sgrp["series_key"].unique() if np.isfinite(rec_by_key[k]["lat"])]
        lons = [rec_by_key[k]["lon"] for k in sgrp["series_key"].unique() if np.isfinite(rec_by_key[k]["lon"])]
        elevs = [rec_by_key[k]["elev_m"] for k in sgrp["series_key"].unique() if np.isfinite(rec_by_key[k]["elev_m"])]
        lat = lats[0] if lats else cinfo.get("lat", np.nan)
        lon = lons[0] if lons else cinfo.get("lon", np.nan)
        elev = elevs[0] if elevs else cinfo.get("elev_m", np.nan)
        g6 = sgrp[sgrp["metric"].isin(PRIMARY_BANDS)]
        meta_rows.append({
            "site": site,
            "label": sgrp["label"].iloc[0],
            "holes": ",".join(sorted(sgrp["hole"].unique())),
            "n_holes": int(sgrp["hole"].nunique()),
            "sources": "+".join(sorted(sgrp["source"].unique())),
            "in_6band_main": bool(len(g6) > 0),
            "has_2_4": bool((g6["metric"] == "2_4").any()),
            "bands_6": ",".join(sorted(g6["metric"].unique())),
            "bands_all": ",".join(sorted(sgrp["metric"].unique())),
            "n_series_6band": int(g6["series_key"].nunique()),
            "n_pairs_6band": int(len(g6)),
            "lat": lat,
            "lon": lon,
            "elev_m": elev,
            "basin": classify_ocean_basin(lat, lon),
            "sar_med_cm_kyr": float(g6["sar_geom"].median()) if len(g6) else float(sgrp["sar_geom"].median()),
            "max_window_end_ka": float((g6["old"] + g6["window"]).max()) if len(g6) else float((sgrp["old"] + sgrp["window"]).max()),
            "max_window_end_all_ka": float((sgrp["old"] + sgrp["window"]).max()),
        })
    meta_df = pd.DataFrame(meta_rows).sort_values("site")
    meta_df.to_csv(OUT_DIR / "site_metadata.csv", index=False, encoding="utf-8-sig")

    # Cache raw series arrays for all series present in pairs_all (used by PalMod chronology-ensemble checks)
    used_keys = set(pairs_all["series_key"].unique()) | set(pairs_neighbor["series_key"].unique() if not pairs_neighbor.empty else [])
    cache_payload = {
        k: {
            "series_key": k,
            "site": rec_by_key[k]["site"],
            "hole": rec_by_key[k]["hole"],
            "label": rec_by_key[k]["label"],
            "source": rec_by_key[k]["source"],
            "group": rec_by_key[k]["group"],
            "carrier_kind": rec_by_key[k]["carrier_kind"],
            "proxy": rec_by_key[k]["proxy"],
            "doi": rec_by_key[k]["doi"],
            "depth": rec_by_key[k]["depth"],
            "age": rec_by_key[k]["age"],
            "values": rec_by_key[k]["values"],
        }
        for k in used_keys
    }
    with open(OUT_DIR / "raw_series_cache.pkl", "wb") as fh:
        pickle.dump(cache_payload, fh, protocol=pickle.HIGHEST_PROTOCOL)

    # Print transparent summary counts
    p0_6_legacy = p0_6[p0_6["in_legacy_site_priority"]]
    print("\n=== [P0-1 REBUILD SUMMARY] ===")
    print(f"  Total marine sites (all 7 bands) : {p0_all['site'].nunique()} sites, {p0_all['hole'].nunique()} holes, {p0_all['series_key'].nunique()} series, {len(p0_all)} pairs")
    print(f"  Main 6-band marine sample (2-96) : {p0_6['site'].nunique()} sites, {p0_6['hole'].nunique()} holes, {p0_6['series_key'].nunique()} series, {len(p0_6)} pairs")
    print(f"  Legacy site-band priority subset : {p0_6_legacy['site'].nunique()} sites, {p0_6_legacy['series_key'].nunique()} series, {len(p0_6_legacy)} pairs")
    print(f"  6-band max window end age        : {(p0_6['old'] + p0_6['window']).max():.0f} ka")
    print(f"  7-band max window end age        : {(p0_all['old'] + p0_all['window']).max():.0f} ka")
    print(f"  Contributing PANGAEA DOIs (6-bd) : {p0_6[p0_6['source']=='PANGAEA']['doi'].nunique()}")
    print(f"  Excluded non-marine DOIs         : {excl_df[excl_df['stage']=='non_marine_filter']['doi'].nunique()}")
    print(f"  96-192 kyr audit-only            : {p0_all[p0_all['metric']=='96_192']['site'].nunique()} sites, {(p0_all['metric']=='96_192').sum()} pairs")
    print("\n  Audited/Reclassified series retained in main analysis:")
    if not audit_8.empty:
        print(audit_8[["site", "source", "proxy", "raw_group", "group", "carrier_kind", "audit_note", "n_pairs_6band"]].to_string(index=False))


if __name__ == "__main__":
    main()
