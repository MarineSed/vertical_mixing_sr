import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
from itertools import combinations
from pathlib import Path
import re
import shutil
import subprocess
from zipfile import BadZipFile, ZipFile

import numpy as np
import pandas as pd
from scipy import signal, stats


ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw" / "palmod"
RESULTS = ROOT / "outputs" / "palmod_pilot"
COLLECTION = "https://lipdverse.org/PalMod/2_0_0/PalMod2_0_0.zip"
ZUHR = {"zuhr_large_bulk": "942236", "zuhr_small_n": "942238"}
PERIOD = 24
STARTS = (8, 32, 56, 80, 104)
BANDS = {"power_4_6": (4, 6), "power_6_12": (6, 12), "power_12_24": (12, 24)}
METRICS = ["rms", *BANDS, "high_to_low"]
COMPOSITION = {"CaCO3", "organicCarbon", "BSi", "Mg/Ca", "Uk37"}
SEED = 20261122


def archive_contents(archive):
    files = {Path(name).name: name for name in archive.namelist()}
    return json.loads(archive.read(files["metadata.jsonld"])), files


def read_table(archive, files, table, **kwargs):
    name = table["filename"]
    if name not in files:
        suffix = ".".join(name.split(".")[-2:])
        candidates = [key for key in files if key.endswith("." + suffix)]
        if len(candidates) != 1:
            raise KeyError(name)
        name = candidates[0]
    return pd.read_csv(
        io.BytesIO(archive.read(files[name])), header=None,
        na_values=["NaN", "NA"], low_memory=False, **kwargs,
    ).rename(columns=lambda column: column + 1)


def category(column):
    name = column.get("variableName")
    material = column.get("measurementMaterial")
    if name in {"d18O", "d13C"} and material in {"benthic", "planktonic"}:
        return f"{material}_{name}"
    if name in COMPOSITION:
        return name
    return None


def get_series(archive, member):
    metadata, files = archive_contents(archive)
    geo = metadata["geo"]
    site = geo["siteName"]
    notes = str(geo.get("notes") or "")
    if re.search(r"splic|merg(?:ed|e) with|hiatus|turbidit|disturb", site + " " + notes, re.I):
        return site, [], "metadata_splice_or_disturbance"
    series = []
    for section in metadata["paleoData"]:
        for table in section.get("measurementTable", []):
            columns = table["columns"]
            age = [col for col in columns if col.get("primaryAgeColumn") is True]
            depth = [col for col in columns if col.get("description") == "depth_merged"]
            if len(age) != 1 or len(depth) != 1:
                continue
            if (age[0].get("summaryStatistic"), age[0].get("units")) != ("median", "yr ka"):
                continue
            if depth[0].get("units") not in ("m", None):
                continue
            data = read_table(archive, files, table)
            common = data[[age[0]["number"], depth[0]["number"]]].apply(pd.to_numeric, errors="coerce")
            common.columns = ["age", "depth"]
            for col in columns:
                group = category(col)
                if group is None:
                    continue
                values = pd.to_numeric(data[col["number"]], errors="coerce")
                events = [
                    sorted(map(str, data.loc[values.notna(), other["number"]].dropna().unique()))
                    for other in columns if other.get("variableName") == "sampleID"
                ]
                if any(len(labels) > 1 for labels in events):
                    continue
                rows = (common.assign(value=values).replace([np.inf, -np.inf], np.nan).dropna()
                        .groupby("depth", as_index=False).median().sort_values("depth"))
                if len(rows) < 2 or np.any(np.diff(rows.age) <= 0):
                    continue
                age_span = rows.loc[rows.age.between(8, 128), "value"]
                scale = age_span.std(ddof=0)
                if not np.isfinite(scale) or scale <= 0:
                    continue
                link = metadata.get("lipdverseLink") or ""
                series.append({
                    "site": site, "tsid": col["TSid"], "proxy": group,
                    "species": col.get("sensorSpecies"), "description": col.get("description"),
                    "units": col.get("units"), "publication_doi": col.get("hasPubDOI"),
                    "original_data": col.get("hasDataLink"), "events": " | ".join(
                        sorted({label for labels in events for label in labels})),
                    "depth_units": depth[0].get("units"), "archive": member, "site_url": link,
                    "ensemble_url": f"{link.rstrip('/')}/{Path(member).stem}-ensemble.lpd" if link else "",
                    "lon": geo["geometry"]["coordinates"][0], "lat": geo["geometry"]["coordinates"][1],
                    "depth": rows.depth.to_numpy(), "age": rows.age.to_numpy(),
                    "value": rows.value.to_numpy(), "scale": scale,
                    "age_lo": float(rows.age.min()), "age_hi": float(rows.age.max()),
                    "n_raw": len(rows),
                })
    return site, series, "parsed" if series else "no_usable_series"


def time_bins(age, value, edges):
    knots = np.union1d(age[(age > edges[0]) & (age < edges[-1])], edges)
    vals = np.interp(knots, age, value)
    pieces = np.diff(knots) * (vals[1:] + vals[:-1]) / 2
    integral = np.r_[0, np.cumsum(pieces)]
    return np.diff(integral[np.searchsorted(knots, edges)]) / np.diff(edges)


def window_summary(age, depth, value, scale, start, period=PERIOD):
    stop = start + period
    if age[0] > start or age[-1] < stop:
        return None
    first = np.searchsorted(age, start, side="right") - 1
    last = np.searchsorted(age, stop, side="left")
    spacing = np.diff(age[first:last + 1])
    p50, p90 = np.quantile(spacing, [0.5, 0.9])
    top, base = np.interp([start, stop], age, depth)
    if p50 > 0.8 or p90 > 1.5 or spacing.max() > 2.5 or top < 0.4:
        return None
    edges = np.arange(start, stop + 1)
    detrended = signal.detrend(time_bins(age, value, edges) / scale, type="linear")
    freq, spectrum = signal.periodogram(detrended, fs=1, window="hann", detrend=False)
    power = {}
    for name, (short, long) in BANDS.items():
        mask = (freq >= 1 / long - 1e-10) & (freq < 1 / short - 1e-10)
        if short == 4:
            mask |= np.isclose(freq, 1 / short)
        power[name] = spectrum[mask].sum() / period
    if min(power.values()) <= 0:
        return None
    return {
        "start": start, "end": stop, "n": int(np.sum((age >= start) & (age < stop))),
        "p50_dt": p50, "p90_dt": p90, "max_dt": spacing.max(),
        "top_m": top, "base_m": base, "sar_cm_kyr": 100 * (base - top) / period,
        "rms": np.sqrt(np.mean(detrended ** 2)), **power,
        "high_to_low": power["power_4_6"] / power["power_12_24"],
    }


def within_series(entry, age):
    finite = np.isfinite(age)
    if finite.sum() < 2 or np.any(np.diff(age[finite]) <= 0):
        return []
    windows = [
        window_summary(age[finite], entry["depth"][finite], entry["value"][finite], entry["scale"], start)
        for start in STARTS
    ]
    return [item for item in windows if item is not None]


def paired_windows(entry, windows):
    for young, old in combinations(windows, 2):
        separation = old["start"] - young["start"]
        delta = {metric: np.log(old[metric] / young[metric]) for metric in METRICS}
        change = {f"log_{metric}_per24": val * PERIOD / separation for metric, val in delta.items()}
        controls = {
            f"log_{key}_ratio": np.log(old[key] / young[key])
            for key in ("sar_cm_kyr", "p50_dt", "p90_dt")
        }
        yield {
            **{key: entry[key] for key in ("site", "tsid", "proxy", "lon", "lat")},
            "young_start": young["start"], "old_start": old["start"], "age_gap": separation,
            "match_1_5": all(abs(val) <= np.log(1.5) for val in controls.values()),
            "match_1_25": all(abs(val) <= np.log(1.25) for val in controls.values()),
            **controls, **change,
        }


def tabulate(pairs):
    metrics = [f"log_{name}_per24" for name in METRICS]
    scenarios = {
        "resolution_screen": pairs,
        "matched": pairs[pairs.match_1_5],
        "strict": pairs[pairs.match_1_25],
        "older_windows": pairs[pairs.match_1_5 & (pairs.young_start >= 32)],
        "adjacent": pairs[pairs.match_1_5 & (pairs.age_gap == PERIOD)],
        "older_better_resolved": pairs[
            pairs.match_1_5 & pairs.log_sar_cm_kyr_ratio.ge(0)
            & pairs.log_p50_dt_ratio.le(0) & pairs.log_p90_dt_ratio.le(0)
        ],
    }
    summaries, site_rows = [], []
    for scenario, chosen in scenarios.items():
        series = chosen.groupby(["site", "proxy", "tsid"])[metrics].median()
        proxy = series.groupby(["site", "proxy"])[metrics].median()
        for group, sample in [("all", proxy.groupby("site")[metrics].median()), *proxy.groupby(level="proxy")]:
            n_sites = len(sample)
            if not n_sites:
                continue
            rng = np.random.default_rng(SEED)
            draws = rng.integers(0, n_sites, (4000, n_sites))
            for metric in metrics:
                vals = sample[metric].to_numpy()
                ci = np.quantile(np.median(vals[draws], axis=1), [0.025, 0.975])
                negative = int((vals < 0).sum())
                effective = int((vals != 0).sum())
                summaries.append({
                    "scenario": scenario, "proxy": group, "metric": metric,
                    "sites": n_sites, "negative_sites": negative,
                    "ratio_per24": np.exp(np.median(vals)),
                    "bootstrap_p025": np.exp(ci[0]) if n_sites >= 5 else np.nan,
                    "bootstrap_p975": np.exp(ci[1]) if n_sites >= 5 else np.nan,
                    "sign_p_two_sided": stats.binomtest(negative, effective).pvalue if effective else 1,
                })
            if group == "all":
                site_rows.append(sample.reset_index().assign(scenario=scenario))
    return pd.DataFrame(summaries), pd.concat(site_rows, ignore_index=True)


def balanced_profiles(windows, pairs):
    identity = ["site", "proxy", "tsid"]
    profiles = []
    for offset in range(len(STARTS) - 2):
        ages = STARTS[offset:offset + 3]
        matched = pairs[pairs.match_1_5 & pairs.young_start.isin(ages) & pairs.old_start.isin(ages)]
        complete = matched.groupby(identity).size().loc[lambda counts: counts.eq(3)].reset_index()[identity]
        same_series = windows[windows.start.isin(ages)].merge(complete, on=identity)
        if same_series.empty:
            continue
        ratios = np.log(same_series.set_index([*identity, "start"])[METRICS])
        ratios = ratios.sub(ratios.xs(ages[0], level="start"), level=None)
        sites = ratios.groupby(["site", "proxy", "start"])[METRICS].median()
        sites = sites.groupby(["site", "start"])[METRICS].median().reset_index()
        profiles.append(sites.assign(first_start=ages[0]))
    return pd.concat(profiles, ignore_index=True)


def plot_results(summary, profiles):
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.ticker import NullFormatter

    fonts = {font.name for font in font_manager.fontManager.ttflist}
    font = next((name for name in ("Microsoft YaHei", "Noto Sans CJK SC", "SimHei") if name in fonts), None)
    chinese = font is not None
    if chinese:
        plt.rcParams["font.family"] = font
    plt.rcParams["axes.unicode_minus"] = False
    names = (
        ["整体振幅", "4–6 千年", "6–12 千年", "12–24 千年", "高频 / 低频"]
        if chinese else ["Overall RMS", "4–6 kyr", "6–12 kyr", "12–24 kyr", "High / low"]
    )
    navy, red, gray = "#214766", "#A34732", "#55636D"
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.1), width_ratios=[1.06, 1])
    first, second = axes
    positions = np.arange(len(METRICS))
    comparisons = (
        ("matched", "主分析" if chinese else "Main", navy, -0.13),
        ("older_windows", "32 ka 以上" if chinese else "Ages ≥32 ka", red, 0.13),
    )
    for scenario, label, color, offset in comparisons:
        block = summary[(summary.scenario == scenario) & (summary.proxy == "all")]
        ratio = block.ratio_per24
        size = block.sites.iloc[0]
        label = f"{label}（{size} 站）" if chinese else f"{label} ({size} sites)"
        first.errorbar(ratio, positions + offset,
                       xerr=[ratio - block.bootstrap_p025, block.bootstrap_p975 - ratio],
                       fmt="o", color=color, capsize=3, label=label)
    first.set_yticks(positions, names)
    first.invert_yaxis()
    first.set_xscale("log")
    first.set_xticks([0.4, 0.6, 1, 1.5, 2.5], ["0.4", "0.6", "1", "1.5", "2.5"])
    first.xaxis.set_minor_formatter(NullFormatter())
    first.axvline(1, color=gray, linestyle="--", linewidth=1)
    first.set_xlabel("每老 24 千年的比值（95% 站位自助区间）" if chinese
                     else "Ratio per 24 kyr older (95% site bootstrap)")
    first.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)
    first.set_title("同孔配对结果" if chinese else "Within-core comparisons", loc="left")
    counts = profiles.groupby("first_start").site.nunique()
    selected = profiles[profiles.first_start.eq(counts.idxmax())]
    selected = selected.groupby("start")[METRICS].median()
    for key, label, color, marker in zip(
        ["rms", *BANDS], names[:4], (gray, red, "#447A68", navy), ("d", "o", "^", "s")
    ):
        second.plot(selected.index, np.exp(selected[key]), marker=marker, color=color, label=label)
    second.set_xticks(selected.index, [f"{age}–{age + PERIOD}" for age in selected.index])
    second.set_yscale("log")
    second.set_yticks([1, 2, 4, 8], ["1", "2", "4", "8"])
    second.yaxis.set_minor_formatter(NullFormatter())
    second.axhline(1, color=gray, linestyle="--", linewidth=1)
    second.set_xlabel("年龄窗口（ka BP）" if chinese else "Age window (ka BP)")
    second.set_ylabel("相对首个窗口的比值" if chinese else "Ratio to first window")
    second.set_title(f"同一批站位的年龄剖面（{counts.max()} 站）" if chinese
                     else f"Fixed-site age profiles ({counts.max()} sites)", loc="left")
    second.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=4)
    for axis in axes:
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", color="#E2E8EB", linewidth=0.65)
        axis.set_axisbelow(True)
    fig.tight_layout(w_pad=2.8)
    fig.savefig(RESULTS / "palmod_variability.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def run_screen():
    manifest, series, windows, pairs, site_status = [], [], [], [], []
    with ZipFile(RAW / "PalMod2_0_0.zip") as dataset:
        for member in sorted(name for name in dataset.namelist() if name.endswith(".lpd")):
            with ZipFile(io.BytesIO(dataset.read(member))) as archive:
                site, entries, status = get_series(archive, member)
            site_status.append({"site": site, "archive": member, "status": status,
                                "series_parsed": len(entries)})
            for entry in entries:
                metrics = within_series(entry, entry["age"])
                comparisons = list(paired_windows(entry, metrics))
                manifest.append({
                    **{key: val for key, val in entry.items() if not isinstance(val, np.ndarray)},
                    "eligible_windows": len(metrics),
                    "matched_pairs": sum(pair["match_1_5"] for pair in comparisons),
                })
                windows.extend({**{key: entry[key] for key in ("site", "tsid", "proxy")}, **row}
                               for row in metrics)
                pairs.extend(comparisons)
                if any(pair["match_1_5"] for pair in comparisons):
                    series.append(entry)
    tables = [pd.DataFrame(rows) for rows in (manifest, windows, pairs, site_status)]
    for table, name in zip(tables, ("series", "windows", "pairs", "site_screen")):
        table.to_csv(RESULTS / f"{name}.csv", index=False)
    summaries, by_site = tabulate(tables[2])
    summaries.to_csv(RESULTS / "summary.csv", index=False)
    by_site.to_csv(RESULTS / "site_effects.csv", index=False)
    profiles = balanced_profiles(tables[1], tables[2])
    profiles.to_csv(RESULTS / "balanced_profiles.csv", index=False)
    plot_results(summaries, profiles)
    manifest, _, pairs, sites = tables
    candidates = manifest[manifest.matched_pairs > 0].sort_values(["site", "tsid"])
    selected_sites = candidates.drop_duplicates("site")[["site", "ensemble_url"]]
    selected_sites = selected_sites[selected_sites.ensemble_url.ne("")]
    selected_sites.to_csv(RESULTS / "ensemble_sources.csv", index=False)
    print(f"{len(sites)} archives, {len(manifest)} parsed series, "
          f"{pairs.match_1_5.sum()} matched pairs, {len(selected_sites)} sites with ensemble URLs")
    print(summaries.query("proxy == 'all'").round(3).to_string(index=False))
    return series, pairs, selected_sites


def archive_age_models(path, draw_count):
    with ZipFile(path) as archive:
        metadata, files = archive_contents(archive)
        models = []
        for part in metadata["chronData"]:
            for model in part.get("model", []):
                method = model.get("method")
                if isinstance(method, dict):
                    method = method.get("model")
                if str(method).lower() == "bacon":
                    models.extend(model.get("ensembleTable", []))
        if len(models) != 1:
            raise ValueError(f"Expected one Bacon ensemble table, found {len(models)}")
        table = models[0]
        depth, ages = table["columns"]
        if (depth.get("units"), ages.get("units")) != ("m", "ka"):
            raise ValueError("Unexpected chronology units")
        columns = sorted(np.random.default_rng(SEED).choice(ages["number"], draw_count, replace=False))
        data = read_table(archive, files, table, usecols=[col - 1 for col in [depth["number"], *columns]])
    data = data.drop_duplicates()
    return data.iloc[:, 0].to_numpy(), data.iloc[:, 1:].to_numpy(), columns


def fetch_inputs():
    RAW.mkdir(exist_ok=True)
    if not (RAW / "PalMod2_0_0.zip").exists():
        download(COLLECTION, RAW / "PalMod2_0_0.zip")
    for name, identifier in ZUHR.items():
        path = RAW / f"{name}.tsv"
        if not path.exists():
            url = f"https://doi.pangaea.de/10.1594/PANGAEA.{identifier}?format=textfile"
            temporary = path.with_suffix(".tsv.part")
            subprocess.run(["curl", "-fLsS", "--retry", "2", "--max-time", "45",
                            url, "-o", str(temporary)], check=True)
            temporary.replace(path)


def download(url, destination):
    temporary = destination.with_suffix(destination.suffix + ".part")
    if temporary.exists():
        try:
            with ZipFile(temporary) as archive:
                complete = archive.testzip() is None
        except (OSError, BadZipFile):
            complete = False
        if complete:
            temporary.replace(destination)
            return
    subprocess.run([
        "curl", "-fLsS", "--continue-at", "-", "--max-time", "360", url, "-o", str(temporary),
    ], check=True)
    with ZipFile(temporary) as archive:
        if archive.testzip() is not None:
            raise ValueError(f"CRC check failed: {url}")
    temporary.replace(destination)


def fetch_ensembles(sources):
    target = RAW / "ensembles"
    target.mkdir(exist_ok=True)

    def fetch(source):
        path = target / f"{source.site}.lpd"
        try:
            if not path.exists():
                local_example = RAW / f"{source.site}.lpd"
                if local_example.exists():
                    shutil.copyfile(local_example, path)
                else:
                    download(source.ensemble_url, path)
            return f"{source.site}: OK"
        except (OSError, ValueError, BadZipFile, subprocess.SubprocessError) as error:
            return f"{source.site}: {error}"

    with ThreadPoolExecutor(max_workers=8) as pool:
        for result in pool.map(fetch, sources.itertuples(index=False)):
            print(result, flush=True)


def summarize_zuhr():
    paths = [RAW / f"{name}.tsv" for name in ZUHR]
    if not all(path.exists() for path in paths):
        return
    tables = []
    for path in paths:
        content = path.read_text(encoding="utf-8-sig").split("*/", 1)[1]
        data = pd.read_csv(io.StringIO(content), sep="\t").rename(columns={
            "Depth sed [m]": "depth_m", "Cal age [ka BP]": "age", "Cal age std e [±]": "analytical",
        })
        if path.stem == "zuhr_large_bulk":
            data = data.groupby(["depth_m", "Subcore"])[["age", "analytical"]].mean().reset_index()
        table = data.groupby("depth_m").agg(
            n=("age", "size"), mean_age_ka=("age", "mean"), min_age_ka=("age", "min"),
            max_age_ka=("age", "max"), sd_age_ka=("age", "std"), mean_reported_se_ka=("analytical", "mean"),
        ).reset_index()
        tables.append(table.assign(sample_type=path.stem, depth_cm=table.pop("depth_m") * 100))
    output = pd.concat(tables, ignore_index=True)
    output.to_csv(RESULTS / "zuhr_age_spread.csv", index=False)
    print(output.round(3).to_string(index=False))


def ensemble_sensitivity(rows, reference, keys, draw_count, analysis):
    metrics = [f"log_{metric}_per24" for metric in METRICS]
    per_pair = rows.groupby(keys)[metrics].median().reset_index()
    per_pair["draws_retained"] = rows.groupby(keys).size().to_numpy()
    per_pair = reference.merge(per_pair, how="left", on=keys, suffixes=("_reference", ""))
    per_pair["draws_retained"] = per_pair.draws_retained.fillna(0).astype(int)
    per_pair["analysis"] = analysis
    stable = per_pair[per_pair.draws_retained.ge(draw_count / 2)]
    reference_stable = reference.merge(stable[keys], on=keys)
    ensemble_stable = rows.merge(stable[keys], on=keys)
    independent = np.random.default_rng(SEED + 1)
    draw_sites = {}
    for (site, draw), block in ensemble_stable.groupby(["site", "draw_column"]):
        proxy_effects = block.groupby(["proxy", "tsid"])[metrics].median().groupby(level="proxy").median()
        draw_sites.setdefault(site, {})[draw] = proxy_effects.median().to_numpy()
    site_models = []
    for site, valid_draws in draw_sites.items():
        drawn = independent.choice(list(valid_draws), size=4000)
        site_models.append(np.stack([valid_draws[draw] for draw in drawn]))
    age_only = np.median(site_models, axis=0)
    full = tabulate(reference_stable)[0].query("scenario == 'matched' and proxy == 'all'").set_index("metric")
    point = tabulate(stable)[0].query("scenario == 'matched' and proxy == 'all'").set_index("metric")
    ci = np.exp(np.quantile(age_only, [0.025, 0.5, 0.975], axis=0)).T
    sensitivity = pd.DataFrame(ci, index=metrics, columns=["age_p025", "age_median", "age_p975"])
    sensitivity["same_sample_reference_ratio"] = full.ratio_per24
    sensitivity["posterior_pair_median_ratio"] = point.ratio_per24
    sensitivity["sites"] = len(draw_sites)
    sensitivity["pairs"] = len(stable)
    sensitivity["analysis"] = analysis
    sensitivity.index.name = "metric"
    return per_pair, sensitivity


def run_ensembles(entries, baseline, sources, draw_count):
    reference = baseline[baseline.match_1_5].copy()
    keys = ["site", "tsid", "young_start", "old_start"]
    reference_keys = set(reference[keys].itertuples(index=False, name=None))
    records, status = [], []
    for source in sources.itertuples(index=False):
        path = RAW / "ensembles" / f"{source.site}.lpd"
        if not path.exists():
            status.append({"site": source.site, "status": "unavailable", "url": source.ensemble_url})
            continue
        try:
            depth, ages, columns = archive_age_models(path, draw_count)
        except (ValueError, KeyError, BadZipFile) as error:
            status.append({"site": source.site, "status": str(error), "url": source.ensemble_url})
            continue
        if np.any(np.diff(depth) <= 0) or not np.all(np.isfinite(depth)):
            status.append({"site": source.site, "status": "nonmonotonic_depth", "url": source.ensemble_url})
            continue
        discrepancies = []
        ensemble_median = np.median(ages, axis=1)
        for entry in (item for item in entries if item["site"] == source.site):
            check = (entry["age"] >= 8) & (entry["age"] <= 128)
            expected = np.interp(entry["depth"], depth, ensemble_median, left=np.nan, right=np.nan)
            discrepancies.append(np.nanmedian(np.abs(expected[check] - entry["age"][check])))
            for index, column in enumerate(columns):
                age = np.interp(entry["depth"], depth, ages[:, index], left=np.nan, right=np.nan)
                windows = within_series(entry, age)
                for pair in paired_windows(entry, windows):
                    if tuple(pair[key] for key in keys) in reference_keys:
                        records.append({**pair, "draw_column": column})
        with path.open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
        status.append({"site": source.site, "status": "used", "url": source.ensemble_url,
                       "draws": draw_count, "sha256": digest,
                       "max_series_median_abs_age_difference_kyr": max(discrepancies, default=np.nan)})
    status = pd.DataFrame(status)
    status.to_csv(RESULTS / "ensemble_audit.csv", index=False)
    if not records:
        raise RuntimeError("No baseline pairs survived the available age ensembles")
    rows = pd.DataFrame(records)
    variants = (
        ("rematched", rows[rows.match_1_5], reference),
        ("baseline_pairs", rows, reference),
        ("older_rematched", rows[rows.match_1_5 & rows.young_start.ge(32)],
         reference[reference.young_start.ge(32)]),
    )
    details, summaries = zip(*(ensemble_sensitivity(sample, matched, keys, draw_count, label)
                               for label, sample, matched in variants))
    pd.concat(details).to_csv(RESULTS / "ensemble_pairs.csv", index=False)
    combined = pd.concat(summaries)
    combined.to_csv(RESULTS / "ensemble_summary.csv")
    print(f"{(status.status == 'used').sum()} sites with age models")
    print(combined.round(3).to_string())


def main():
    parser = argparse.ArgumentParser(description="Screen PALMOD and test within-core variability changes")
    parser.add_argument("--ensembles", type=int, metavar="DRAWS", help="Use cached Bacon posterior models")
    parser.add_argument("--download", action="store_true", help="Download the official observational archive")
    parser.add_argument("--download-ensembles", action="store_true", help="Fetch matched sites' LiPD archives")
    args = parser.parse_args()
    RESULTS.mkdir(exist_ok=True)
    if args.download:
        fetch_inputs()
    entries, baseline, sources = run_screen()
    summarize_zuhr()
    if args.download_ensembles:
        fetch_ensembles(sources)
    if args.ensembles:
        run_ensembles(entries, baseline, sources, args.ensembles)


if __name__ == "__main__":
    main()
