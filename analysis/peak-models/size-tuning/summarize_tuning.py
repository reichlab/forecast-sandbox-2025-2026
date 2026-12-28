"""
Summaries for the peakGB size-model tuning (December 2026; idmodels branch peakgb-size-tuning).

    python summarize_tuning.py ilinet  # gbqr__T* forecasts in ilinet-validation/forecasts (states, @rtrev)
    python summarize_tuning.py nhsn    # UMass-peak_gbqr__T* folders in nhsn-hindcasts (states + US)

Prints, per variant: WIS (raw ILINet scale / NHSN counts) and log-WIS relative to the live control T0, 50% / 95%
coverage, the share of forecasts whose true peak is above the 97.5% quantile, the median ratio of the 99% quantile to
the true peak by weeks from the peak, and the fit / forecast times from the timings folder. Scores are cached in
size-tuning/scores-<setting>.csv; delete that file to rescore.
"""
import glob
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PEAK = HERE.parent
sys.path.insert(0, str(PEAK))
pd.set_option("display.width", 250)
BINS = [-99, -7, -4, 0, 3, 6, 10, 99]
LABELS = ["<=-7", "-6..-4", "-3..0", "1..3", "4..6", "7..10", ">10"]


def wis(taus, vals, y):
    return 2 * np.mean((np.asarray(y <= vals, dtype=float) - taus) * (vals - y))


def ilinet_scores() -> pd.DataFrame:
    import validate_ilinet as V

    path = HERE / "scores-ilinet.csv"
    if path.exists():
        return pd.read_csv(path)
    tmp = HERE / "_ilinet_forecasts"
    (tmp / "forecasts").mkdir(parents=True, exist_ok=True)
    for f in (PEAK / "ilinet-validation" / "forecasts").glob("gbqr__T*@rtrev_*.parquet"):
        (tmp / "forecasts" / f.name).write_bytes(f.read_bytes())
    V.OUT = tmp
    sc = V.score(pd.read_parquet(PEAK / "ilinet-validation" / "data-ilinet-flusurvnet.parquet"))
    sc = sc.loc[sc["agg_level"] == "state"].copy()
    sc["model"] = sc["model"].str.replace("@rtrev", "").str.replace("gbqr__", "")
    sc["miss_hi"] = (sc["pit_size"] >= 0.975).astype(float)
    sc.to_csv(path, index=False)
    for f in (tmp / "forecasts").iterdir():
        f.unlink()
    (tmp / "forecasts").rmdir()
    tmp.rmdir()
    return sc


def nhsn_scores() -> pd.DataFrame:
    path = HERE / "scores-nhsn.csv"
    cached = pd.read_csv(path, dtype={"location": str}) if path.exists() else pd.DataFrame(columns=["model"])
    oracle = pd.read_csv(PEAK / "peak-oracle.csv", dtype={"location": str}).set_index(["season", "location"])
    from idmodels.peak.base import season_of

    rows = []
    for d in sorted((PEAK / "nhsn-hindcasts").glob("UMass-peak_gbqr__T*")):
        model = d.name.replace("UMass-peak_gbqr__", "")
        if model in set(cached["model"]):  # cached models are not rescored: delete scores-nhsn.csv to rescore all
            continue
        for f in sorted(d.glob("*.csv")):
            fc = pd.read_csv(f, dtype={"location": str, "output_type_id": str})
            ref = fc["reference_date"].iloc[0]
            season = season_of(pd.Timestamp(ref).date())
            q = fc.loc[fc["output_type"] == "quantile"].assign(tau=lambda x: x["output_type_id"].astype(float))
            pmf = fc.loc[fc["output_type"] == "pmf"]
            for loc, g in q.groupby("location"):
                if (season, loc) not in oracle.index:
                    continue
                tr = oracle.loc[(season, loc)]
                g = g.sort_values("tau")
                taus, vals, y = g["tau"].to_numpy(), g["value"].to_numpy(float), float(tr["peak_count"])
                wfp = (pd.Timestamp(ref) - pd.Timestamp(tr["peak_week"])).days // 7
                rec = dict(model=model, season=season, reference_date=ref, location=loc, weeks_from_peak=wfp,
                           peak_count=y, wis=wis(taus, vals, y), wis_log=wis(taus, np.log1p(vals), np.log1p(y)),
                           cov50=float(np.interp(0.25, taus, vals) <= y <= np.interp(0.75, taus, vals)),
                           cov95=float(np.interp(0.025, taus, vals) <= y <= np.interp(0.975, taus, vals)),
                           miss_hi=float(y > np.interp(0.975, taus, vals)), q99_ratio=vals[-1] / y if y > 0 else np.nan,
                           q99_q975=vals[-1] / max(np.interp(0.975, taus, vals), 1.0))
                p = pmf.loc[pmf["location"] == loc].set_index("output_type_id")["value"]
                if not tr["tied"] and tr["peak_week"] in p.index:
                    rec["log_score"] = np.log(max(p[tr["peak_week"]], 1e-300))
                rows.append(rec)
    sc = pd.concat([cached, pd.DataFrame(rows)], ignore_index=True) if rows else cached
    if rows:
        sc.to_csv(path, index=False)
    return sc


def timings(folder: Path) -> pd.DataFrame:
    t = pd.DataFrame([json.load(open(f)) for f in glob.glob(str(folder / "*.json"))])
    t["model"] = t["model"].str.replace("@rtrev", "").str.replace("gbqr__", "")
    if "forecast_seconds" in t:  # NHSN: first forecast of a season includes the fit
        t["per_date_s"] = t["forecast_seconds"].apply(lambda v: float(np.median(v[1:])) if len(v) > 1 else np.nan)
        t["total_seconds"] = t["forecast_seconds"].apply(sum)
    # fit times are noisy on shared nodes: report the minimum over seasons
    return t.groupby("model").agg(size_fit_s=("size_fit_seconds", "min"), total_s=("total_seconds", "min"),
                                  **({"per_date_s": ("per_date_s", "median")} if "per_date_s" in t else {}))


def summarize(sc: pd.DataFrame, timing: pd.DataFrame, min_peak: float | None = None) -> None:
    m = sc.groupby(["model", "season"])[["wis", "wis_log", "cov50", "cov95", "miss_hi"]].mean()
    by_season = m[["wis", "wis_log", "cov95"]].unstack("season")
    overall = m.groupby("model").mean()
    for c in ["wis", "wis_log"]:
        overall[f"rel_{c}"] = overall[c] / overall.loc["T0", c]
        for s in by_season[c].columns:
            overall[f"rel_{c} {s[2:]}"] = by_season[(c, s)] / by_season.loc["T0", (c, s)]
    for s in by_season["cov95"].columns:
        overall[f"cov95 {s[2:]}"] = by_season[("cov95", s)]
    tail = sc if min_peak is None else sc.loc[sc["peak_count"] >= min_peak]
    b = pd.cut(tail["weeks_from_peak"], BINS, labels=LABELS)
    q99 = tail.groupby([b, "model"], observed=True)["q99_ratio"].median().unstack(0)
    hi = tail.groupby([b, "model"], observed=True)["miss_hi"].mean().unstack(0)
    print("Overall (mean over seasons); rel_* relative to T0 (lower is better)")
    print(overall.drop(columns=["wis", "wis_log"]).join(timing).sort_values("rel_wis").round(3).to_string())
    print("\nMedian 99% quantile / true peak, by weeks from the true peak")
    print(q99.round(2).to_string())
    print("\nShare with the true peak above the 97.5% quantile, by weeks from the true peak")
    print(hi.round(3).to_string())
    print("\nlog-WIS by weeks from the true peak")
    print(tail.groupby([b, "model"], observed=True)["wis_log"].mean().unstack(0).round(3).to_string())
    if "q99_q975" in sc:
        print("\nUpper-tail spikes: 99% / 97.5% quantile (spike = ratio > 2)")
        g = sc.groupby("model")["q99_q975"]
        print(pd.DataFrame({"median": g.median(), "q90": g.quantile(0.9), "q99": g.quantile(0.99), "max": g.max(),
                            "share > 2": g.apply(lambda r: (r > 2).mean())}).round(3).to_string())
    if "log_score" in sc:
        print("\nPeak-week log score by season")
        print(sc.groupby(["model", "season"])["log_score"].mean().unstack().round(4).to_string())


if __name__ == "__main__":
    setting = sys.argv[1]
    if setting == "ilinet":
        summarize(ilinet_scores(), timings(PEAK / "ilinet-validation" / "timings"))
    else:
        summarize(nhsn_scores(), timings(PEAK / "nhsn-hindcasts" / "timings"), min_peak=50)
