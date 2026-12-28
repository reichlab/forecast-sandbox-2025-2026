"""
EDA of NHSN reporting ratios: final / as-published weekly flu admissions, for every (release, location, week) with
lag 0-20 weeks, split by the week's final count (< 500 vs >= 500).

Motivation: isolated spikes in peakGB's 99% peak-size quantile come from a few huge revision ratios (e.g. Puerto Rico,
week ending 2024-12-28, published as 20 and finalized as 707) that the revision model resamples and applies to large
series. See size-tuning notes in the peak-models memory / summarize_tuning.py.

    python revision_ratio_eda.py   (from this directory; run with the idmodels venv, PYTHONPATH as for the tuning)

ratio = (final + 1) / (published + 1), the same offset as idmodels.peak.revision.RevisionModel. "final" is the latest
release on or before AS_OF; releases later than AS_OF - 20 weeks are excluded so every lag up to 20 has a settled
final value. Writes revision-ratio-by-lag.png, revision-ratio-scatter.png and revision-ratio-summary.txt; caches the
vintages in _cache/ (delete to refresh).
"""
import datetime
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
AS_OF = datetime.date(2026, 12, 7)
MAX_LAG = 20
THRESH = 500
CACHE = HERE / "_cache" / f"nhsn-vintages-{AS_OF}.parquet"


def vintages() -> pd.DataFrame:
    if CACHE.exists():
        return pd.read_parquet(CACHE)
    from idmodels.peak.revision import load_nhsn_vintages

    v = load_nhsn_vintages(AS_OF)
    CACHE.parent.mkdir(exist_ok=True)
    v.to_parquet(CACHE)
    return v


def ratios(v: pd.DataFrame) -> pd.DataFrame:
    v = v.dropna(subset=["inc"])
    final_as_of = v["as_of"].max()
    final = v.loc[v["as_of"] == final_as_of, ["location", "wk_end_date", "inc"]].rename(columns={"inc": "final"})
    e = v.loc[v["as_of"] <= final_as_of - pd.Timedelta(weeks=MAX_LAG)].copy()
    latest = e.groupby(["as_of", "location"])["wk_end_date"].transform("max")
    e["lag"] = ((latest - e["wk_end_date"]).dt.days // 7).astype(int)
    e = e.loc[e["lag"] <= MAX_LAG].merge(final, on=["location", "wk_end_date"])
    e["ratio"] = (e["final"] + 1) / (e["inc"] + 1)
    e["stratum"] = np.where(e["final"] >= THRESH, f"final >= {THRESH}", f"final < {THRESH}")
    return e


def fig_by_lag(e: pd.DataFrame) -> None:
    strata = [f"final < {THRESH}", f"final >= {THRESH}"]
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), sharey=True)
    lags = np.arange(MAX_LAG + 1)
    for ax, s in zip(axes, strata):
        d = e.loc[e["stratum"] == s]
        g = d.groupby("lag")["ratio"]
        q = {p: g.quantile(p).reindex(lags) for p in (0.005, 0.05, 0.25, 0.5, 0.75, 0.95, 0.995)}
        ax.fill_between(lags, q[0.005], q[0.995], color="#2a78d6", alpha=0.15, lw=0, label="0.5-99.5%")
        ax.fill_between(lags, q[0.05], q[0.95], color="#2a78d6", alpha=0.3, lw=0, label="5-95%")
        ax.fill_between(lags, q[0.25], q[0.75], color="#2a78d6", alpha=0.6, lw=0, label="25-75%")
        ax.plot(lags, q[0.5], color="#0b0b0b", lw=1.2, label="median")
        out = d.loc[(d["ratio"] > q[0.995].reindex(d["lag"]).to_numpy()) | (d["ratio"] < q[0.005].reindex(d["lag"]).to_numpy())]
        ax.scatter(out["lag"] + np.random.default_rng(0).uniform(-0.25, 0.25, len(out)), out["ratio"], s=6,
                   color="#52514e", alpha=0.5, lw=0, label="beyond 0.5/99.5%")
        ext = (d.loc[d["ratio"] > 3].sort_values("ratio", ascending=False).drop_duplicates(["location", "wk_end_date"])
               .head(8))
        for _, r in ext.iterrows():
            ax.annotate(f"{r['location']} {r['wk_end_date']:%Y-%m-%d}", (r["lag"], r["ratio"]), fontsize=6.5,
                        color="#d03b2f", xytext=(3, 2), textcoords="offset points")
        ax.axhline(1, color="#0b0b0b", lw=0.5)
        for h in (3, 1 / 3):
            ax.axhline(h, color="#d03b2f", lw=0.6, ls="--")
        ax.set_yscale("log")
        ax.set_title(f"{s}   ({len(d):,} values, {d[['location', 'wk_end_date']].drop_duplicates().shape[0]:,} location-weeks)",
                     fontsize=10, loc="left")
        ax.set_xlabel("lag (weeks before the newest week of the release)")
        ax.set_xticks(lags[::2])
        ax.grid(alpha=0.3, lw=0.4)
    axes[0].set_ylabel("final / as-published  ((final+1)/(published+1), log scale)")
    axes[1].legend(fontsize=7.5, loc="lower right")
    fig.suptitle("NHSN reporting ratio by lag, all releases and locations (red dashed: 3x and 1/3x; labelled: the 8 largest location-weeks > 3x)",
                 fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(HERE / "revision-ratio-by-lag.png", dpi=150)


def fig_scatter(e: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(7, 6.3))
    sc = ax.scatter(e["inc"] + 1, e["final"] + 1, c=e["lag"], cmap="viridis", s=3, alpha=0.4, lw=0)
    lim = [1, e[["inc", "final"]].max().max() * 1.5]
    ax.plot(lim, lim, color="#0b0b0b", lw=0.6)
    for k in (3, 1 / 3):
        ax.plot(lim, [x * k for x in lim], color="#d03b2f", lw=0.6, ls="--")
    ax.axhline(THRESH + 1, color="#52514e", lw=0.6, ls=":")
    ext = e.loc[(e["ratio"] > 3) & (e["final"] >= THRESH)].drop_duplicates(["location", "wk_end_date"])
    for _, r in ext.iterrows():
        ax.annotate(f"{r['location']} {r['wk_end_date']:%Y-%m-%d}", (r["inc"] + 1, r["final"] + 1), fontsize=7,
                    color="#d03b2f", xytext=(4, 0), textcoords="offset points")
    ax.set(xscale="log", yscale="log", xlim=lim, ylim=lim, xlabel="as published + 1", ylabel="final + 1")
    ax.set_title(f"As-published vs final, lags 0-{MAX_LAG} (dotted: final = {THRESH}; dashed: 3x, 1/3x)", fontsize=10,
                 loc="left")
    fig.colorbar(sc, ax=ax, label="lag (weeks)", shrink=0.8)
    ax.grid(alpha=0.3, lw=0.4)
    fig.tight_layout()
    fig.savefig(HERE / "revision-ratio-scatter.png", dpi=150)


def summary(e: pd.DataFrame) -> str:
    e = e.assign(lag_group=pd.cut(e["lag"], [-1, 0, 2, 5, 10, 20], labels=["0", "1-2", "3-5", "6-10", "11-20"]))
    g = e.groupby(["stratum", "lag_group"], observed=True)["ratio"]
    t = pd.DataFrame({"n": g.size(), "median": g.median(), "q99": g.quantile(0.99), "max": g.max(), "min": g.min(),
                      "share >1.5x": g.apply(lambda r: (r > 1.5).mean()), "share >2x": g.apply(lambda r: (r > 2).mean()),
                      "share >3x": g.apply(lambda r: (r > 3).mean()), "share <1/2": g.apply(lambda r: (r < 0.5).mean())})
    ext = (e.loc[e["ratio"] > 3].groupby(["location", "wk_end_date", "stratum"])
           .agg(final=("final", "first"), published_min=("inc", "min"), max_ratio=("ratio", "max"), n_releases=("as_of", "nunique"))
           .sort_values("max_ratio", ascending=False))
    return (f"releases {e['as_of'].min():%Y-%m-%d} .. {e['as_of'].max():%Y-%m-%d}, final = release of {AS_OF} or earlier\n\n"
            + t.round(4).to_string() + "\n\nlocation-weeks with any ratio > 3x\n" + ext.round(1).to_string())


if __name__ == "__main__":
    e = ratios(vintages())
    fig_by_lag(e)
    fig_scatter(e)
    s = summary(e)
    (HERE / "revision-ratio-summary.txt").write_text(s)
    print(s)
