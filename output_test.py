"""Do blast counts track company output? Tests are fixed in DECISIONS.md. Run once.

    python output_test.py
"""
import datetime as dt
import itertools
import json

import numpy as np
import pandas as pd

import blasts as b

PERIOD = (dt.date(2024, 1, 1), dt.date(2026, 9, 30))


def perm_p(x, y, draws=200_000):
    """Two-sided permutation p-value for a Pearson correlation; exact when small."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    x, y = (x - x.mean()) / x.std(), (y - y.mean()) / y.std()
    n = len(x)
    if n <= 8:
        P = np.array(list(itertools.permutations(range(n))))
    else:
        rng = np.random.default_rng(0)
        P = np.vstack([np.arange(n), rng.permuted(np.tile(np.arange(n), (draws, 1)), axis=1)])
    r = (x[P] * y).mean(axis=1)
    return float((x * y).mean()), float((np.abs(r) >= abs(r[0]) - 1e-12).mean())


def interval(r, n):
    z, h = np.arctanh(r), 1.96 / np.sqrt(n - 3)
    return [round(float(np.tanh(z - h)), 2), round(float(np.tanh(z + h)), 2)]


def quarter_table(det, hours, company):
    q = lambda t: pd.DatetimeIndex(t).tz_convert(b.TZ).tz_localize(None).to_period("Q").astype(str)
    t = company.set_index("quarter").copy()
    t["blasts"] = det.groupby(q(det.time_utc)).size().reindex(t.index, fill_value=0)
    t["usable_days"] = hours.groupby(q(hours.time_utc)).usable.sum().reindex(t.index) / 24
    t["blasts_90d"] = t.blasts / t.usable_days * 90
    t["blasts_yoy"] = t.blasts_90d - t.blasts_90d.shift(4)
    t["shipments_yoy"] = 100 * (t.shipments_mt / t.shipments_prior_year_mt - 1)
    t["hours_yoy"] = 100 * (t.norcross_hours / t.norcross_hours.shift(4) - 1)
    return t


def chart(t, res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(12, 6.4), facecolor=b.SURFACE)
    gs = fig.add_gridspec(3, 2, width_ratios=[1.5, 1], hspace=0.55, wspace=0.2)
    x = np.arange(len(t))
    for i, (col, title, fmt) in enumerate((("blasts_90d", "Detected blasts per 90 days", "{:.0f}"),
                                           ("shipments_mt", "Vulcan aggregates shipments, million tons", "{:.1f}"),
                                           ("norcross_hours", "Hours worked at Norcross Quarry, thousands", "{:.1f}"))):
        ax = fig.add_subplot(gs[i, 0])
        b.style(ax)
        v = t[col] / (1000 if col == "norcross_hours" else 1)
        ax.bar(x, v, 0.6, color=b.BLUE)
        for a, h in zip(x, v):
            ax.text(a, h + v.max() * 0.04, fmt.format(h), ha="center", fontsize=8, color=b.INK)
        ax.set_ylim(0, v.max() * 1.22)
        ax.set_yticks([])
        ax.set_title(title, loc="left", fontsize=10, color=b.INK)
        ax.set_xticks(x, [q[2:4] + " " + q[4:] for q in t.index] if i == 2 else [])
    right = gs[:, 1].subgridspec(2, 1, hspace=0.55)
    panels = (("shipments_yoy (primary)", t.dropna(subset=["blasts_yoy"]), "blasts_yoy", "shipments_yoy", 1,
               "Main test, against Vulcan: no link", "Change in blasts per 90 days, year on year",
               "Shipments change, %"),
              ("hours_level", t, "blasts_90d", "norcross_hours", 1000,
               "Second test, against the quarry: linked", "Blasts per 90 days", "Hours worked, thousands"))
    for i, (key, d, xc, yc, div, title, xl, yl) in enumerate(panels):
        ax = fig.add_subplot(right[i])
        b.style(ax)
        ax.grid(color=b.GRID, lw=0.8)
        ax.scatter(d[xc], d[yc] / div, s=60, color=b.BLUE, edgecolor=b.SURFACE, lw=1.5, zorder=3)
        r = res[key]
        ax.set_title(f"{title}\ncorrelation {r['r']:+.2f}, p = {r['p']:.3f}, {r['n']} quarters",
                     loc="left", fontsize=10, color=b.INK)
        ax.margins(0.12)
        ax.set_xlabel(xl, color=b.MUTED, fontsize=9)
        ax.set_ylabel(yl, color=b.MUTED, fontsize=9)
    fig.suptitle("Blasts heard near one quarry against company output", x=0.125, ha="left",
                 color=b.INK, fontsize=13, fontweight="bold")
    fig.savefig(b.RESULTS / "blasts_vs_output.png", dpi=150, bbox_inches="tight", facecolor=b.SURFACE)


def main():
    days = b.existing(PERIOD)
    if len(days) != len(b.daterange(*PERIOD)):
        raise SystemExit("Days missing; not scored.")
    det, hours = b.scan_both(days), b.usable_hours(days)
    det.to_csv(b.RESULTS / "events_2024_2026.csv", index=False, float_format="%.4f")
    real = det[det.template == "real"]
    year = real.time_utc.dt.tz_convert(b.TZ).dt.year
    print("time blocks by year:\n", pd.crosstab(year, b.label_hours(real.time_utc)))
    print("reversed:", (det.template == "reversed").sum())
    t = quarter_table(real, hours, pd.read_csv(b.RESULTS / "company_output.csv"))
    y = t.dropna(subset=["blasts_yoy"])
    res = {}
    for name, bx, oy, d in (("shipments_yoy (primary)", "blasts_yoy", "shipments_yoy", y),
                            ("hours_yoy", "blasts_yoy", "hours_yoy", y),
                            ("shipments_level", "blasts_90d", "shipments_mt", t),
                            ("hours_level", "blasts_90d", "norcross_hours", t)):
        r, p = perm_p(d[bx], d[oy])
        res[name] = {"n": len(d), "r": round(r, 3), "p": round(p, 4), "ci95": interval(r, len(d))}
    t.round(3).to_csv(b.RESULTS / "quarterly.csv")
    (b.RESULTS / "output_test.json").write_text(json.dumps(res, indent=2) + "\n")
    print(t[["blasts", "usable_days", "blasts_90d", "blasts_yoy", "shipments_mt", "shipments_yoy",
             "norcross_hours", "hours_yoy"]].round(1).to_string())
    print(json.dumps(res, indent=2))
    chart(t, res)


if __name__ == "__main__":
    main()
