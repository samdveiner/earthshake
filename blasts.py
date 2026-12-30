"""Detect quarry blasts at Vulcan's Norcross Quarry with one seismometer (N4.Y52A).

    python blasts.py download    # fetch each day, filter, shrink, delete the raw file
    python blasts.py calibrate   # set the threshold on Feb-Mar only, write frozen.json
    python blasts.py scan        # apply the frozen threshold to Apr-Jul
    python blasts.py report      # join local time, score the criteria, draw charts
    python blasts.py download2025 ; python blasts.py test2025
                                 # held-out year: events BOTH frozen detectors flag

The detector functions (prepare_day ... pick_peaks) never see local time.
Local time enters only in the evaluation section.
"""
import datetime as dt
import json
import sys
import urllib.request
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import butter, oaconvolve, sosfiltfilt

ROOT = Path(__file__).parent
DAYS, RESULTS, FROZEN = ROOT / "data/days", ROOT / "results", ROOT / "frozen.json"
METHOD = "energy"             # "template" was attempt 1 and failed; see DECISIONS.md

NET, STA, LOC, CHANS = "N4", "Y52A", "00", ("HHZ", "HH1", "HH2")
URL = "https://earthscope-geophysical-data.s3.us-east-2.amazonaws.com/miniseed/{n}/{y}/{j:03d}/{s}.{n}.{y}.{j:03d}"
RAW_FS, FS = 100, 20          # recorded and stored sample rates, Hz
BAND = (2.0, 8.0)             # Hz, one band only
SEED_P = pd.Timestamp("2026-07-29T15:01:07.88Z")   # USGS P pick at Y52A for se60625866
PRE, POST = 0.5, 8.0          # template window around P, seconds
MERGE_S = 30                  # detections closer than this are one event
FLOOR = {"template": 0.15, "energy": 2.0}   # lowest score worth storing
CALIB = (dt.date(2026, 2, 1), dt.date(2026, 3, 31))
EVAL = (dt.date(2026, 4, 1), dt.date(2026, 7, 31))
HELDOUT = (dt.date(2025, 1, 1), dt.date(2025, 12, 31))
AGREE_S = 10                  # both detectors within this many seconds = same event
MAX_FALSE_PER_30D = 1.0
TZ = "America/New_York"


def daterange(a, b):
    return [a + dt.timedelta(i) for i in range((b - a).days + 1)]


# ---------------------------------------------------------------- waveforms
def prepare_day(stream, day):
    """Band-pass and shrink one UTC day to a (3, n) float32 grid plus a validity mask."""
    n = 86400 * RAW_FS
    t0 = pd.Timestamp(day, tz="UTC").timestamp()
    sos = butter(4, BAND, "bandpass", fs=RAW_FS, output="sos")
    out = np.zeros((3, 86400 * FS), np.float32)
    ok = np.ones(86400 * FS, bool)
    for c, chan in enumerate(CHANS):
        st = stream.select(network=NET, station=STA, location=LOC, channel=chan).copy()
        st.merge(method=1)                      # overlaps resolved, gaps stay masked
        x, m = np.zeros(n), np.zeros(n, bool)
        for tr in st.split():
            if tr.stats.sampling_rate != RAW_FS or tr.stats.npts < 10 * RAW_FS:
                continue
            i = round((tr.stats.starttime.timestamp - t0) * RAW_FS)
            y = sosfiltfilt(sos, tr.data - tr.data.mean())
            a, b = max(i, 0), min(i + len(y), n)
            if b <= a:
                continue
            x[a:b] = y[a - i:b - i]
            # drop 2 s of filter ringing at real gaps, not at the day boundary
            a2 = a + 2 * RAW_FS if i > RAW_FS else a
            b2 = b - 2 * RAW_FS if i + len(y) < n - RAW_FS else b
            m[a2:b2] = True
        # 8 Hz upper corner sits below the new 10 Hz Nyquist frequency
        out[c] = x[::RAW_FS // FS]
        ok &= m[::RAW_FS // FS]
    return out, ok


def fetch_day(day):
    from obspy import read
    dest = DAYS / f"{day}.npz"
    if dest.exists():
        return day, "cached"
    raw = dest.with_suffix(".raw")
    url = URL.format(n=NET, s=STA, y=day.year, j=day.timetuple().tm_yday)
    try:
        with urllib.request.urlopen(url, timeout=120) as r:
            body = r.read()
            if len(body) != int(r.headers["Content-Length"]):
                raise IOError("truncated download")
        raw.write_bytes(body)
        data, ok = prepare_day(read(str(raw), format="MSEED"), day)
        tmp = dest.with_suffix(".tmp.npz")
        np.savez(tmp, data=data, ok=ok, url=url,
                 downloaded=dt.datetime.now(dt.UTC).isoformat())
        tmp.rename(dest)
        return day, f"ok {len(body) / 1e6:.0f} MB, {ok.mean():.1%} usable"
    except Exception as e:                       # reported, never papered over
        return day, f"FAILED {type(e).__name__}: {e}"
    finally:
        raw.unlink(missing_ok=True)


def load_day(day):
    z = np.load(DAYS / f"{day}.npz")
    return z["data"].astype(float), z["ok"]


# ---------------------------------------------------------------- detector
def cut_template():
    x, ok = load_day(SEED_P.date())
    p = (SEED_P - SEED_P.normalize()).total_seconds()
    a, b = round((p - PRE) * FS), round((p + POST) * FS)
    assert ok[a:b].all(), "seed window has a gap"
    return x[:, a:b]


def correlate(x, ok, tmpl):
    """Mean over components of the normalized correlation. Index = window start."""
    n = tmpl.shape[1]
    total = np.zeros(x.shape[1] - n + 1)
    for ch, t in zip(x, tmpl):
        t = t - t.mean()
        num = oaconvolve(ch, t[::-1], mode="valid")
        s1 = np.concatenate([[0], np.cumsum(ch)])
        s2 = np.concatenate([[0], np.cumsum(ch ** 2)])
        var = (s2[n:] - s2[:-n]) - (s1[n:] - s1[:-n]) ** 2 / n
        good = var > 1e-6 * np.median(var[var > 0]) if (var > 0).any() else var > 0
        den = np.sqrt(np.where(good, var, 1) * (t @ t))
        total += np.where(good, num / den, 0)
    bad = np.concatenate([[0], np.cumsum(~ok)])
    return np.where(bad[n:] - bad[:-n] == 0, total / len(x), 0)


def energy_score(x, ok):
    """P-to-noise amplitude ratio where a blast-like energy pattern follows, else 0.
    Index = candidate P time. Windows are explained in DECISIONS.md."""
    n = x.shape[1]
    cum = np.concatenate([[0], np.cumsum((x ** 2).sum(axis=0))])
    bad = np.concatenate([[0], np.cumsum(~ok)])
    t = np.arange(round(20.3 * FS), n - 10 * FS)

    def amp(a, b):
        a, b = round(a * FS), round(b * FS)
        return np.sqrt(np.maximum(cum[t + b] - cum[t + a], 0) / (b - a))

    noise, p, main, tail = amp(-20.3, -0.3), amp(0, 1.2), amp(1.3, 3.8), amp(6, 10)
    # P must fill both halves of its window, or the front edge of a lone spike passes as P
    sustained = np.minimum(amp(0, 0.6), amp(0.6, 1.2))
    usable = (bad[t + 10 * FS] - bad[t - round(20.3 * FS)] == 0) & (noise > 0)
    hit = usable & (main >= 1.5 * p) & (main >= 3 * tail)
    out = np.zeros(n)
    out[t[hit]] = sustained[hit] / noise[hit]
    return out


def pick_peaks(cc, floor, gap=MERGE_S * FS):
    """Local maxima above floor, strongest first, none within `gap` of a stronger one."""
    idx = np.flatnonzero(cc >= floor)
    kept, blocked = [], np.zeros(len(cc), bool)
    for i in idx[np.argsort(-cc[idx], kind="stable")]:
        if not blocked[i]:
            kept.append(i)
            blocked[max(0, i - gap):i + gap + 1] = True
    return np.array(sorted(kept), int)


def scan_day(args):
    day, tmpl, method = args
    x, ok = load_day(day)
    rows = []
    for kind in ("real", "reversed"):
        flip = kind == "reversed"
        if method == "template":
            cc, lead = correlate(x, ok, tmpl[:, ::-1] if flip else tmpl), PRE
        else:
            cc, lead = energy_score(x[:, ::-1], ok[::-1]) if flip else energy_score(x, ok), 0
        for i in pick_peaks(cc, FLOOR[method]):
            at = x.shape[1] - 1 - i if flip and method == "energy" else i
            when = pd.Timestamp(day, tz="UTC") + pd.Timedelta(seconds=at / FS + lead)
            rows.append((kind, when, cc[i]))
    return rows


def scan(days, method=METHOD):
    tmpl = cut_template()
    with ProcessPoolExecutor(6) as ex:
        rows = [r for d in ex.map(scan_day, [(d, tmpl, method) for d in days]) for r in d]
    df = pd.DataFrame(rows, columns=["template", "time_utc", "cc"]).sort_values("time_utc")
    # merge across midnight too
    out = []
    for _, g in df.groupby("template"):
        near = g.time_utc.diff().dt.total_seconds() < MERGE_S
        drop = [g.index[k - 1] if g.cc.iloc[k] > g.cc.iloc[k - 1] else g.index[k]
                for k in np.flatnonzero(near)]
        out.append(g.drop(index=drop))
    return pd.concat(out).sort_values("time_utc").reset_index(drop=True)


def both_agree(template_det, energy_det):
    """Events flagged by both detectors, separately for real and reversed.
    A reversed template hit is timed from its start; its mirrored P comes POST - PRE later,
    which is where the reversed energy detector puts it, so align them before matching."""
    out = []
    for kind in ("real", "reversed"):
        a = template_det[template_det.template == kind].copy()
        e = energy_det[energy_det.template == kind].copy()
        for d in (a, e):
            d["time_utc"] = d.time_utc.astype("datetime64[us, UTC]")
        if kind == "reversed":
            a["time_utc"] += pd.Timedelta(seconds=POST - PRE)
        m = pd.merge_asof(a.sort_values("time_utc"),
                          e.sort_values("time_utc")[["time_utc", "cc"]].rename(columns={"cc": "energy"}),
                          on="time_utc", direction="nearest", tolerance=pd.Timedelta(seconds=AGREE_S))
        out.append(m.dropna(subset=["energy"]))
    return pd.concat(out).sort_values("time_utc").reset_index(drop=True)


def choose_threshold(reversed_cc, usable_days):
    """Lowest cut at which the reversed template fires <= 1 time per 30 usable days."""
    allowed = int(MAX_FALSE_PER_30D * usable_days / 30)
    s = np.sort(np.asarray(reversed_cc))[::-1]
    if len(s) <= allowed:
        raise ValueError("FLOOR too high to calibrate")
    return float(np.nextafter(s[allowed], 2)), allowed


def existing(period):
    days = [d for d in daterange(*period) if (DAYS / f"{d}.npz").exists()]
    missing = len(daterange(*period)) - len(days)
    if missing:
        print(f"WARNING: {missing} days missing from {period[0]}..{period[1]}")
    return days


# ---------------------------------------------------------------- evaluation
def label_hours(times_utc):
    """'day' = Mon-Fri 08-18 local, not a federal holiday. 'off' = 20-06, Sundays,
    holidays. 'other' = Saturday daytime and weekday shoulders: shown, not scored."""
    from pandas.tseries.holiday import USFederalHolidayCalendar
    loc = pd.DatetimeIndex(times_utc).tz_convert(TZ)
    hol = set(USFederalHolidayCalendar().holidays("2023-12-01", "2027-02-01").date)
    hol |= {dt.date(y, 7, 4) for y in range(2024, 2027)}
    h, wd = loc.hour, loc.day_of_week
    is_hol = np.array([d in hol for d in loc.date], bool)
    off = (h >= 20) | (h < 6) | (wd == 6) | is_hol
    day = (wd < 5) & (h >= 8) & (h < 18) & ~is_hol
    return np.where(off, "off", np.where(day, "day", "other"))


def usable_hours(days):
    """Fraction of each UTC hour with usable data."""
    rows = []
    for d in days:
        frac = np.load(DAYS / f"{d}.npz")["ok"].reshape(24, -1).mean(axis=1)
        rows += [(pd.Timestamp(d, tz="UTC") + pd.Timedelta(hours=h), f) for h, f in enumerate(frac)]
    return pd.DataFrame(rows, columns=["time_utc", "usable"])


def score(det, hours):
    det, hours = det.copy(), hours.copy()
    det["block"], hours["block"] = label_hours(det.time_utc), label_hours(hours.time_utc)
    real, rev = det[det.template == "real"], det[det.template == "reversed"]
    H = hours.groupby("block").usable.sum()
    n = {b: int((real.block == b).sum()) for b in ("day", "off", "other")}
    r = {b: int((rev.block == b).sum()) for b in ("day", "off", "other")}
    ratio = (n["day"] / H["day"]) / (max(n["off"], 1) / H["off"])   # zero counts as one
    null = n["day"] / max(r["day"], 1)
    return {"new_detections": len(real), "real": n, "reversed": r,
            "usable_hours": {k: round(float(v), 1) for k, v in H.items()},
            "uptime": round(float(hours.usable.mean()), 4),
            "day_vs_off_rate_ratio": round(ratio, 2), "real_vs_reversed_day": round(null, 2),
            "pass": {"at_least_10_new": len(real) >= 10, "rate_ratio_5x": bool(ratio >= 5),
                     "beats_reversed_3x": bool(null >= 3)}}


def drop_seed(det):
    return det[(det.time_utc - SEED_P).abs() > pd.Timedelta(seconds=MERGE_S)]


# ---------------------------------------------------------------- charts
BLUE, ORANGE, INK, MUTED, GRID, SURFACE = "#257de0", "#f47230", "#191919", "#666666", "#e5e5e5", "#ffffff"


def style(ax):
    ax.set_facecolor(SURFACE)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#c3c2b7")
    ax.tick_params(length=0, colors=MUTED, labelsize=9)


def main_chart(det, out=RESULTS, period="Apr-Jul 2026"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    loc = det.time_utc.dt.tz_convert(TZ)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), width_ratios=[2.4, 1], facecolor=SURFACE)
    panels = [(loc.dt.hour, range(24), [f"{h}" for h in range(24)], "Local hour of day"),
              (loc.dt.day_of_week, range(7), "Mon Tue Wed Thu Fri Sat Sun".split(), "Day of week")]
    for ax, (key, cats, names, xlabel) in zip(axes, panels):
        style(ax)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for k, (kind, col, lab) in enumerate((("real", BLUE, "Real data"),
                                              ("reversed", ORANGE, "Same data, time-reversed"))):
            v = key[det.template == kind].value_counts().reindex(cats, fill_value=0)
            ax.bar(np.arange(len(v)) + (k - 0.5) * 0.4, v, 0.36, color=col,
                   label=f"{lab} ({len(det[det.template == kind])})")
        ax.set_xticks(list(cats), names)
        ax.set_xlabel(xlabel, color=MUTED, fontsize=9)
        ax.margins(y=0.3)
        ax.yaxis.get_major_locator().set_params(integer=True)
    axes[0].set_ylabel(f"Detections, {period}", color=MUTED, fontsize=9)
    axes[0].legend(frameon=False, fontsize=9, labelcolor=INK, loc="upper left")
    fig.suptitle("When the blast detector fires, station N4.Y52A near Norcross Quarry",
                 x=0.01, ha="left", color=INK, fontsize=13, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out / "detections_by_time.png", dpi=160)


def random_ten(det, out=RESULTS):
    import matplotlib.pyplot as plt
    real = det[det.template == "real"]
    pick = real.sample(min(10, len(real)), random_state=2026).sort_values("time_utc")
    tmpl = cut_template()[0]
    t = np.arange(len(tmpl)) / FS - PRE
    fig, axes = plt.subplots(5, 2, figsize=(11, 9), sharex=True, facecolor=SURFACE)
    for ax in axes.flat[len(pick):]:
        ax.set_visible(False)
    for ax, r in zip(axes.flat, pick.itertuples()):
        style(ax)
        ax.set_yticks([])
        x, _ = load_day(r.time_utc.date())
        i = round((r.time_utc - r.time_utc.normalize()).total_seconds() * FS)
        a, b = max(0, i - 10 * FS), min(x.shape[1], i + 20 * FS)
        seg = x[0, a:b]
        w = x[0, max(0, i - round(PRE * FS)):i + round(POST * FS)]
        ax.plot((np.arange(a, b) - i) / FS, seg / np.abs(w).max(), color=BLUE, lw=0.8)
        ax.plot(t, tmpl / np.abs(tmpl).max() - 2.4, color=MUTED, lw=0.8)
        ax.set_ylim(-3.6, 1.8)
        ax.set_title(f"{r.time_utc.tz_convert(TZ):%a %d %b %H:%M} local, score {r.cc:.2f}",
                     loc="left", fontsize=9, color=INK)
    for ax in axes[-1]:
        ax.set_xlabel("Seconds from estimated P arrival", color=MUTED, fontsize=9)
    fig.suptitle("Ten randomly drawn detections (blue) above the seed blast (gray), vertical component",
                 x=0.01, ha="left", color=INK, fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out / "random_ten.png", dpi=140)


# ---------------------------------------------------------------- commands
def cmd_download(days=None):
    DAYS.mkdir(parents=True, exist_ok=True)
    days = days or daterange(CALIB[0], EVAL[1])
    with ProcessPoolExecutor(8) as ex:
        for k, f in enumerate(as_completed([ex.submit(fetch_day, d) for d in days]), 1):
            print(f"{k}/{len(days)}", *f.result(), flush=True)


def cmd_calibrate():
    if FROZEN.exists():
        sys.exit("frozen.json already exists; the threshold is set once.")
    RESULTS.mkdir(exist_ok=True)
    days = existing(CALIB)
    det, usable = scan(days), usable_hours(days).usable.sum() / 24
    thr, allowed = choose_threshold(det[det.template == "reversed"].cc, usable)
    FROZEN.write_text(json.dumps({
        "method": METHOD, "threshold": thr, "band_hz": BAND, "calibration": [str(d) for d in CALIB],
        "usable_days": round(float(usable), 2), "reversed_detections_allowed": allowed,
        "real_detections_in_calibration": int(((det.template == "real") & (det.cc >= thr)).sum()),
        "frozen_at": dt.datetime.now(dt.UTC).isoformat()}, indent=2) + "\n")
    print(FROZEN.read_text())


def cmd_scan():
    thr = json.loads(FROZEN.read_text())["threshold"]
    det = scan(existing(EVAL))
    seed = det[(det.template == "real") & ((det.time_utc - SEED_P).abs() < pd.Timedelta(seconds=2))]
    print("seed recovered:", seed.to_dict("records"))
    det[det.cc >= thr].to_csv(RESULTS / "detections.csv", index=False, float_format="%.4f")
    print(det[det.cc >= thr].groupby("template").size())


def cmd_report():
    det = pd.read_csv(RESULTS / "detections.csv", parse_dates=["time_utc"])
    det = drop_seed(det)
    s = score(det, usable_hours(existing(EVAL)))
    (RESULTS / "score.json").write_text(json.dumps(s, indent=2) + "\n")
    print(json.dumps(s, indent=2))
    main_chart(det)
    random_ten(det)


def scan_both(days):
    parts = []
    for method, path in (("template", ROOT / "frozen_template.json"), ("energy", FROZEN)):
        det = scan(days, method)
        parts.append(det[det.cc >= json.loads(path.read_text())["threshold"]])
        print(method, "alone:", parts[-1].groupby("template").size().to_dict())
    return both_agree(*parts)


def cmd_test2025():
    out = RESULTS / "heldout_2025"
    out.mkdir(parents=True, exist_ok=True)
    days = existing(HELDOUT)
    det = scan_both(days)
    det.to_csv(out / "detections.csv", index=False, float_format="%.4f")
    s = score(det, usable_hours(days))
    (out / "score.json").write_text(json.dumps(s, indent=2) + "\n")
    print(json.dumps(s, indent=2))
    main_chart(det, out, "2025")
    random_ten(det, out)


if __name__ == "__main__":
    {"download": cmd_download, "calibrate": cmd_calibrate,
     "scan": cmd_scan, "report": cmd_report, "test2025": cmd_test2025,
     "download_more": lambda: cmd_download(daterange(dt.date(2024, 1, 1), dt.date(2024, 12, 31))
         + daterange(dt.date(2026, 1, 1), dt.date(2026, 1, 31))
         + daterange(dt.date(2026, 8, 1), dt.date(2026, 9, 30))),
     "download2025": lambda: cmd_download(daterange(*HELDOUT))}[sys.argv[1]]()
