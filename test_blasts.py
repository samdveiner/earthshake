"""Tests for the parts that could silently ruin the result. Signals here are SYNTHETIC."""
import inspect

import numpy as np
import pandas as pd

import blasts as b


def test_clock_change():
    # US clocks moved forward on 8 March 2026. 12:30 UTC is 07:30 before, 08:30 after.
    got = b.label_hours(pd.to_datetime(["2026-03-06T12:30Z", "2026-03-09T12:30Z"]))
    assert list(got) == ["other", "day"]


def test_blocks_and_holidays():
    t = pd.to_datetime(["2026-05-25T15:00Z",   # Memorial Day, late morning
                        "2026-07-04T15:00Z",   # Independence Day, a Saturday
                        "2026-05-24T15:00Z",   # Sunday
                        "2026-05-23T15:00Z",   # Saturday daytime
                        "2026-05-26T15:00Z",   # Tuesday
                        "2026-05-26T03:00Z"])  # Monday 11 pm local
    assert list(b.label_hours(t)) == ["off", "off", "off", "other", "day", "off"]


def test_rates_use_usable_hours():
    hours = pd.DataFrame({"time_utc": pd.date_range("2026-04-06", periods=24 * 14, freq="h", tz="UTC")})
    hours["usable"] = 1.0
    det = pd.DataFrame({"template": "real", "cc": 0.9, "time_utc": pd.to_datetime(
        ["2026-04-07T15:00Z", "2026-04-08T15:00Z", "2026-04-08T03:00Z"])})
    full = b.score(det, hours)["day_vs_off_rate_ratio"]
    day = b.label_hours(hours.time_utc) == "day"
    hours.loc[day, "usable"] = 0.5          # half the daytime lost -> daytime rate doubles
    assert np.isclose(b.score(det, hours)["day_vs_off_rate_ratio"], 2 * full, atol=0.02)


def synthetic():
    rng = np.random.default_rng(0)
    n = round((b.PRE + b.POST) * b.FS)
    tmpl = rng.normal(size=(3, n)) * np.exp(-np.arange(n) / 40)
    return rng, tmpl, rng.normal(size=(3, 20000))


def test_planted_signal_found_at_right_place():
    _, tmpl, x = synthetic()
    x[:, 7000:7000 + tmpl.shape[1]] += 5 * tmpl
    ok = np.ones(x.shape[1], bool)
    cc = b.correlate(x, ok, tmpl)
    assert cc.argmax() == 7000 and cc.max() > 0.7
    assert b.correlate(x, ok, tmpl[:, ::-1]).max() < cc.max() / 2


def test_gap_blocks_detection():
    _, tmpl, x = synthetic()
    x[:, 7000:7000 + tmpl.shape[1]] += 5 * tmpl
    ok = np.ones(x.shape[1], bool)
    ok[7050] = False
    assert b.correlate(x, ok, tmpl)[7000] == 0


def test_peaks_merge():
    cc = np.zeros(5000)
    cc[[1000, 1100, 4000]] = [0.5, 0.8, 0.6]
    assert list(b.pick_peaks(cc, 0.15)) == [1100, 4000]


def test_threshold_allows_one_per_30_days():
    thr, allowed = b.choose_threshold([0.5, 0.4, 0.3, 0.2], 59)
    assert allowed == 1 and thr > 0.4 and thr < 0.401


def test_detector_has_no_clock():
    for f in (b.correlate, b.energy_score, b.pick_peaks, b.scan_day, b.scan, b.choose_threshold):
        src = inspect.getsource(f)
        assert not any(w in src for w in ("tz_convert", "label_hours", ".hour", "dayofweek", "TZ"))


def test_energy_pattern_direction_and_gap():
    rng = np.random.default_rng(1)
    x = rng.normal(size=(3, 20000))
    x[:, 7000:7026] *= 10       # P
    x[:, 7026:7076] *= 40       # main arrival
    ok = np.ones(20000, bool)
    s = b.energy_score(x, ok)
    assert abs(s.argmax() - 7000) <= 10 and s.max() > 5
    assert b.energy_score(x[:, ::-1], ok).max() < s.max() / 2
    ok[7050] = False
    assert b.energy_score(x, ok)[6990:7010].max() == 0


def test_lone_spike_is_not_a_blast():
    x = np.random.default_rng(1).normal(size=(3, 20000))
    x[:, 7000:7010] *= 300
    assert b.energy_score(x, np.ones(20000, bool)).max() < 2


def test_agreement_matches_real_and_mirrored_events():
    t0 = pd.Timestamp("2025-03-04T16:00:00Z")
    sec = lambda s: t0 + pd.Timedelta(seconds=s)
    tm = pd.DataFrame({"template": ["real", "real", "reversed"], "cc": 0.5,
                       "time_utc": [sec(0), sec(500), sec(1000)]})
    en = pd.DataFrame({"template": ["real", "reversed", "reversed"], "cc": 20.0,
                       "time_utc": [sec(1), sec(500), sec(1000 + b.POST - b.PRE)]})
    assert list(b.both_agree(tm, en).template) == ["real", "reversed"]


def test_permutation_p_value():
    from output_test import perm_p
    r, p = perm_p([1, 2, 3, 4, 5, 6, 7], [1, 2, 3, 4, 5, 6, 7])
    assert np.isclose(r, 1) and np.isclose(p, 2 / 5040)      # only the order and its mirror
    rng = np.random.default_rng(3)
    ps = [perm_p(rng.normal(size=6), rng.normal(size=6))[1] for _ in range(300)]
    assert 0.02 < np.mean(np.array(ps) < 0.05) < 0.09        # unrelated data: about 5% "hits"


def test_quarter_table_uses_local_quarter_and_uptime():
    from output_test import quarter_table
    qs = [str(p) for p in pd.period_range("2024Q1", "2025Q1", freq="Q")]
    comp = pd.DataFrame({"quarter": qs, "shipments_mt": 11.0, "shipments_prior_year_mt": 10.0,
                         "norcross_hours": 100})
    hours = pd.DataFrame({"time_utc": pd.date_range("2024-01-01T05:00Z", "2025-04-01T03:00Z", freq="h")})
    hours["usable"] = np.where(hours.time_utc < "2024-04-01T04:00Z", 0.5, 1.0)
    det = pd.DataFrame({"time_utc": pd.to_datetime(["2024-02-01T16:00Z", "2024-04-01T02:00Z"])})
    t = quarter_table(det, hours, comp)
    assert t.blasts["2024Q1"] == 2                           # 02:00 UTC is still 31 March locally
    assert np.isclose(t.blasts_90d["2024Q1"], 2 / (91 / 2) * 90, rtol=0.01)
    assert np.isclose(t.shipments_yoy["2025Q1"], 10)
