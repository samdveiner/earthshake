# Can one seismometer hear a quarry working?

A proof of concept: using one free public seismometer (N4.Y52A, Lilburn, Georgia), can we detect
blasts like those at Vulcan Materials' Norcross Quarry, 11.5 km away?

**Result: yes for a subset of blasts, but too few to track production.** On a full held-out year,
the detector found 21 events. All 21 fell on weekdays between 10 am and 3 pm. None fell at night,
on a weekend or on a federal holiday.

![2025 detections by local hour and weekday](results/heldout_2025/detections_by_time.png)

| Test (pass marks set in advance) | Needed | Template only, Apr-Jul 2026 | Energy only, Apr-Jul 2026 | **Both agree, all of 2025** |
|---|---|---|---|---|
| New detections | 10 | 13 | 45 | **21** |
| Weekday 8am-6pm rate vs nights, Sundays, holidays | 5x | 2.67x (fail) | 2.57x (fail) | **38x** |
| Weekday daytime count vs time-reversed null | 3x | 1.5x (fail) | 2.89x (fail) | **21x** |

The 2025 comparison counts were zero. They are treated as one, so those ratios are conservative.

## Method
1. Seed: a magnitude 2.3 quarry blast on 29 July 2026 (USGS `se60625866`), 1.1 km from the quarry.
2. Detector A matches the seed's waveform. Detector B looks for its energy pattern: a small first
   arrival, a larger one 1.3 to 3.8 s later, then a fade.
3. Each threshold was set on February and March 2026 only, then frozen in git.
4. Each detector failed alone on April to July 2026. Both agreed on six events, all near midday on
   weekdays. That was seen after the fact, so it was only a lead.
5. The rule "both must agree" was committed before any 2025 data was downloaded, then run once.

The detector never sees the time of day. That is what makes the weekday pattern evidence.

## Limits
- **Which quarry is not proven.** Other quarries are 12 to 18 km from the station. The events are
  consistent with Norcross.
- **Missed blasts are not measured.** 21 a year is a floor, not a count of all blasting.
- **No link to production is claimed.** With 3 to 7 events a quarter, counting noise is roughly 45%,
  so ordinary changes in quarry activity would be invisible. Forecasting company shipments would
  need many quarries and a detector that misses less.
- Zero false alarms in 21 events still allows a true off-pattern share of up to about 13%.

`DECISIONS.md` lists every attempt, including the failures and a bug caught by a unit test.

## Run it
    uv sync
    uv run pytest
    uv run python blasts.py download        # Feb-Jul 2026, 7.5 GB; includes the seed day
    uv run python blasts.py download2025    # about 15 GB
    uv run python blasts.py test2025        # uses the frozen thresholds

`scan` and `report` reproduce the energy-only results.

Data: EarthScope N4 network via AWS Open Data, USGS event catalog, MSHA Mines data set.
