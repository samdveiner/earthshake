# Can one seismometer hear a quarry working?

A proof of concept: using one free public seismometer (N4.Y52A, Lilburn, Georgia), can we detect
blasts like those at Vulcan Materials' Norcross Quarry, 11.5 km away?

**Result: yes for a subset of blasts. Their count tracks hours worked at the quarry, but not
Vulcan's company-wide shipments, so this is not a trading signal.** On a full held-out year, the
detector found 21 events. All 21 fell on weekdays between 10 am and 3 pm.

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

## Does it track output?
Blast counts for 11 quarters (2024 Q1 to 2026 Q3, 81 events, all in weekday daytime) against two
measures. The tests were committed before the series were joined. Four tests, so the bar is p < 0.0125.

![Blasts against Vulcan shipments and quarry hours](results/blasts_vs_output.png)

| Test | Quarters | Correlation | 95% interval | p |
|---|---|---|---|---|
| **Main: yearly change in blasts vs Vulcan shipments** | 7 | -0.03 | -0.76 to 0.74 | 0.96 |
| Yearly change vs Norcross hours worked | 7 | 0.74 | -0.03 to 0.96 | 0.057 |
| Level vs Vulcan shipments | 11 | 0.29 | -0.38 to 0.76 | 0.38 |
| Level vs Norcross hours worked | 11 | **0.80** | 0.39 to 0.95 | **0.004** |

Only the last one clears the bar. Checks run afterwards point the same way: 0.80 from 2025 on
(p = 0.035) and 0.65 on quarter-to-quarter changes (p = 0.044).

**Why this is not alpha.** Norcross is one of more than 100 active Vulcan stone sites, and its
activity did not move with the company's. In 2025 its hours fell 13 to 22% while company shipments
ranged from -1% to +12%. A tradeable signal would need many quarries, and would have to beat analyst
forecasts, which was not tested. No stock returns were examined.

## Limits
- **Which quarry is not proven.** Other quarries are 12 to 18 km from the station. The events are
  consistent with Norcross.
- **Missed blasts are not measured.** 21 a year is a floor, not a count of all blasting.
- **The quarry link rests on 11 quarters**, and neighboring quarters are not independent, so its
  p-value is flattering. The intervals are wide. It needs a second quarry to be convincing.
- Zero false alarms in 21 events still allows a true off-pattern share of up to about 13%.

`DECISIONS.md` lists every attempt, including the failures and a bug caught by a unit test.

## Run it
    uv sync
    uv run pytest
    uv run python blasts.py download        # Feb-Jul 2026, 7.5 GB; includes the seed day
    uv run python blasts.py download2025    # about 15 GB
    uv run python blasts.py test2025        # uses the frozen thresholds

    uv run python blasts.py download_more   # about 19 GB, 2024 and the rest of 2026
    uv run python output_test.py            # blasts against shipments and hours

`scan` and `report` reproduce the energy-only results.

Data: EarthScope N4 network via AWS Open Data, USGS event catalog, MSHA Mines and
quarterly employment data sets, Vulcan Materials earnings releases.
