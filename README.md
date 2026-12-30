# Can one seismometer hear a quarry working?

A proof of concept: using one free public seismometer (N4.Y52A, Lilburn, Georgia), can we detect
blasts at Vulcan Materials' Norcross Quarry, 11.5 km away?

**Result: not reliably. Both detectors failed the pass marks set in advance.**

![Detections by local hour and weekday](results/detections_by_time.png)

| April to July 2026, seed blast excluded | Needed | 1. Template match | 2. Energy pattern |
|---|---|---|---|
| New detections | 10 | 13 | 45 |
| Weekday 8am-6pm rate vs nights, Sundays, holidays | 5x | 2.67x (fail) | 2.57x (fail) |
| Weekday daytime count vs time-reversed null | 3x | 1.5x (fail) | 2.89x (fail) |

Real quarries blast in weekday daylight. A detector that also fires at 3 am is picking up something else.

## Method
1. Seed: a magnitude 2.3 quarry blast on 29 July 2026 (USGS `se60625866`), 1.1 km from the quarry.
2. Scan every hour from February to July 2026. The detector never sees the time of day.
3. Set the threshold on February and March only, freeze it in git, then score April to July.
4. Null test: run the same detector time-reversed.

## Why it failed
- Shots at the same quarry do not repeat closely enough for strict template matching.
- The energy detector accepts smooth bursts of local noise as well as blasts.
- Some detections show a longer gap between arrivals than the seed, which suggests other quarries.

## A lead, not a result
Six events were flagged by both detectors. All six fall on weekdays between 10:59 am and 12:41 pm.
Scored daytime is only 29% of usable hours. This was noticed after seeing the data, so it needs a
test on months not yet examined.

## Limits
- One station cannot prove which quarry a blast came from. Other quarries are 12 to 18 km from it.
- No comparison with production was made, because the detector did not pass.
- Attempt 2 was designed after seeing some April to July output. `DECISIONS.md` has details,
  including a bug found and fixed before scoring.

## Run it
    uv sync
    uv run pytest
    uv run python blasts.py download    # 7.5 GB transferred, 3.8 GB kept
    uv run python blasts.py scan        # uses the threshold in frozen.json
    uv run python blasts.py report

Data: EarthScope N4 network via AWS Open Data, USGS event catalog, MSHA Mines data set.
