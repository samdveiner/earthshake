# Decisions

**Attempts so far: 2 detectors, 1 frequency band (2-8 Hz), 1 station.**

## Attempt 1: template matching. FAILED (30 Dec 2026)
Seed blast correlated against every hour. Threshold 0.383, frozen on Feb-Mar.
Apr-Jul: 13 new detections (pass), weekday-daytime rate 2.67x off-hours (needed 5x),
1.5x the reversed template in daytime (needed 3x).

## Attempt 2: energy pattern (STA/LTA plus P and S). The one allowed fallback
Settings written and committed before running it on any data. For a candidate P time t:
- noise = mean 3-component power from t-20.3 s to t-0.3 s
- **score** = P amplitude (t to t+1.2 s) / noise amplitude
- main arrival (t+1.3 to t+3.8 s) must be at least 1.5x the P amplitude.
  1.3 s is the seed's catalog S-minus-P time; its strongest shaking is 1.3-3.8 s after P
- main arrival must be at least 3x the amplitude at t+6 to t+10 s, so it dies away
- the seed measures roughly 3x and 12x on those two checks, so both cuts are loose
- null: the same detector on time-reversed data
- threshold: lowest score with at most one reversed detection per 30 days in Feb-Mar

**Bug fixed before any Apr-Jul scan.** The first version let the P window catch only the front
edge of a lone spike and call it P (a synthetic spike scored 68). A unit test failed on this, but
calibration had already run by mistake, giving a threshold of 17.77 and 9 real detections in
Feb-Mar. That threshold was discarded. The score now uses the weaker half of the P window
(0-0.6 s and 0.6-1.2 s), and the threshold was set again on Feb-Mar.

**Disclosures**
- Before designing this I had seen attempt 1's Apr-Jul times and ten waveforms. Those showed
  that daytime events share an energy pattern but not exact wiggles. So Apr-Jul is no longer
  untouched for attempt 2. The clean confirmation is unseen data (2024-25, Part 2).
- Blasts start sharply and fade slowly, so reversed data is an easier null here than in
  attempt 1. The day versus off-hours test is the one that matters.
- Pass marks are unchanged.

**Result: FAILED (30 Dec 2026).** Threshold 9.256. Apr-Jul: 45 new detections (pass), daytime rate
2.57x off-hours (needed 5x), 2.89x the reversed data in daytime (needed 3x). No further tuning on
these months.

## Lead found after the fact
Both detectors agree within 10 s on six Apr-Jul events, all on weekdays from 10:59 to 12:41 local.
This is a third variant and was seen after scoring, so it does not count as a pass. A fair test
applies the same two frozen thresholds, unchanged, to months not yet examined.

## Held-out test on 2025. Rule written before any 2025 data was downloaded
- An event counts only if both detectors flag it within 10 s. Both thresholds stay as frozen
  (template 0.383, energy 9.256). Nothing is recalibrated.
- Period: all of 2025, every hour, same station, same band.
- Same three pass marks: 10 events, 5x day versus off-hours rate, 3x the reversed null in
  weekday daytime. A zero count is treated as one in ratios.
- The reversed null uses the same agreement rule.
- Run once. If any mark fails, the project ends as a negative result.

**Result: PASSED (30 Dec 2026), single run, 365 of 365 days.** 21 events, all in weekday daytime.
Zero in 4,532 off-hours, zero in the 1,728 unscored hours, zero from reversed data. Rate ratio 38x
and null ratio 21x, both with zeros counted as one.

Noticed afterwards, not part of the test: 17 of 21 fall within 4 minutes of an hour or half hour
(27% expected by chance), as scheduled shots would. USGS lists no events of any type within 100 km
of the station in 2025.

## Not pursued: blasts against MSHA hours
2025 gave 4, 7, 7 and 3 events per quarter. At about 5 per quarter, counting noise alone is roughly
+/-45%, so normal changes in quarry activity would be invisible.

## Blasts against company output. Tests written before collecting either series
- Quarters: 2024 Q1 to 2026 Q3 (11). Blasts = events both frozen detectors flag, including the
  seed, scaled to blasts per 90 fully usable days.
- Company output: Vulcan's total aggregates shipments (million tons) as first reported in each
  quarter's earnings release. Quarry output: MSHA employee hours at Norcross (mine 0900070).
- **Primary test:** Pearson correlation of year-over-year change in blasts (count difference) with
  year-over-year % change in shipments, 2025 Q1 to 2026 Q3 (7 pairs). Year-over-year removes season.
- Secondary: the same against quarry hours; and raw levels for both (11 pairs), which season can fake.
- p-values: permutation, two-sided. Four tests, so the bar for calling any one real is p < 0.0125.
- No lags, windows or alternative counts will be tried afterwards.
- Known in advance: with 7 pairs only |r| above about 0.75 reaches even p < 0.05, and Norcross is
  one of 100-plus active Vulcan stone sites. A null here is weak evidence of no link, not proof.
- Source change: SEC's site refuses automated downloads without a contact email, so shipments come
  from Vulcan's own copies of the same releases and search results quoting them. Q4 2024 and Q4 2025
  were read directly from Vulcan's PDFs; the four quarters of each year add up to its annual total.
- Hours are the sum of pit, plant and office hours, set before blast counts for 2024 and 2026 existed.

**Result (30 Dec 2026), single run.** 81 events, 81 in weekday daytime, 0 reversed.
Primary: r = -0.03, p = 0.96. **No link to Vulcan's shipments.** Secondary: hours change r = 0.74,
p = 0.057; shipments level r = 0.29, p = 0.38; hours level r = 0.80, p = 0.0036 (clears 0.0125).

Checks chosen after seeing this, because blasts and hours both dropped after 2024: 2025 on only
r = 0.80, p = 0.035 (n = 7); quarter-to-quarter changes r = 0.65, p = 0.044 (n = 10). The station's
instrument record shows no change since 2021. Lag-1 autocorrelation is 0.36 for blasts and 0.80 for
hours, so the headline p-value is optimistic.

**Correction:** the earlier note "Not pursued: blasts against MSHA hours" said normal changes would be
invisible. That was too pessimistic. Norcross activity moved by up to 22%, not a few percent.
