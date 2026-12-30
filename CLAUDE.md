# EarthShake: proof of concept

Question: can one free seismometer (N4.Y52A) detect blasts at Vulcan's Norcross Quarry
(MSHA 0900070), and do blast counts move with activity there?

## Rules
- An honest negative result is fine. Never invent or fill in data. Synthetic signals only in tests, labeled.
- Pass marks (Apr-Jul 2026, seed excluded): >= 10 new detections; weekday 8-18 local rate >= 5x the rate
  at nights (20-06), Sundays and federal holidays; >= 3x as many weekday daytime detections as the
  time-reversed template. Zero counts as one in ratios. Do not loosen these.
- Threshold is set once on Feb-Mar 2026 and stored in `frozen.json`. Never retune on scored months.
- The detector must never use time of day or day of week.
- If template matching fails: one documented STA/LTA attempt, then report.
- Report download failures. Do not switch sources silently.
- Rates are per usable hour. Local time is America/New_York; data is UTC.
- Ask before any single download step over 20 GB. Never commit credentials or `data/`.

## Traps
- Blasts are not shipments. Amplitude is not tonnage.
- Other quarries sit at similar distances (Grayson 11.8 km, Lithonia 12.9 km), so say
  "consistent with Norcross", not "proven".
- Blasts against MSHA hours was not pursued: 3 to 7 events a quarter is too few (see `DECISIONS.md`).
