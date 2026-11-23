# Speaker notes (about 2 minutes, Nov 24)

The first section is the one slide; the others are backup figures for questions.

## Wildfire Risk, Evacuation Roads & Insurance in Berkeley & Oakland

About 2 minutes. No motivation: method on data, then results, then next steps. Read one number per panel: 0.53, 54% vs 2%, 24x.
1. Method (30 s): We divide Berkeley and Oakland into 111 squares of 1.5 km and simulate 6,276 fires with ELMFIRE, 64 per square. A road closes when fire comes within 60 m, and every ten minutes for two hours we track four egress indicators; their time-averaged loss is the vulnerability V of a square.
2. Left panel (30 s): Hazard and vulnerability correlate only moderately, Spearman 0.53, and the residents the fire reaches are nearly unrelated to both. The top fifth of squares holds half of all loss, and that ranking holds under four-hour fires, 45 mph winds and gusts.
3. Middle panel (25 s): In 22 target squares, on held-out fires, clearing fuel within 60 m of up to ten key roads restores a safe route to 54% of cut-off residents, against 2% for keeping the roads alone open, because fire mostly reaches people at their own junctions.
4. Right panel (25 s): A second set of 16,384 fires under historical Diablo winds, scaled to the fire record, gives hill ZIP codes 24 times the yearly burn chance of the flats. Yet hill homeowners paid about the same premium per $1,000 of coverage, and FAIR Plan policies grew 4.0-fold against 2.6-fold.
5. Next (10 s): Next, queueing on the arterials leaving the hills, and time-varying winds scored against the 1991 Tunnel Fire.

Likely questions:
- Why 6,276 fires and not 111 x 64? 26 squares have fewer than 32 burnable cells, so their ignitions are reused; every square still has 64 fire samples.
- Roads + junctions removes 52% of V, more than fuel clearing. Keeping the end junctions open raises road protection to 18% of cut-off residents, still a third of fuel clearing.
- Why is 30 m clearing so much weaker? The 30 m band sits inside our 60 m closure distance, so part of the gap comes from the rule; we will re-test at 30 and 120 m.
- Is the model accurate? Fires from the 1991 ignition cover 53-67% of its perimeter in eight hours, but the first hour is too slow, so V is a relative screening measure, not an evacuation time. The fires are unsuppressed and burn 2.5 times the record, so insurance losses are reported as a range.

## Backup 1 · Yearly burn chance of each building

4,235 buildings face an annual burn chance above 1 in 200, and 15,502 fall between 1 in 1,000 and 1 in 200; nearly all sit along the ridge from Claremont to Montclair. Values show the unscaled model output prior to matching historical home losses.

## Backup 2 · Modeled risk and FAIR Plan growth by ZIP code

Rank correlation is 0.44 across the 16 ZIP codes with both series. Both years count FAIR Plan residential policies from cainsurancetracker.com (September 30, 2022 and June 30, 2026). Growth is highest in the hills, but some flat ZIP codes such as 94610 also grew tenfold; 94618 grew from a base of 11.

## Backup 3 · Premium against expected yearly wildfire loss

Expected loss equals annual burn probability times average dwelling coverage, treating a burned home as a total loss. The darker bar scales predicted annual burned buildings to match the buildings destroyed in 1923–2025 (factor 0.40; the 456 apartments of 1991 count as their 7 buildings). Contents and living expenses are excluded.

## Backup 4 · Hills against flats

Hill ZIP codes: 94602, 94605, 94611, 94618, 94619, 94704, 94705, 94707, 94708, 94709. Averages are weighted by 2021–2023 homeowners policies.
