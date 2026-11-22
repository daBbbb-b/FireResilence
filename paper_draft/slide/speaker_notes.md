# Speaker notes (about 2 minutes, Nov 24)

The first section is the one slide; the others are backup figures for questions.

## Hazard, exposure, and egress loss point to different places

About 2 minutes. No motivation: method on data, then results, then next steps.
1. Data and method (30 s): We split Berkeley and Oakland into 111 squares of 1.5 km. In each square we simulated 64 fires with ELMFIRE, using LANDFIRE fuels, Overture buildings and WindNinja terrain winds. A road closes when fire comes within 60 m. Every ten minutes for two hours we measure four egress indicators on the OpenStreetMap network; their average loss is a square's vulnerability V, which we compare with CAL FIRE hazard H and the residents the fire reaches, P.
2. Result 1 (25 s): The three point to different places. H and V correlate at only 0.53, and P is unrelated to both. On the map, blue squares have low hazard but high vulnerability, because their street networks are sparse.
3. Result 2 (15 s): Loss is concentrated: the top fifth of squares holds half of it. The ranking holds with four-hour fires, 45 mph winds and gusts; what changes is how much is lost, not which squares lose it.
4. Result 3 (20 s): In 22 target squares, clearing fuel within 60 m of up to ten key roads per square gives a safe route back to 54% of cut-off residents. Keeping those roads open alone helps only 2%, because fire mostly reaches people at their own junctions.
5. Result 4 (20 s): A second set of 16,384 fires, started where fires have been recorded, driven by 8 historical Diablo wind events and scaled to the 1923–2025 fire record, gives hill ZIP codes 24 times the yearly burn risk of the flats. Yet hill homes paid the same premium per $1,000 of coverage, and FAIR Plan policies grew 4.0-fold in the hills against 2.6-fold in the flats.
6. Next and caveat (10 s): Next, we will model queueing on the arterials leaving the hills and add time-varying winds, scored against the 1991 fire's progression. The fires are unsuppressed and burn 2.5 times the record, so we report a range.

## Backup 1 · Yearly burn chance of each building

4,235 buildings face an annual burn chance above 1 in 200, and 15,502 fall between 1 in 1,000 and 1 in 200; nearly all sit along the ridge from Claremont to Montclair. Values show the unscaled model output prior to matching historical home losses.

## Backup 2 · Modeled risk and FAIR Plan growth by ZIP code

Rank correlation is 0.44 across the 16 ZIP codes with both series. Both years count FAIR Plan residential policies from cainsurancetracker.com (September 30, 2022 and June 30, 2026). Growth is highest in the hills, but some flat ZIP codes such as 94610 also grew tenfold; 94618 grew from a base of 11.

## Backup 3 · Premium against expected yearly wildfire loss

Expected loss equals annual burn probability times average dwelling coverage, treating a burned home as a total loss. The darker bar scales predicted annual burned buildings to match the buildings destroyed in 1923–2025 (factor 0.40; the 456 apartments of 1991 count as their 7 buildings). Contents and living expenses are excluded.

## Backup 4 · Hills against flats

Hill ZIP codes: 94602, 94605, 94611, 94618, 94619, 94704, 94705, 94707, 94708, 94709. Averages are weighted by 2021–2023 homeowners policies.
