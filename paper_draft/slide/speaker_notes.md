# Speaker notes (about 2 minutes, Nov 24)

The first section is the one slide; the others are backup figures for questions.

## Hazard, exposure, and egress loss point to different places

About 2 minutes. Motivation in one sentence, then data, method and results only.
1. Motivation (10 s): Hazard maps show where wildfire burns, not whether residents can still drive out, or whether insurance prices that risk.
2. Data and method (30 s): We split Berkeley and Oakland into 111 squares of 1.5 km. ELMFIRE simulates 6,276 fires on LANDFIRE fuels, Overture buildings and WindNinja winds. A road closes when fire comes within 60 m, and every ten minutes for two hours we compute four egress indicators on the OpenStreetMap network. Their average loss is vulnerability V, which we compare with CAL FIRE hazard H and residents reached P.
3. Results (40 s): The three point to different places: H and V correlate at only 0.53, and P is unrelated to both. The top fifth of squares holds half of all loss. In 22 target squares, clearing fuel 60 m along up to ten corridors per square removes half of V; keeping the roads open alone removes 17%.
4. Insurance (35 s): A second set of 16,384 fires, started where fires have been recorded, driven by 8 historical Diablo wind events and scaled to the 1923–2025 fire record, gives every building a yearly burn chance. Against Department of Insurance data by ZIP code: hill ZIP codes carry 24 times the risk of the flats but paid the same per $1,000 of coverage; wildfire alone is 17 to 43% of the hill premium; FAIR Plan policies grew 4.0 times in the hills and 2.6 times in the flats.
5. Caveat (5 s): Airport winds understate ridge winds, and without firefighting the model burns 2.5 times the record, so we report a range.

## Backup 1 · Yearly burn chance of each building

4,235 buildings face an annual burn chance above 1 in 200, and 15,502 fall between 1 in 1,000 and 1 in 200; nearly all sit along the ridge from Claremont to Montclair. Values show the unscaled model output prior to matching historical home losses.

## Backup 2 · Modeled risk and FAIR Plan growth by ZIP code

Rank correlation is 0.44 across the 16 ZIP codes with both series. Both years count FAIR Plan residential policies from cainsurancetracker.com (September 30, 2022 and June 30, 2026). Growth is highest in the hills, but some flat ZIP codes such as 94610 also grew tenfold; 94618 grew from a base of 11.

## Backup 3 · Premium against expected yearly wildfire loss

Expected loss equals annual burn probability times average dwelling coverage, treating a burned home as a total loss. The darker bar scales predicted annual burned buildings to match the buildings destroyed in 1923–2025 (factor 0.40; the 456 apartments of 1991 count as their 7 buildings). Contents and living expenses are excluded.

## Backup 4 · Hills against flats

Hill ZIP codes: 94602, 94605, 94611, 94618, 94619, 94704, 94705, 94707, 94708, 94709. Averages are weighted by 2021–2023 homeowners policies.
