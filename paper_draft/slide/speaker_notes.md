# Speaker notes (1 minute, Nov 24)

The first section is the one slide; the others are backup figures for questions.

## Hazard maps miss where people get trapped, and premiums do not rise with fire risk

One presenter, 1 minute (about 160 words), then 1.5 minutes of questions to any team member. The script tells the audience how to read each figure and what to look at, rather than reading the numbers aloud; the numbers are on the slide.

1. Method, top line (12 s): We split Berkeley and Oakland into 111 squares, burned 64 ELMFIRE fires in each, and closed a road once fire came within 60 m. V is how much evacuation access the roads lose over two hours.
2. Map, left (14 s): On the map, colour crosses official hazard with V, and dots mark squares where many people are exposed. The blue squares matter: low hazard, high loss, because they have few exits. A hazard map cannot see that.
3. Bar chart, top right (15 s): In the bars, left is loss removed, right is trapped residents who get a route back. Protecting roads and junctions removes as much loss as clearing fuel, but frees far fewer people: fire traps them at their own junctions.
4. Insurance bars, bottom right (14 s): In the insurance bars, orange is hills, blue is flats. Hill buildings burn 24 times as often, yet pay the same per thousand dollars of cover, and their owners are moving to the FAIR Plan faster.
5. Next steps, bottom (5 s): Next: traffic queues on the hill exits, and a test against the 1991 fire.

Likely questions:
- Why 6,276 fires and not 111 x 64? 26 squares have fewer than 32 burnable cells, so their ignitions are reused; every square still has 64 fire samples.
- Roads + junctions removes 52% of V, more than fuel clearing. Keeping the end junctions open raises road protection to 18% of cut-off residents, still a third of fuel clearing.
- Why is 30 m clearing so much weaker? The 30 m band sits inside our 60 m closure distance, so part of the gap comes from the rule; we will re-test at 30 and 120 m.
- Is the model accurate? Fires from the 1991 ignition cover 53-67% of its perimeter in eight hours, but the first hour is too slow, so V is a relative screening measure, not an evacuation time. The fires are unsuppressed and burn 2.5 times the record, so insurance losses are reported as a range.
- Code: where does V come from? In the notebook cell that builds `scores` (`notebook_source.py` lines 169-171), `curves` averages each indicator over a square's fires at each minute, and `np.trapezoid(...) / 120` takes the area under that curve; line 192 sets `scores["V"] = 1 - scores[METRICS].mean(axis=1)`.
- Code: how are the eight classes made? Lines 193-200: a square is high on H, P or V if it is at or above the mean across squares (`thresholds = scores[AXES3].mean()`); the class code is 4*H + 2*P + 1*V.
- Code: how does a number reach the paper? `fact(key, value, source)` (line 94) records every quoted number; the notebook writes them to `paper/facts.tex`, and the paper only prints `\fact{key}`, so rerunning the notebook reproduces the paper.

## Backup 1 · Yearly burn chance of each building

4,235 buildings face an annual burn chance above 1 in 200, and 15,502 fall between 1 in 1,000 and 1 in 200; nearly all sit along the ridge from Claremont to Montclair. Values show the unscaled model output prior to matching historical home losses.

## Backup 2 · Modeled risk and FAIR Plan growth by ZIP code

Rank correlation is 0.44 across the 16 ZIP codes with both series. Both years count FAIR Plan residential policies from cainsurancetracker.com (September 30, 2022 and June 30, 2026). Growth is highest in the hills, but some flat ZIP codes such as 94610 also grew tenfold; 94618 grew from a base of 11.

## Backup 3 · Premium against expected yearly wildfire loss

Expected loss equals annual burn probability times average dwelling coverage, treating a burned home as a total loss. The darker bar scales predicted annual burned buildings to match the buildings destroyed in 1923–2025 (factor 0.40; the 456 apartments of 1991 count as their 7 buildings). Contents and living expenses are excluded.

## Backup 4 · Hills against flats

Hill ZIP codes: 94602, 94605, 94611, 94618, 94619, 94704, 94705, 94707, 94708, 94709. Averages are weighted by 2021–2023 homeowners policies.
