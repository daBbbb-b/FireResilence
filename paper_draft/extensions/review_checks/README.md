# Review checks

Scripts written by an external code review (2026-11-21, snapshot 454c8f8), kept as run. They hard-code the boxA
paths of that review (`R=/home/suwen02/boxa/runs/c263h-paper/20261118T010744Z-2948fff`, review dir `E=...`).

- `review03_prefix_check.py` then `review03_prefix_full.py`: exit-prefix sensitivity. In the main analysis an exit
  link (the part of an OSM road between the last node inside a square and the square boundary) closes when fire comes
  within 60 m of any part of the original road, also beyond the boundary. These scripts rebuild the 60 m contact set
  of each exit link from its own geometry and recompute the four indicators for all 7,104 weighted reference fires.
  `review03_prefix_full.py` reuses the 8 squares done by the first script. Output per square:
  `paper_draft/urban_results/exit_prefix_sensitivity.csv` (`V_stored` = main analysis, `V_prefix_only` = exit links
  closed on their own geometry). The notebook reads it in section 14 (closure distance).
