"""Patch ELMFIRE 1.1 so that two per-time-step chores cost O(fire) instead of O(domain).

    python elmfire_stall_check_patch.py path/to/elmfire/build/source

Measured with gprof on a 240-minute fire that burned 258 cells (20,187 time steps, 1.47 million raster cells):

1. Stall check. Every step LEVEL_SET_PROPAGATION compares the whole level-set field with its previous copy
   (`all(abs(PHIP - phi_previous) .lt. 0.001)`) and copies the whole field (`phi_previous = PHIP`).
   These two lines took 64% of the profiled time.
2. WUI resets. Every step five whole rasters are set to zero (`TRANSIENT_DFC_WUI(:,:) = 0.` and four more),
   about 29 MB of memory writes per step.

Why the results are identical. In both cases the patch keeps a bounding box of the cells that were written and
restricts the whole-array statement to that box.

1. PHIP is written only by the Runge-Kutta step, which touches cells of LIST_TAGGED (each recorded in
   EVERTAGGED_IX/IY when tagged), and by eight single-cell assignments. The box only grows and contains every
   cell written since phi_previous was last copied in full, so outside it PHIP equals phi_previous exactly and
   the comparison is true there. The first copy of each case is still a full copy.
2. The five rasters are written only inside CALC_WUI_HEATFLUX (a fixed window around a burning cell) and by six
   single-cell assignments to HRR_TRANSIENT_MAP. They are zero outside the box of cells written since the last
   reset, so zeroing the box leaves them zero everywhere.

3. UNTAG_CELLS_WUI scanned the whole window of a burning cell to learn whether any cell in it is unburned; it now
   stops at the first one.

No formula of the fire physics is changed. Checked by rerunning finished fires and comparing the arrival-time
rasters bit for bit.

Validation (2026-11-17): 48 finished 240-minute fires (24 large Diablo, 14 extreme-wind, 10 small) rerun with
the patched build gave bit-identical arrival rasters. An unpatched rebuild with the same toolchain was
byte-identical to the installed binary.

Tried and rejected: tabulating SQRT and ATAN2 of the cell offset in CALC_WUI_HEATFLUX. With that change 12 of
the 48 validation fires differed in arrival times (same burned cells); without it all 48 match. The likely
reason is that removing the calls let the compiler arrange the remaining floating-point arithmetic of the loop
differently, but this was not investigated. Anything that touches that loop has to be validated the same way.
"""
import re
import sys
from pathlib import Path

source = Path(sys.argv[1])
single_phip = re.compile(r"^(\s*)PHIP\s*\(\s*(\w+)\s*,\s*(\w+)\s*\)\s*=\s*-1(\.0|E0)\s*$")
single_hrr = re.compile(r"^(\s*)HRR_TRANSIENT_MAP\s*\(\s*(\w+)\s*,\s*(\w+)\s*\)\s*=")

BB_INCLUDE = """
! *****************************************************************************
SUBROUTINE BB_INCLUDE(IX, IY)
! *****************************************************************************
! Grows the bounding box of cells whose PHIP may have changed since phi_previous
! was last copied in full (see the stall check in LEVEL_SET_PROPAGATION).
INTEGER, INTENT(IN) :: IX, IY
bb_ix0 = MIN(bb_ix0, IX); bb_ix1 = MAX(bb_ix1, IX)
bb_iy0 = MIN(bb_iy0, IY); bb_iy1 = MAX(bb_iy1, IY)
END SUBROUTINE BB_INCLUDE
""".split("\n")

BB2_INCLUDE = """
! *****************************************************************************
SUBROUTINE BB2_INCLUDE(IX, IY)
! *****************************************************************************
! Grows the bounding box of cells of the transient WUI rasters written since
! their last reset (see the reset at the end of each step in LEVEL_SET_PROPAGATION).
INTEGER, INTENT(IN) :: IX, IY
bb2_ix0 = MIN(bb2_ix0, IX); bb2_ix1 = MAX(bb2_ix1, IX)
bb2_iy0 = MIN(bb2_iy0, IY); bb2_iy1 = MAX(bb2_iy1, IY)
END SUBROUTINE BB2_INCLUDE
""".split("\n")

RESET_LINES = ["TRANSIENT_DFC_WUI(:,:) = 0.", "TRANSIENT_RADIATION_WUI(:,:) = 0.", "HRR_TRANSIENT_MAP(:,:) = 0.",
               "TEST_INTERFACE_WUI(:,:) = .FALSE.", "WTU_SPREAD_WUI(:,:) = .FALSE."]
BOX2 = "(bb2_ix0:bb2_ix1,bb2_iy0:bb2_iy1)"


def patch_level_set(lines):
    out, n = [], dict.fromkeys(("contains", "decl", "reset", "reset2", "fold", "check", "copy", "phip", "hrr", "wui", "untag"), 0)
    i = 0
    while i < len(lines):
        line = lines[i]
        s = line.strip()
        if s == "CONTAINS" and n["contains"] == 0:
            out += ["LOGICAL :: bb_synced = .FALSE.",
                    "INTEGER :: bb_n = 0, bb_ix0 = HUGE(0), bb_ix1 = 0, bb_iy0 = HUGE(0), bb_iy1 = 0",
                    line] + BB_INCLUDE
            n["contains"] += 1
        elif s == "LOGICAL, INTENT(IN) :: IS_VIRTUAL_RUN" and n["decl"] == 0:
            out += [line, "INTEGER :: IBB", "LOGICAL :: BB_STALLED"]
            n["decl"] += 1
        elif s == "phi_previous(:,:) = 2":
            out += [line, "bb_synced = .false."]
            n["reset"] += 1
        elif s == "NUM_EVERTAGGED              = 0":
            out += [line, "      bb_synced = .false."]
            n["reset2"] += 1
        elif s.startswith("! check if propagation has stalled for an early exit"):
            out += ["      if (bb_synced) then",
                    "         do IBB = bb_n + 1, NUM_EVERTAGGED",
                    "            call BB_INCLUDE(INT(EVERTAGGED_IX(IBB)), INT(EVERTAGGED_IY(IBB)))",
                    "         enddo",
                    "         bb_n = NUM_EVERTAGGED",
                    "      endif",
                    line]
            n["fold"] += 1
        elif s == "if (all(abs(PHIP - phi_previous) .lt. 0.001)) then":
            out += ["         if (.not. bb_synced) then",
                    "            BB_STALLED = all(abs(PHIP - phi_previous) .lt. 0.001)",
                    "         else if (bb_ix1 .ge. bb_ix0) then",
                    "            BB_STALLED = all(abs(PHIP(bb_ix0:bb_ix1,bb_iy0:bb_iy1) - phi_previous(bb_ix0:bb_ix1,bb_iy0:bb_iy1)) .lt. 0.001)",
                    "         else",
                    "            BB_STALLED = .true.",
                    "         endif",
                    "         if (BB_STALLED) then"]
            n["check"] += 1
        elif s == "phi_previous = PHIP":
            out += ["      if (.not. bb_synced) then",
                    "         phi_previous = PHIP",
                    "         bb_synced = .true.",
                    "         bb_n = 0",
                    "         bb_ix0 = huge(0); bb_ix1 = 0; bb_iy0 = huge(0); bb_iy1 = 0",
                    "      else if (bb_ix1 .ge. bb_ix0) then",
                    "         phi_previous(bb_ix0:bb_ix1,bb_iy0:bb_iy1) = PHIP(bb_ix0:bb_ix1,bb_iy0:bb_iy1)",
                    "      endif"]
            n["copy"] += 1
        elif s == RESET_LINES[0]:
            if [x.strip() for x in lines[i:i + 5]] != RESET_LINES:
                sys.exit("unexpected WUI reset block")
            pad = line[:len(line) - len(line.lstrip())]
            out.append(pad + "IF (bb2_ix1 .GE. bb2_ix0 .AND. bb2_iy1 .GE. bb2_iy0) THEN")
            for reset in RESET_LINES:
                out.append(pad + "   " + reset.replace("(:,:)", BOX2))
            out += [pad + "ENDIF", pad + "bb2_ix0 = HUGE(0); bb2_ix1 = 0; bb2_iy0 = HUGE(0); bb2_iy1 = 0"]
            n["wui"] += 1
            i += 4
        elif s == "IF (PHIP(IX, IY) .GT. 0.) UNBURNED_IN_BANDTHICKNESS_WUI = .TRUE.":
            # one unburned cell settles the question: leave both loops instead of scanning the rest of the window
            if lines[i + 1].strip() != "ENDDO" or lines[i + 2].strip() != "ENDDO":
                sys.exit("unexpected loop structure in UNTAG_CELLS_WUI")
            pad = line[:len(line) - len(line.lstrip())]
            out += [pad + "IF (PHIP(IX, IY) .GT. 0.) THEN",
                    pad + "   UNBURNED_IN_BANDTHICKNESS_WUI = .TRUE.",
                    pad + "   EXIT",
                    pad + "ENDIF",
                    lines[i + 1],
                    lines[i + 1].replace("ENDDO", "IF (UNBURNED_IN_BANDTHICKNESS_WUI) EXIT")]
            n["untag"] += 1
            i += 1
        else:
            out.append(line)
            m = single_phip.match(line)
            if m:
                out.append(f"{m.group(1)}CALL BB_INCLUDE({m.group(2)},{m.group(3)})")
                n["phip"] += 1
            m = single_hrr.match(line)
            if m:
                out.append(f"{m.group(1)}CALL BB2_INCLUDE({m.group(2)},{m.group(3)})")
                n["hrr"] += 1
        i += 1
    expected = dict(contains=1, decl=1, reset=1, reset2=1, fold=1, check=1, copy=1, phip=8, hrr=3, wui=1, untag=1)
    if n != expected:
        sys.exit(f"elmfire_level_set.f90 does not look like ELMFIRE 1.1: {n} != {expected}")
    return out


def patch_spread_rate(lines):
    out, n = [], dict.fromkeys(("contains", "window", "hrr", "radius", "angle"), 0)
    for line in lines:
        s = line.strip()
        pad = line[:len(line) - len(line.lstrip())]
        if s == "CONTAINS" and n["contains"] == 0:
            out += ["INTEGER :: bb2_ix0 = HUGE(0), bb2_ix1 = 0, bb2_iy0 = HUGE(0), bb2_iy1 = 0", line] + BB2_INCLUDE
            n["contains"] += 1
        elif s == "IYTAGSTOP  = MIN(NY-2, IY_BURNING + BANDTHICKNESS_WUI)":
            out += [line,
                    "bb2_ix0 = MIN(bb2_ix0, IXTAGSTART); bb2_ix1 = MAX(bb2_ix1, IXTAGSTOP)",
                    "bb2_iy0 = MIN(bb2_iy0, IYTAGSTART); bb2_iy1 = MAX(bb2_iy1, IYTAGSTOP)"]
            n["window"] += 1
        else:
            out.append(line)
            m = single_hrr.match(line)
            if m:
                out.append(f"{m.group(1)}CALL BB2_INCLUDE({m.group(2)},{m.group(3)})")
                n["hrr"] += 1
    expected = dict(contains=1, window=1, hrr=3, radius=0, angle=0)
    if n != expected:
        sys.exit(f"elmfire_spread_rate.f90 does not look like ELMFIRE 1.1: {n} != {expected}")
    return out


for name, patch in (("elmfire_level_set.f90", patch_level_set), ("elmfire_spread_rate.f90", patch_spread_rate)):
    path = source / name
    path.write_text("\n".join(patch(path.read_text().split("\n"))))
    print("[OK] patched", path)
