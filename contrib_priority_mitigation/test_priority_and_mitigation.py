import numpy as np
import pandas as pd
import pytest

from priority_and_mitigation import (
    FIRES, HERE, averted, groups_and_stability, mitigation_effect, priority_group, risk_class,
)

fires = pd.read_csv(FIRES)
squares = pd.read_csv(HERE / "fire_results" / "squares.csv")
heldout = pd.read_csv(HERE / "fire_results" / "mitigation_heldout.csv")
targets = pd.read_csv(HERE / "fire_results" / "targets.csv")


def test_group_rule():
    risk = risk_class(np.array([0.10, 0.10, 0.03, 0.03, 0.0]))
    many = np.array([True, False, True, False, True])
    assert priority_group(risk, many).tolist() == [1, 2, 2, 3, 4]


@pytest.mark.parametrize("engine,counts,stable", [
    ("elmfire", [1, 31, 25, 54], True),
    ("simple_fire", [5, 54, 20, 32], True),
])
def test_group_counts_and_stability(engine, counts, stable):
    res = groups_and_stability(fires[fires.engine == engine], squares)
    assert res["per_group"].squares.tolist() == counts
    assert res["group"].tolist() == squares[f"{engine}_group"].tolist()
    assert (res["agreement_p10"] >= 0.80 and res["share_squares_hold_80"] >= 0.80) is stable


def test_risk_and_population_run_opposite_ways():
    high_risk = squares[squares.elmfire_risk_class == 2]
    assert len(high_risk) == 15
    assert (high_risk.population < squares.population.median()).sum() == 14


@pytest.mark.parametrize("option,point", [("A", 6.16), ("A-random", 4.68), ("B60", 5.43), ("B30", 0.27)])
def test_mitigation_effects_all_targets(option, point):
    assert mitigation_effect(heldout, option)[0] == pytest.approx(point, abs=0.01)


def test_chosen_roads_beat_random_in_populous_squares():
    sub = heldout[heldout.grid_id.isin(targets[targets.in_T2_most_affected].grid_id)]
    chosen, random = mitigation_effect(sub, "A"), mitigation_effect(sub, "A-random")
    assert chosen[1] > random[2]


def test_residents_averted():
    pop = targets.set_index("grid_id").population
    assert averted(heldout, "A", pop) == pytest.approx(2014, abs=1)
