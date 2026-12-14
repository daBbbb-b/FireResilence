from pathlib import Path

import pandas as pd
import pytest

import ignition_count_stability as s

CSV = Path(__file__).resolve().parent / "fire_results" / "fires_120min.csv"
BOOT = 1000


@pytest.fixture(scope="module")
def fires():
    return pd.read_csv(CSV)


@pytest.fixture(scope="module")
def table(fires):
    rows = {}
    for engine, g in fires.groupby("engine"):
        for k in (8, 10, 16, 32):
            rows[(engine, k)] = s.stability_at_k(g, k, BOOT, seed=7)
    return rows


def test_data_is_complete(fires):
    assert set(fires.engine) == {"simple_fire", "elmfire"}
    for _, g in fires.groupby("engine"):
        assert g.grid_id.nunique() == 111
        assert len(g) == 6276
        assert g.ignition_rank.between(1, 32).all()
        assert set(g.wind) == {"diablo", "onshore"}
        assert g.loss_frac.between(0, 1).all()
        # every ignition has results under both winds
        assert (g.groupby(["grid_id", "ignition_rank"]).size() == 2).all()


def test_same_seed_same_result(fires):
    g = fires[fires.engine == "simple_fire"]
    assert s.stability_at_k(g, 8, 200, seed=3) == s.stability_at_k(g, 8, 200, seed=3)


@pytest.mark.parametrize("engine,k,expected", [
    ("simple_fire", 8, 0.918), ("simple_fire", 10, 0.933), ("simple_fire", 16, 0.965), ("simple_fire", 32, 0.985),
    ("elmfire", 8, 0.840), ("elmfire", 16, 0.920), ("elmfire", 32, 0.957),
])
def test_overall_order_values(table, engine, k, expected):
    assert table[(engine, k)]["spearman_p10"] == pytest.approx(expected, abs=0.01)


@pytest.mark.parametrize("engine", ["simple_fire", "elmfire"])
def test_more_ignitions_never_hurt_overall_order(table, engine):
    values = [table[(engine, k)]["spearman_p10"] for k in (8, 10, 16, 32)]
    assert values == sorted(values)


def test_overall_order_threshold_crossing(table):
    bar = s.SPEARMAN_BAR
    assert table[("simple_fire", 8)]["spearman_p10"] >= bar
    assert table[("elmfire", 10)]["spearman_p10"] < bar <= table[("elmfire", 16)]["spearman_p10"]


def test_top_list_stability_claims(table):
    bar = s.JACCARD_BAR
    assert table[("simple_fire", 10)]["jaccard_p10"] < bar        # V2's 10 per square is not enough
    assert table[("simple_fire", 16)]["jaccard_p10"] >= bar       # enough from 16
    assert table[("simple_fire", 32)]["jaccard_p10"] >= bar
    assert table[("elmfire", 32)]["jaccard_p10"] < bar            # ELMFIRE is still not enough at 32
