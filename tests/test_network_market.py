"""Automated model tests on a toy network: power flow physics, market clearing, flow-based domain, redispatch."""
import numpy as np
import pandas as pd
import pytest

from bzones import market as M, network as N


def triangle():
    buses = pd.DataFrame({"x": [0, 1, 0.5], "y": [1, 1, 0]}, index=["a", "b", "c"])
    br = pd.DataFrame({"bus0": ["a", "b", "a"], "bus1": ["b", "c", "c"], "b": [1.0, 1.0, 1.0],
                       "fmax": [100.0, 100.0, 100.0]})
    return buses, br


def test_ptdf_matches_dc_power_flow():
    buses, br = triangle()
    P = N.ptdf(buses, br)
    inj = np.array([0.0, 90.0, -90.0])
    f = P @ inj
    # equal reactances: 2/3 of the power takes the direct path b-c, 1/3 goes b-a-c
    assert f[1] == pytest.approx(60.0)
    assert f[0] == pytest.approx(-30.0)
    assert f[2] == pytest.approx(30.0)          # a -> c


def test_flows_conserve_power_at_each_bus():
    buses, br = triangle()
    P = N.ptdf(buses, br)
    rng = np.random.default_rng(1)
    inj = rng.normal(size=3)
    inj -= inj.mean()
    C = N.incidence(buses, br)
    assert np.allclose(C.T @ (P @ inj), inj)


def test_zonal_ptdf_is_gsk_weighted_nodal():
    buses, br = triangle()
    P = N.ptdf(buses, br)
    zone = np.array([0, 0, 1])
    Pz = N.zonal_ptdf(P, zone, np.array([1.0, 3.0, 1.0]))
    assert np.allclose(Pz[:, 0], 0.25 * P[:, 0] + 0.75 * P[:, 1])


def hour(demand=(0, 0, 150), res=(0, 0, 0), cost=(20, 50, 100), cap=(200, 200, 200)):
    return M.Hour(demand=np.array(demand, float), res=np.array(res, float), cap=np.array(cap, float),
                  cost=np.array(cost, float), gbus=np.array([0, 1, 2]))


def test_one_zone_price_is_marginal_cost():
    r = M.clear_zonal(hour(), np.zeros(3, dtype=int))
    assert r["price"][0] == pytest.approx(20.0)
    assert r["p"][0] == pytest.approx(150.0)


def test_two_zones_split_prices_when_constrained():
    r = M.clear_zonal(hour(), np.array([0, 0, 1]), np_bounds=(-50.0, 50.0))
    assert r["np_north"] == pytest.approx(50.0)
    assert r["price"][0] == pytest.approx(20.0) and r["price"][1] == pytest.approx(100.0)


def test_fb_bounds_respect_min_ram():
    Pz = np.array([[0.5, 0.0], [0.1, 0.0]])
    fref = np.array([90.0, 0.0])
    limit = np.array([100.0, 100.0])
    (lo, hi), n = M.fb_bounds(Pz, fref, limit, min_ram=0.7)
    assert n == 2
    assert hi == pytest.approx(70.0 / 0.5)       # RAM floored at 70 MW, not 10 MW
    assert lo == pytest.approx(-190.0 / 0.5)


def test_redispatch_removes_overload_at_least_cost():
    buses, br = triangle()
    P = N.ptdf(buses, br)
    h = hour()
    mkt = M.clear_zonal(h, np.zeros(3, dtype=int))
    limit = np.array([100.0, 60.0, 100.0])
    rd = M.redispatch(h, P, limit, mkt["p"], mkt["cur"], np.zeros(3), res_comp=60.0)
    assert rd["overload_left_mw"] == pytest.approx(0.0, abs=1e-6)
    assert np.all(np.abs(rd["flow_after"]) <= limit + 1e-6)
    assert rd["up_mwh"] == pytest.approx(rd["down_mwh"])
    nd = M.nodal(h, P, limit, np.arange(3))
    assert mkt["cost"] + rd["cost"] == pytest.approx(nd["cost"], rel=1e-6)   # perfect redispatch = nodal optimum
