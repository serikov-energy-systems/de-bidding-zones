import numpy as np
import pandas as pd
import pytest

from bzones import lines as X, market as M, network as N
from test_network_market import hour, triangle


def random_hour(seed, n=12):
    g = np.random.default_rng(seed)
    return M.Hour(demand=g.uniform(0, 100, 3), res=g.uniform(0, 120, 3) * (seed % 2 * 2), cap=g.uniform(5, 40, n), cost=g.uniform(10, 200, n), gbus=g.integers(0, 3, n))


@pytest.mark.parametrize("seed", range(6))
def test_merit_order_costs_as_much_as_the_lp(seed):
    h = random_hour(seed)
    p, cur, uns = X.merit_order(h)
    m = M.clear_zonal(h, np.zeros(3, int))
    assert h.cost @ p == pytest.approx(m["cost"], abs=1e-6)
    assert cur.sum() == pytest.approx(m["cur"].sum(), abs=1e-6) and uns == pytest.approx(m["uns"], abs=1e-6)
    assert M.injection(h, p, cur, np.full(3, uns / 3)).sum() == pytest.approx(0, abs=1e-9)


def test_direct_solver_equals_scipy(monkeypatch):
    buses, br = triangle()
    P, zero = N.ptdf(buses, br), np.zeros(3)
    h, start = hour(demand=(0, 0, 180)), np.array([180.0, 0, 0])
    a = M.redispatch(h, P, np.full(3, 100.0), start, zero, zero, 60.0), M.clear_zonal(h, np.zeros(3, int))
    monkeypatch.setattr(M, "_lp", X.lp)
    b = M.redispatch(h, P, np.full(3, 100.0), start, zero, zero, 60.0), M.clear_zonal(h, np.zeros(3, int))
    assert a[0]["cost"] == pytest.approx(b[0]["cost"]) and a[0]["up_mwh"] == pytest.approx(b[0]["up_mwh"])
    assert a[1]["price"] == pytest.approx(b[1]["price"])


def test_a_link_replaces_redispatch():
    buses, br = triangle()
    P, zero = N.ptdf(buses, br), np.zeros(3)
    h, start, limit = hour(demand=(0, 0, 180)), np.array([180.0, 0, 0]), np.full(3, 100.0)
    without = M.redispatch(h, P, limit, start, zero, zero, 60.0)
    link = np.array([[-1.0], [0.0], [1.0]]), np.array([80.0])        # from a to c, beside the overloaded line
    with_link = M.redispatch(h, P, limit, start, zero, zero, 60.0, links=link)
    assert without["up_mwh"] > 1 and with_link["up_mwh"] == pytest.approx(0, abs=1e-6)
    assert 0 < with_link["hvdc_mw"][0] <= 80 and np.abs(with_link["flow_after"]).max() <= 100 + 1e-6
    C = N.incidence(buses, br)
    np.testing.assert_allclose(C.T @ with_link["flow_after"], with_link["injection_after"], atol=1e-9)


def test_sample_covers_all_strata_and_weights_to_the_year():
    g = np.random.default_rng(0)
    x = pd.DataFrame({"wind": g.gamma(2, 8000, 8784), "solar": g.uniform(0, 40000, 8784), "load": g.uniform(35000, 75000, 8784)}, index=pd.date_range("2024", periods=8784, freq="h"))
    s = X.sample(x)
    assert s.stratum.nunique() == 20 and len(s) == 200 and s.index.is_unique
    assert s.weight.sum() == pytest.approx(8784)
    v, low, high = X.total(x.load.loc[s.index], s)
    assert low < v < high and v == pytest.approx(x.load.sum(), rel=0.05)
