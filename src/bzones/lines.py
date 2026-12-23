"""Line loading and redispatch in 2024 and 2030 on a stratified sample of hours, and a fast screening of overloads."""
from __future__ import annotations

import json
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pandas as pd

from . import data as D, market as M, operation as O

# HVDC links assumed in operation in one of the 2030 cases: (name, MW, lon/lat north end, lon/lat south end), approximate places
LINKS = [
    ("Brunsbüttel to Großgartach", 2000, (9.14, 53.90), (9.12, 49.15)),
    ("Wilster to Bergrheinfeld", 2000, (9.37, 53.92), (10.18, 50.00)),
    ("Wolmirstedt to Isar", 2000, (11.63, 52.25), (12.29, 48.61)),
    ("Emden to Osterath", 2000, (7.20, 53.37), (6.62, 51.27)),
    ("Osterath to Philippsburg", 2000, (6.62, 51.27), (8.44, 49.25)),
]


def lp(c, A_ub=None, b_ub=None, A_eq=None, b_eq=None, bounds=None):
    """HiGHS called directly, one thread. scipy 1.15 needs about 20 s per LP of this size after the solution is found, to read the duals of the bounds."""
    import highspy
    import scipy.sparse as sp

    A = sp.csc_matrix(sp.vstack([sp.csr_matrix(m) for m in (A_ub, A_eq) if m is not None]))
    n_ub = 0 if A_ub is None else len(b_ub)
    low = np.r_[np.full(n_ub, -np.inf), np.asarray(b_eq, float)]
    high = np.r_[np.asarray(b_ub if n_ub else [], float), np.asarray(b_eq, float)]
    b = np.array([(-np.inf if u is None else u, np.inf if v is None else v) for u, v in bounds], float)
    m = highspy.HighsLp()
    m.num_row_, m.num_col_ = A.shape
    m.col_cost_, m.col_lower_, m.col_upper_, m.row_lower_, m.row_upper_ = np.asarray(c, float), b[:, 0], b[:, 1], low, high
    m.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    m.a_matrix_.start_, m.a_matrix_.index_, m.a_matrix_.value_ = A.indptr, A.indices, A.data
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.passModel(m)
    h.run()
    if h.getModelStatus() != highspy.HighsModelStatus.kOptimal:
        raise RuntimeError(f"LP failed: {h.modelStatusToString(h.getModelStatus())}")
    q = h.getSolution()
    return SimpleNamespace(x=np.array(q.col_value), fun=h.getInfo().objective_function_value, eqlin=SimpleNamespace(marginals=np.array(q.row_dual)[n_ub:]))


def sample(x: pd.DataFrame, per_stratum: int = 10, seed: int = 0) -> pd.DataFrame:
    """Strata: five classes of wind output by four classes of load minus solar inside each; weight = hours a sampled hour stands for."""
    a = pd.qcut(x.wind, 5, labels=False)
    b = (x.load - x.solar).groupby(a).transform(lambda q: pd.qcut(q, 4, labels=False))
    s = a * 4 + b
    g = np.random.default_rng(seed)
    out = [pd.DataFrame({"stratum": k, "weight": len(i) / per_stratum}, index=g.choice(i, per_stratum, replace=False)) for k, i in x.groupby(s).groups.items()]
    return pd.concat(out).sort_index()


def total(v: pd.Series, s: pd.DataFrame, n: int = 1000, seed: int = 0) -> tuple[float, float, float]:
    """Weighted sum over the year and a 95% interval from drawing hours again inside each stratum."""
    g = np.random.default_rng(seed)
    w = (v * s.weight).to_numpy()
    b = sum(w[i][g.integers(0, len(i), (n, len(i)))].sum(1) for i in (np.where(s.stratum == k)[0] for k in s.stratum.unique()))
    return float(w.sum()), *map(float, np.quantile(b, [0.025, 0.975]))


def fleet_2030(s: D.System, lignite: float, coal: float) -> D.System:
    """Coal scaled to the totals of the 2030 system, every site by the same factor; gas, biomass and hydro stay."""
    f = s.fleet.copy()
    for t, mw in (("lignite", lignite), ("coal", coal)):
        f.loc[f.tech == t, "mw"] *= min(1.0, mw / f.mw[f.tech == t].sum())
    return replace(s, fleet=f)


def link_matrix(s: D.System) -> tuple[np.ndarray, np.ndarray]:
    """Bus x link: -1 where the power is taken, +1 where it is fed in; and the capacities."""
    x, y = s.buses.x.to_numpy(), s.buses.y.to_numpy()
    A = np.zeros((len(x), len(LINKS)))
    for k, (_, _, a, b) in enumerate(LINKS):
        A[D.nearest([a[0]], [a[1]], x, y)[0], k] -= 1
        A[D.nearest([b[0]], [b[1]], x, y)[0], k] += 1
    return A, np.array([q[1] for q in LINKS], float)


def in_50hertz(s: D.System) -> np.ndarray:
    """Branches with both ends in the federal states of the 50Hertz area."""
    from matplotlib.path import Path as P

    g = json.loads((D.RAW / "states_50hertz.geojson").read_text(encoding="utf-8"))
    xy, inside = s.buses[["x", "y"]].to_numpy(), np.zeros(len(s.buses), bool)
    for f in g["features"]:
        c = f["geometry"]["coordinates"]
        for poly in c if f["geometry"]["type"] == "MultiPolygon" else [c]:
            hit = P(np.array(poly[0])[:, :2]).contains_points(xy)
            for hole in poly[1:]:
                hit &= ~P(np.array(hole)[:, :2]).contains_points(xy)
            inside |= hit
    k = pd.Series(inside, index=s.buses.index)
    return (k[s.branches.bus0].to_numpy() & k[s.branches.bus1].to_numpy())


def merit_order(h: M.Hour) -> tuple[np.ndarray, np.ndarray, float]:
    """One-zone market without a solver: groups by cost, renewables cut in the same proportion when there is too much. Equals the LP in cost."""
    need = h.demand.sum() - h.res.sum()
    p = np.zeros(len(h.cap))
    if need <= 0:
        return p, h.res * (-need / h.res.sum()), 0.0
    o = np.argsort(h.cost, kind="stable")
    before = np.r_[0, np.cumsum(h.cap[o])[:-1]]
    p[o] = np.clip(need - before, 0, h.cap[o])
    return p, np.zeros(len(h.demand)), max(need - h.cap.sum(), 0.0)


def hours_2030(base: pd.DataFrame, s: O.System) -> pd.DataFrame:
    x = O.hourly(base, s)
    return x.assign(wind_onshore=base["cf_onshore"] * s.onshore, wind_offshore=base["cf_offshore"] * s.offshore)
