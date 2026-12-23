"""Hourly market clearing (one zone, two zones flow-based or NTC, nodal benchmark) and cost-based redispatch.

All problems are linear programs solved with HiGHS (scipy.optimize.linprog). Germany is modelled as an island:
no imports or exports, so absolute prices differ from the coupled market; the comparison between configurations is
the point. Line limits use an operational share of the thermal rating (N-1 proxy).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

VOLL = 3000.0          # unserved energy
EPS_CURT = 0.1         # market curtailment of renewables (EUR/MWh)
OVERLOAD_PEN = 10000.0  # unresolved overload in redispatch (EUR/MWh)


@dataclass
class Hour:
    demand: np.ndarray       # MW per bus
    res: np.ndarray          # available renewable MW per bus
    cap: np.ndarray          # available MW per dispatchable group
    cost: np.ndarray         # EUR/MWh per group
    gbus: np.ndarray         # bus index per group


def _lp(c, A_ub=None, b_ub=None, A_eq=None, b_eq=None, bounds=None):
    r = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    if r.status != 0:
        raise RuntimeError(f"LP failed: {r.message}")
    return r


def bus_matrix(gbus: np.ndarray, nbus: int) -> sp.csr_matrix:
    return sp.csr_matrix((np.ones(len(gbus)), (gbus, np.arange(len(gbus)))), shape=(nbus, len(gbus)))


def injection(h: Hour, p: np.ndarray, cur: np.ndarray, uns: np.ndarray) -> np.ndarray:
    nb = len(h.demand)
    return np.bincount(h.gbus, weights=p, minlength=nb) + h.res - cur - h.demand + uns


def clear_zonal(h: Hour, zone: np.ndarray, np_bounds: tuple[float, float] | None = None) -> dict:
    """Zonal market. One zone if zone is all zeros. For two zones the net position of zone 0 (north) is bounded by
    np_bounds (from flow-based constraints or an NTC). Returns dispatch, zonal prices and the net position."""
    nz = int(zone.max()) + 1
    G, B = len(h.cap), len(h.demand)
    gz = zone[h.gbus]
    nvar = G + B + nz + (1 if nz == 2 else 0)
    c = np.r_[h.cost, np.full(B, EPS_CURT), np.full(nz, VOLL), np.zeros(1 if nz == 2 else 0)]
    rows, cols, vals = [], [], []
    for z in range(nz):
        for g in np.where(gz == z)[0]:
            rows.append(z); cols.append(g); vals.append(1.0)
        for b in np.where(zone == z)[0]:
            rows.append(z); cols.append(G + b); vals.append(-1.0)
        rows.append(z); cols.append(G + B + z); vals.append(1.0)
        if nz == 2:
            rows.append(z); cols.append(nvar - 1); vals.append(-1.0 if z == 0 else 1.0)
    A_eq = sp.csr_matrix((vals, (rows, cols)), shape=(nz, nvar))
    b_eq = np.array([h.demand[zone == z].sum() - h.res[zone == z].sum() for z in range(nz)])
    bounds = [(0, u) for u in h.cap] + [(0, r) for r in h.res] + [(0, None)] * nz
    if nz == 2:
        bounds.append(np_bounds if np_bounds is not None else (None, None))
    r = _lp(c, A_eq=A_eq, b_eq=b_eq, bounds=bounds)
    x = r.x
    p, cur, uns = x[:G], x[G:G + B], x[G + B:G + B + nz]
    return {"p": p, "cur": cur, "uns_zone": uns, "price": r.eqlin.marginals.copy(), "cost": float(h.cost @ p),
            "np_north": float(x[-1]) if nz == 2 else 0.0, "uns": float(uns.sum())}


def fb_bounds(Pz: np.ndarray, fref: np.ndarray, limit: np.ndarray, min_ram: float = 0.7, threshold: float = 0.05):
    """Flow-based domain for two zones in one dimension (net position of the north).
    Critical branches: zone-to-zone PTDF difference above `threshold`. RAM = limit - Fref, floored at min_ram x limit
    (the 70% rule), in each direction."""
    d = Pz[:, 0] - Pz[:, 1]
    cne = np.abs(d) >= threshold
    up = np.maximum(limit - fref, min_ram * limit)
    dn = np.maximum(limit + fref, min_ram * limit)
    lo, hi = -np.inf, np.inf
    for di, u, w in zip(d[cne], up[cne], dn[cne]):
        if di > 0:
            hi, lo = min(hi, u / di), max(lo, -w / di)
        else:
            hi, lo = min(hi, w / -di), max(lo, -u / -di)
    return (lo, hi), int(cne.sum())


def redispatch(h: Hour, P: np.ndarray, limit: np.ndarray, p0: np.ndarray, cur0: np.ndarray, uns0: np.ndarray,
               res_comp: float, max_iter: int = 8, links: tuple[np.ndarray, np.ndarray] | None = None) -> dict:
    """Cost-based redispatch: change the market schedule at least cost so that no branch exceeds its limit.
    Up-regulation is paid at marginal cost, down-regulation saves it, extra renewable curtailment costs res_comp.
    links: bus x link matrix and capacities of controllable HVDC links, free of cost, from zero to full power in both directions."""
    G, B = len(h.cap), len(h.demand)
    A = bus_matrix(h.gbus, B)
    inj0 = injection(h, p0, cur0, uns0)
    f0 = P @ inj0
    monitored = np.where(np.abs(f0) > 0.95 * limit)[0]
    res_left = h.res - cur0
    L, lcap = links if links is not None else (np.zeros((B, 0)), np.zeros(0))
    K = len(lcap)
    n = 2 * G + B
    c = np.r_[h.cost, -h.cost, np.full(B, res_comp), np.zeros(K)]
    bounds = [(0, u) for u in h.cap - p0] + [(0, d) for d in p0] + [(0, r) for r in res_left] + [(-u, u) for u in lcap]
    A_eq = sp.csr_matrix(np.r_[np.ones(G), -np.ones(G), -np.ones(B), np.zeros(K)][None, :])
    sol = None
    for _ in range(max_iter):
        M = monitored
        nM = len(M)
        if nM == 0:
            sol = np.zeros(n + K)
            break
        PM = P[M]
        PA = (A.T @ PM.T).T                     # nM x G: flow change per MW of each group
        blk = np.hstack([PA, -PA, -PM, PM @ L])         # flow change per variable
        A_ub = np.vstack([np.hstack([blk, -np.eye(nM)]), np.hstack([-blk, -np.eye(nM)])])
        b_ub = np.r_[limit[M] - f0[M], limit[M] + f0[M]]
        cc = np.r_[c, np.full(nM, OVERLOAD_PEN)]
        r = _lp(cc, A_ub=A_ub, b_ub=b_ub, A_eq=sp.hstack([A_eq, sp.csr_matrix((1, nM))]), b_eq=[0.0],
                bounds=bounds + [(0, None)] * nM)
        sol = r.x[:n + K]
        f = f0 + P @ (A @ (sol[:G] - sol[G:2 * G]) - sol[2 * G:n] + L @ sol[n:])
        viol = np.where(np.abs(f) > limit * 1.0005)[0]
        new = np.setdiff1d(viol, M)
        if len(new) == 0:
            break
        monitored = np.union1d(M, new)
    up, dn, curr, hvdc = sol[:G], sol[G:2 * G], sol[2 * G:n], sol[n:]
    change = A @ (up - dn) - curr + L @ hvdc
    f = f0 + P @ change
    over = np.maximum(np.abs(f) - limit, 0)
    return {"up_mwh": float(up.sum()), "down_mwh": float(dn.sum()), "curtail_mwh": float(curr.sum()),
            "cost": float(h.cost @ up - h.cost @ dn + res_comp * curr.sum()),
            "overload_left_mw": float(over.sum()), "lines_overloaded_before": int((np.abs(f0) > limit).sum()),
            "lines_monitored": int(len(monitored)), "flow_after": f, "flow_before": f0, "hvdc_mw": hvdc,
            "injection_after": inj0 + change}


def nodal(h: Hour, P: np.ndarray, limit: np.ndarray, start_lines: np.ndarray, max_iter: int = 10) -> dict:
    """Nodal benchmark (DC optimal power flow): least-cost dispatch respecting every branch limit."""
    G, B = len(h.cap), len(h.demand)
    A = bus_matrix(h.gbus, B)
    c = np.r_[h.cost, np.full(B, EPS_CURT), np.full(B, VOLL)]
    bounds = [(0, u) for u in h.cap] + [(0, r) for r in h.res] + [(0, d) for d in h.demand]
    A_eq = sp.csr_matrix(np.r_[np.ones(G), -np.ones(B), np.ones(B)][None, :])
    b_eq = [h.demand.sum() - h.res.sum()]
    base = P @ (h.res - h.demand)
    M = start_lines
    for _ in range(max_iter):
        PM = P[M]
        PA = (A.T @ PM.T).T
        blk = np.hstack([PA, -PM, PM])
        A_ub = np.vstack([blk, -blk])
        b_ub = np.r_[limit[M] - base[M], limit[M] + base[M]]
        r = _lp(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds)
        p, cur, uns = r.x[:G], r.x[G:G + B], r.x[G + B:]
        f = P @ injection(h, p, cur, uns)
        new = np.setdiff1d(np.where(np.abs(f) > limit * 1.0005)[0], M)
        if len(new) == 0:
            break
        M = np.union1d(M, new)
    return {"p": p, "cost": float(h.cost @ p), "uns": float(uns.sum()), "cur": float(cur.sum()), "lines": M}
