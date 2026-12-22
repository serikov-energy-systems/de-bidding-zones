"""System operation 2024 and 2030 over 35 weather years: residual load, ramps, inverter share, kinetic energy, extremes.

Germany is an island here: no imports, exports or storage. Kinetic energy is the stored energy of the synchronous
machines that a fixed merit order puts on line; it says nothing about frequency, which depends on the whole
synchronous area. Constants marked "assumed" are planning values, not data of any operator.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

# inertia constant H in seconds on machine rating (assumed; inside the ranges of the ERCOT inertia primer, 2018)
H = {"biomass": 3.0, "hydro": 3.0, "lignite": 4.0, "hard_coal": 4.0, "gas": 5.0}
LOADING, POWER_FACTOR = 0.7, 0.9           # assumed: mean output of a machine on line relative to its rating
AVAILABLE = {"lignite": 0.85, "hard_coal": 0.85, "gas": 0.88}   # as in the bidding zone model
BIOMASS_CF = 0.46                          # assumed: constant output, about 36 TWh from 9 GW


@dataclass(frozen=True)
class System:
    name: str
    onshore: float      # MW
    offshore: float
    solar: float        # MW AC
    lignite: float
    hard_coal: float
    gas: float
    biomass: float
    heat_pumps: float = 0.0       # additional to today
    flat_demand: float = 0.0      # MW, additional to today


def hourly(base: pd.DataFrame, s: System) -> pd.DataFrame:
    """Hourly operation of one system under every weather year of `base` (MW, GWs)."""
    load = base["load"] + base["hp_per_pump"] * s.heat_pumps + s.flat_demand
    wind = base["cf_onshore"] * s.onshore + base["cf_offshore"] * s.offshore
    solar = base["cf_solar"] * s.solar
    out = pd.DataFrame({"load": load, "wind": wind, "solar": solar, "residual": load - wind - solar})
    gen = {"biomass": pd.Series(s.biomass * BIOMASS_CF, index=base.index), "hydro": base["hydro"]}
    left = (out["residual"] - gen["biomass"] - gen["hydro"]).clip(lower=0)
    for t in ("lignite", "hard_coal", "gas"):
        gen[t] = np.minimum(left, getattr(s, t) * AVAILABLE[t])
        left = left - gen[t]
    out["unserved_island"] = left
    sync = sum(gen.values())
    inverter = np.minimum(wind + solar, (load - gen["biomass"] - gen["hydro"]).clip(lower=0))
    out["inverter_share"] = inverter / (inverter + sync)
    out["kinetic_gws"] = sum(H[t] * g for t, g in gen.items()) / (LOADING * POWER_FACTOR) / 1000
    for h in (1, 4):
        d = out["residual"].diff(h)
        gap = out.index.to_series().diff(h) != pd.Timedelta(hours=h)
        out[f"ramp{h}"] = d.mask(gap)
    return out


def peaks(x: pd.Series, threshold: float, gap_h: int = 24) -> pd.Series:
    """Cluster maxima above the threshold; exceedances closer than gap_h belong to one event."""
    e = x[x > threshold]
    new = e.index.to_series().diff() > pd.Timedelta(hours=gap_h)
    return e.groupby(new.cumsum().to_numpy()).max()


def gpd_levels(p: np.ndarray, threshold: float, years: float, periods) -> tuple[float, float, np.ndarray]:
    """GPD fit by L-moments to cluster maxima; levels exceeded on average once per return period (years)."""
    e = np.sort(p - threshold)
    n = len(e)
    l1 = e.mean()
    l2 = 2 * (np.arange(n) / (n - 1) * e).mean() - l1
    k = l1 / l2 - 2
    xi, sigma = -k, (1 + k) * l1
    rate = len(p) / years
    m = rate * np.asarray(periods, float)
    lev = threshold + (sigma * np.log(m) if abs(xi) < 1e-6 else sigma / xi * (m ** xi - 1))
    return xi, sigma, lev


def return_levels(x: pd.Series, periods=(1, 5, 20), q=0.999, n_boot=1000, seed=0) -> dict:
    """Return levels with a bootstrap over whole weather years."""
    u = float(x.quantile(q))
    by_year = {y: peaks(g, u).to_numpy() for y, g in x.dropna().groupby(x.dropna().index.year)}
    years = list(by_year)
    allp = np.concatenate([by_year[y] for y in years])
    xi, sigma, lev = gpd_levels(allp, u, len(years), periods)
    rng = np.random.default_rng(seed)
    b = []
    for _ in range(n_boot):
        s = rng.choice(years, len(years))
        b.append(gpd_levels(np.concatenate([by_year[y] for y in s]), u, len(years), periods)[2])
    lo, hi = np.percentile(b, [2.5, 97.5], axis=0)
    return {"threshold": u, "events": len(allp), "shape": xi, "scale": sigma, "max": float(x.max()),
            **{f"rl{p}": v for p, v in zip(periods, lev)}, **{f"rl{p}_lo": v for p, v in zip(periods, lo)},
            **{f"rl{p}_hi": v for p, v in zip(periods, hi)}}


def coincidence(low: pd.Series, ramp_up: pd.Series, n_boot=1000, seed=0) -> dict:
    """P(large ramp in the next hours | low inertia now) against the unconditional probability, bootstrap over years."""
    ok = low.notna() & ramp_up.notna()
    d = pd.DataFrame({"l": low[ok].astype(float), "r": ramp_up[ok].astype(float)})
    d["lr"] = d.l * d.r
    y = d.groupby(d.index.year).sum()
    n = d.groupby(d.index.year).size().to_numpy()

    def stat(i):
        return (y.lr.to_numpy()[i].sum() / y.l.to_numpy()[i].sum(), y.r.to_numpy()[i].sum() / n[i].sum())

    rng = np.random.default_rng(seed)
    a = np.arange(len(y))
    b = np.array([stat(rng.choice(a, len(a))) for _ in range(n_boot)])
    p, base = stat(a)
    lo, hi = np.percentile(b[:, 0] / b[:, 1], [2.5, 97.5])
    return {"p_conditional": p, "p_unconditional": base, "ratio": p / base, "ratio_lo": lo, "ratio_hi": hi}
