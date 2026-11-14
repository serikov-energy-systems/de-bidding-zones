"""DC power flow: nodal PTDF, zonal PTDF with generation shift keys, flows."""
from __future__ import annotations

import numpy as np
import pandas as pd


def incidence(buses: pd.DataFrame, branches: pd.DataFrame) -> np.ndarray:
    pos = {b: i for i, b in enumerate(buses.index)}
    C = np.zeros((len(branches), len(buses)))
    C[np.arange(len(branches)), branches.bus0.map(pos).to_numpy()] = 1.0
    C[np.arange(len(branches)), branches.bus1.map(pos).to_numpy()] = -1.0
    return C


def ptdf(buses: pd.DataFrame, branches: pd.DataFrame, slack: int = 0) -> np.ndarray:
    """Branch flow (MW) per MW injected at each bus and withdrawn at the slack bus."""
    C = incidence(buses, branches)
    b = branches.b.to_numpy()
    Bbus = C.T @ (b[:, None] * C)
    Bf = b[:, None] * C
    keep = np.arange(len(buses)) != slack
    X = np.zeros((len(buses), len(buses)))
    X[np.ix_(keep, keep)] = np.linalg.inv(Bbus[np.ix_(keep, keep)])
    return Bf @ X


def zonal_ptdf(P: np.ndarray, zone: np.ndarray, gsk: np.ndarray) -> np.ndarray:
    """Branch x zone PTDF: a zone's injection is spread over its buses by the generation shift key."""
    out = np.zeros((P.shape[0], zone.max() + 1))
    for z in range(zone.max() + 1):
        k = np.where(zone == z, gsk, 0.0)
        out[:, z] = P @ (k / k.sum())
    return out


def flows(P: np.ndarray, injection: np.ndarray) -> np.ndarray:
    return P @ injection          # injections must sum to zero; checked by the caller
