"""Inputs: the German 220/380 kV grid, the plant fleet by bus, regional load weights and hourly 2024 time series.

Grid: PyPSA-Eur prebuilt OpenStreetMap network (Xiong et al. 2025, ODbL), Germany as an island, largest connected
component. Plants: powerplantmatching (in operation in 2024). Load weights: population around DWD stations, shared
by the three nearest buses. Hourly load, wind and solar: SMARD 2024. Fuel and CO2 prices: monthly 2024.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
TRANSFORMER_X_PU = 0.1
EARTH_KM = 6371.0

# technology: (base efficiency in 2000, gain per year of commissioning, CO2 t per MWh fuel, fuel price key or EUR/MWh)
THERMAL = {
    "lignite": (0.36, 0.002, 0.40, 4.0),
    "coal": (0.39, 0.002, 0.34, "coal"),
    "gas_ccgt": (0.52, 0.002, 0.20, "gas"),
    "gas_ocgt": (0.36, 0.002, 0.20, "gas"),
    "gas_st": (0.38, 0.001, 0.20, "gas"),
    "oil": (0.35, 0.001, 0.28, 55.0),
    "biomass": (0.35, 0.0, 0.0, 15.0),
    "hydro": (1.0, 0.0, 0.0, 1.0),
}
AVAILABILITY = {"lignite": 0.85, "coal": 0.85, "gas_ccgt": 0.88, "gas_ocgt": 0.9, "gas_st": 0.85, "oil": 0.85,
                "biomass": 0.75, "hydro": 0.45}


def haversine_km(lon0, lat0, lon1, lat1):
    lon0, lat0, lon1, lat1 = map(np.radians, (lon0, lat0, lon1, lat1))
    a = np.sin((lat1 - lat0) / 2) ** 2 + np.cos(lat0) * np.cos(lat1) * np.sin((lon1 - lon0) / 2) ** 2
    return 2 * EARTH_KM * np.arcsin(np.sqrt(a))


def nearest(lon, lat, plon, plat) -> np.ndarray:
    out = np.zeros(len(lon), dtype=int)
    for i, (a, b) in enumerate(zip(lon, lat)):
        out[i] = int(np.argmin(haversine_km(a, b, plon, plat)))
    return out


def largest_component(buses: list, bus0, bus1) -> set:
    parent = {b: b for b in buses}

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for a, b in zip(bus0, bus1):
        parent[find(a)] = find(b)
    roots = pd.Series([find(b) for b in buses], index=buses)
    return set(roots[roots == roots.value_counts().idxmax()].index)


def read_grid() -> tuple[pd.DataFrame, pd.DataFrame]:
    b = pd.read_csv(RAW / "buses.csv", quotechar="'")
    b = b[(b["dc"] == "f") & (b["under_construction"] == "f")].set_index("bus_id")
    ln = pd.read_csv(RAW / "lines.csv", quotechar="'")
    ln = ln[ln.bus0.isin(b.index) & ln.bus1.isin(b.index) & (ln.under_construction == "f")]
    tr = pd.read_csv(RAW / "transformers.csv", quotechar="'")
    tr = tr[tr.bus0.isin(b.index) & tr.bus1.isin(b.index)]
    lines = pd.DataFrame({"id": ln.line_id, "bus0": ln.bus0, "bus1": ln.bus1, "b": ln.voltage**2 / ln.x,
                          "fmax": ln.s_nom, "voltage": ln.voltage, "kind": "line", "length_km": ln.length / 1000})
    trafo = pd.DataFrame({"id": tr.transformer_id, "bus0": tr.bus0, "bus1": tr.bus1, "b": tr.s_nom / TRANSFORMER_X_PU,
                          "fmax": tr.s_nom, "voltage": tr.voltage_bus0, "kind": "transformer", "length_km": 0.0})
    br = pd.concat([lines, trafo], ignore_index=True)
    keep = largest_component(list(b.index), br.bus0.to_numpy(), br.bus1.to_numpy())
    br = br[br.bus0.isin(keep) & br.bus1.isin(keep)].reset_index(drop=True)
    buses = b.loc[sorted(keep)][["x", "y", "voltage"]]
    return buses, br


def tech_of(row) -> str | None:
    f, t = row.Fueltype, row.Technology
    if f == "Lignite":
        return "lignite"
    if f == "Hard Coal":
        return "coal"
    if f == "Natural Gas":
        return {"CCGT": "gas_ccgt", "OCGT": "gas_ocgt", "Combustion Engine": "gas_ocgt"}.get(t, "gas_st")
    if f == "Oil":
        return "oil"
    if f in ("Biogas", "Solid Biomass", "Waste", "Geothermal", "Other"):
        return "biomass"
    if f == "Hydro" and t in ("Run-Of-River", "Reservoir"):
        return "hydro"
    if f == "Wind":
        return "wind_offshore" if t == "Offshore" else "wind_onshore"
    if f == "Solar":
        return "solar"
    return None


def fleet(buses: pd.DataFrame, year: int = 2024) -> pd.DataFrame:
    """Plants in operation, mapped to the nearest bus (plants grouped on a 0.1 degree grid first)."""
    p = pd.read_csv(RAW / "powerplants_de.csv.gz")
    p = p[(p.DateOut.isna() | (p.DateOut > year)) & (p.DateIn.isna() | (p.DateIn <= year))].copy()
    p["tech"] = p.apply(tech_of, axis=1)
    p = p[p.tech.notna() & (p.Capacity > 0)]
    vint = p.DateIn.fillna(1990).clip(1960, year)
    p["eff"] = [THERMAL[t][0] + THERMAL[t][1] * (v - 2000) if t in THERMAL else 1.0 for t, v in zip(p.tech, vint)]
    p["eff"] = p.eff.clip(0.25, 0.62)
    cell = p.assign(lon=p.lon.round(1), lat=p.lat.round(1))
    cell["eff_x_mw"] = cell.eff * cell.Capacity
    g = cell.groupby(["lon", "lat", "tech"], as_index=False)[["Capacity", "eff_x_mw"]].sum()
    g["bus"] = nearest(g.lon.to_numpy(), g.lat.to_numpy(), buses.x.to_numpy(), buses.y.to_numpy())
    out = g.groupby(["bus", "tech"], as_index=False)[["Capacity", "eff_x_mw"]].sum()
    out["eff"] = out.eff_x_mw / out.Capacity
    return out.drop(columns="eff_x_mw").rename(columns={"Capacity": "mw"})


def load_weights(buses: pd.DataFrame, n_nearest: int = 10) -> np.ndarray:
    """Population weight of each DWD station area, shared by its n nearest buses. With 3 buses some 220 kV stub
    buses carried 400+ MW and overloaded their only lines whatever the dispatch (the 110 kV network that spreads
    urban load is not modelled); from 10 buses on, no overload is left that redispatch cannot solve."""
    st = pd.read_csv(RAW / "population_weights_stations.csv")
    w = np.zeros(len(buses))
    x, y = buses.x.to_numpy(), buses.y.to_numpy()
    for lon, lat, share in zip(st.lon, st.lat, st.weight / st.weight.sum()):
        idx = np.argsort(haversine_km(lon, lat, x, y))[:n_nearest]
        w[idx] += share / n_nearest
    return w / w.sum()


def hourly(year: int = 2024) -> pd.DataFrame:
    h = pd.read_csv(RAW / "smard_hourly_2023_2025.csv.gz")
    h.index = pd.to_datetime(h.ts_utc, utc=True)
    h = h.loc[str(year)].drop(columns="ts_utc")
    return h


def fuel_prices(year: int = 2024) -> pd.DataFrame:
    f = pd.read_csv(RAW / "fuel_prices_monthly.csv")
    f = f[f.month.str.startswith(str(year))].copy()
    f["m"] = f.month.str[5:7].astype(int)
    return f.set_index("m")


def marginal_costs(fl: pd.DataFrame, month: int, fp: pd.DataFrame) -> np.ndarray:
    row = fp.loc[month]
    out = np.zeros(len(fl))
    for i, (t, eff) in enumerate(zip(fl.tech, fl.eff)):
        if t not in THERMAL:
            continue
        _, _, co2, fuel = THERMAL[t]
        price = row.gas_eur_mwh if fuel == "gas" else row.coal_eur_mwh if fuel == "coal" else fuel
        out[i] = (price + co2 * row.co2_eur_t) / eff + (2.0 if t != "hydro" else 0.0)
    return out


@dataclass
class System:
    buses: pd.DataFrame
    branches: pd.DataFrame
    fleet: pd.DataFrame          # dispatchable groups: bus, tech, mw, eff
    res_share: pd.DataFrame      # bus x {wind_onshore, wind_offshore, solar}: share of national capacity
    res_mw: np.ndarray           # installed wind and solar MW per bus (for generation shift keys)
    load_w: np.ndarray
    zone: np.ndarray             # 0 = north, 1 = south


def build_system(split_lat: float = 51.0, year: int = 2024) -> System:
    buses, br = read_grid()
    fl = fleet(buses, year)
    res = fl[fl.tech.isin(["wind_onshore", "wind_offshore", "solar"])]
    share = res.pivot_table(index="bus", columns="tech", values="mw", aggfunc="sum").reindex(range(len(buses))).fillna(0)
    res_mw = share.sum(axis=1).to_numpy()
    share = share / share.sum()
    disp = fl[~fl.tech.isin(["wind_onshore", "wind_offshore", "solar"])].reset_index(drop=True)
    zone = (buses.y.to_numpy() < split_lat).astype(int)
    return System(buses, br, disp, share, res_mw, load_weights(buses), zone)


def parse_wkt(text: str) -> np.ndarray:
    nums = re.findall(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?", text)
    return np.asarray(nums, dtype=float).reshape(-1, 2)
