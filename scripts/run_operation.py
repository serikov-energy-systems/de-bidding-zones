"""System operation 2024 and 2030: builds the DuckDB database, the data quality checks and all tables of the short report."""
import json
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

from bzones import operation as O

ROOT = Path(__file__).resolve().parents[1]
RAW, OUT = ROOT / "data/raw", ROOT / "results/operation"
# capacities in MW: 2024 and thermal fleet Energy-Charts, 2030 wind and solar EEG 2023 / WindSeeG (solar as AC with
# the 2026 AC/DC ratio), coal KVBG section 4, gas and biomass unchanged; heat pumps and flat demand are assumed
AC = 119.780 / 131.661
SYSTEMS = [
    O.System("2024", 63589, 9215, 92484, 15174, 15389, 35677, 8989),
    O.System("2030_base", 115000, 30000, 215000 * AC, 9000, 8000, 35314, 9080, heat_pumps=3e6),
    O.System("2030_high_demand", 115000, 30000, 215000 * AC, 9000, 8000, 35314, 9080, heat_pumps=3e6, flat_demand=100e6 / 8766),
]


def validation(base):
    """2024 and 2025: modelled against observed (SMARD) residual load and its changes, with the capacity of each day."""
    obs = pd.read_csv(RAW / "smard_hourly_2023_2025.csv.gz", parse_dates=["ts_utc"], index_col="ts_utc")
    cap = pd.read_csv(RAW / "res_capacity_daily.csv", index_col=0, parse_dates=True).reindex(obs.index, method="ffill")
    b = base.reindex(obs.index)
    m = b.load - b.cf_onshore * cap.onshore - b.cf_offshore * cap.offshore - b.cf_solar * cap.solar
    o = obs.load - obs.wind_onshore - obs.wind_offshore - obs.solar
    rows = []
    for y in ("2024", "2025"):
        for k, h in (("residual load", 0), ("1 h change", 1), ("4 h change", 4)):
            a, c = (o[y].diff(h), m[y].diff(h)) if h else (o[y], m[y])
            r = {"year": y, "quantity": k, "correlation": a.corr(c), "mae_mw": (a - c).abs().mean()}
            for q in (.01, .05, .5, .95, .99, .999):
                r[f"obs_q{q}"], r[f"mod_q{q}"] = a.quantile(q), c.quantile(q)
            rows.append(r)
    return pd.DataFrame(rows)


def database(base, frames):
    db = OUT / "operation.duckdb"
    db.unlink(missing_ok=True)
    con = duckdb.connect(str(db))
    hours = pd.concat([f.assign(system=n) for n, f in frames.items()]).rename_axis("ts_utc").reset_index()
    hours["ts_utc"] = hours.ts_utc.dt.tz_localize(None)
    buses, lines = pd.read_csv(RAW / "buses.csv", quotechar="'"), pd.read_csv(RAW / "lines.csv", quotechar="'")
    systems = pd.DataFrame([vars(s) for s in SYSTEMS])
    for n in ("hours", "buses", "lines", "systems"):
        con.execute(f"CREATE TABLE {n} AS SELECT * FROM {n}")
    con.execute("""CREATE VIEW annual AS SELECT system, year(ts_utc) AS weather_year, sum(residual)/1e6 AS residual_twh,
        max(residual)/1e3 AS peak_residual_gw, min(residual)/1e3 AS min_residual_gw,
        sum(CASE WHEN residual<0 THEN 1 ELSE 0 END) AS surplus_hours, max(ramp4)/1e3 AS max_ramp4_gw,
        min(kinetic_gws) AS min_kinetic_gws, avg(inverter_share) AS inverter_share FROM hours GROUP BY ALL""")
    con.execute("""CREATE VIEW by_hour_of_day AS SELECT system, hour(ts_utc) AS hour_utc, month(ts_utc) AS month,
        avg(ramp4) AS mean_ramp4, quantile_cont(ramp4, 0.99) AS q99_ramp4 FROM hours GROUP BY ALL""")
    n = len(base)
    src = float(base["load"].astype(float).sum())
    checks = {
        "row count per system": con.execute("SELECT count(DISTINCT c)=1 AND min(c)=? FROM (SELECT count(*) c FROM hours GROUP BY system)", [n]).fetchone()[0],
        "no duplicate hour": con.execute("SELECT count(*)=0 FROM (SELECT 1 FROM hours GROUP BY system, ts_utc HAVING count(*)>1)").fetchone()[0],
        "35 weather years": con.execute("SELECT count(DISTINCT year(ts_utc))=35 FROM hours").fetchone()[0],
        "2024 load equals the source file": abs(con.execute("SELECT sum(load) FROM hours WHERE system='2024'").fetchone()[0] / src - 1) < 1e-9,
        "residual identity": con.execute("SELECT max(abs(load-wind-solar-residual))<1e-6 FROM hours").fetchone()[0],
        "lines refer to known buses": con.execute("SELECT count(*)=0 FROM lines l LEFT JOIN buses b ON l.bus0=b.bus_id WHERE b.bus_id IS NULL").fetchone()[0]
        if "bus_id" in buses else None,
    }
    annual = con.execute("SELECT * FROM annual ORDER BY ALL").df()
    con.close()
    return checks, annual


def threshold_check(frames):
    """Fitted 5 and 20 year levels for four thresholds next to the empirical quantiles of the 35 annual maxima."""
    rows = []
    for n, f in frames.items():
        for k, x in {"ramp1_up": f.ramp1, "ramp4_up": f.ramp4, "ramp4_down": -f.ramp4}.items():
            am = x.groupby(x.index.year).max()
            for q in (.995, .998, .999, .9995):
                u = float(x.quantile(q))
                xi, _, lev = O.gpd_levels(O.peaks(x, u).to_numpy(), u, 35, (5, 20))
                rows.append({"system": n, "quantity": k, "threshold_quantile": q, "shape": xi, "rl5": lev[0], "rl20": lev[1],
                             "annual_max_q80": am.quantile(.8), "annual_max_q95": am.quantile(.95), "max": am.max()})
    return pd.DataFrame(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    base = pd.read_parquet(RAW / "weather_years_de.parquet").astype(float)
    v = validation(base); v.round(3).to_csv(OUT / "validation.csv", index=False)
    frames = {s.name: O.hourly(base, s) for s in SYSTEMS}
    checks, annual = database(base, frames)
    annual.round(3).to_csv(OUT / "annual.csv", index=False)
    threshold_check(frames).round(3).to_csv(OUT / "threshold_check.csv", index=False)
    rl, co, summ = [], [], []
    low_limit = float(frames["2024"].kinetic_gws.quantile(.05))
    ramp_limit = float(frames["2024"].ramp4.quantile(.99))
    for n, f in frames.items():
        for k, x in {"ramp1_up": f.ramp1, "ramp4_up": f.ramp4, "ramp4_down": -f.ramp4}.items():
            rl.append({"system": n, "quantity": k, **O.return_levels(x)})
        ahead = f.ramp4.shift(-4)
        own_ke, own_ramp = f.kinetic_gws.quantile(.05), f.ramp4.quantile(.95)
        co.append({"system": n, "definition": "own 5% lowest inertia, own 5% largest 4 h rises", **O.coincidence(f.kinetic_gws <= own_ke, (ahead > own_ramp).where(ahead.notna()))})
        co.append({"system": n, "definition": "2024 limits", "inertia_limit_gws": low_limit, "ramp_limit_mw": ramp_limit,
                   **O.coincidence(f.kinetic_gws <= low_limit, (ahead > ramp_limit).where(ahead.notna()))})
        summ.append({"system": n, "hours_per_year_below_2024_inertia_limit": float((f.kinetic_gws <= low_limit).sum() / 35),
                     "hours_per_year_above_2024_ramp_limit": float((f.ramp4 > ramp_limit).sum() / 35),
                     "both_per_year": float(((f.kinetic_gws <= low_limit) & (ahead > ramp_limit)).sum() / 35),
                     "surplus_hours_per_year": float((f.residual < 0).sum() / 35), "kinetic_median": float(f.kinetic_gws.median()),
                     "kinetic_min": float(f.kinetic_gws.min()), "inverter_share_mean": float(f.inverter_share.mean()),
                     "ramp4_q99_mw": float(f.ramp4.quantile(.99)), "ramp1_q99_mw": float(f.ramp1.quantile(.99)),
                     "unserved_island_h": float((f.unserved_island > 0).sum() / 35),
                     "top_ramp_hour_utc": int(f.ramp4[f.ramp4 > f.ramp4.quantile(.99)].index.hour.value_counts().index[0]),
                     "top_ramp_share_sep_mar": float(np.isin(f.ramp4[f.ramp4 > f.ramp4.quantile(.99)].index.month, [9, 10, 11, 12, 1, 2, 3]).mean())})
    pd.DataFrame(rl).round(3).to_csv(OUT / "return_levels.csv", index=False)
    pd.DataFrame(co).round(4).to_csv(OUT / "coincidence.csv", index=False)
    pd.DataFrame(summ).round(3).to_csv(OUT / "summary.csv", index=False)
    (OUT / "data_checks.json").write_text(json.dumps({k: (None if x is None else bool(x)) for k, x in checks.items()}, indent=1))
    pd.set_option("display.width", 250, "display.max_columns", 40)
    print(v.round(3).T, checks, pd.DataFrame(rl).round(2).T, pd.DataFrame(co).round(3).T, pd.DataFrame(summ).round(2).T, sep="\n")


if __name__ == "__main__":
    main()
