"""Bidding zone study: one German zone vs a north/south split (flow-based and static NTC), redispatch after each
market, and a nodal benchmark, on a sample of 2024 hours.

Usage: python scripts/run_study.py [--every 6] [--split 51.0] [--name main]
Outputs: results/<name>/hourly.csv, results/<name>/summary.json
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np
import pandas as pd

from bzones import data as D, market as M, network as N

RES_COMP = 60.0       # EUR/MWh paid for renewable energy curtailed in redispatch (assumption)
LIMIT_SHARE = 0.7     # operational share of the thermal rating (N-1 proxy)


def hours_sample(h: pd.DataFrame, every: int) -> pd.DatetimeIndex:
    days = pd.date_range("2024-01-03", "2024-12-31", freq=f"{every}D", tz="UTC")
    return h.index[h.index.normalize().isin(days)]


def make_hour(s, r, fp, avail):
    res = (s.res_share.wind_onshore * r.wind_onshore + s.res_share.wind_offshore * r.wind_offshore
           + s.res_share.solar * r.solar).to_numpy()
    return M.Hour(demand=s.load_w * r.load, res=res, cap=s.fleet.mw.to_numpy() * avail,
                  cost=D.marginal_costs(s.fleet, r.name.month, fp), gbus=s.fleet.bus.to_numpy())


def main(every: int, split: float, name: str):
    out = D.ROOT / "results" / name
    out.mkdir(parents=True, exist_ok=True)
    s = D.build_system(split_lat=split)
    P = N.ptdf(s.buses, s.branches)
    limit = LIMIT_SHARE * s.branches.fmax.to_numpy()
    gsk = np.bincount(s.fleet.bus, weights=s.fleet.mw, minlength=len(s.zone)) + s.res_mw + 1e-3
    Pz = N.zonal_ptdf(P, s.zone, gsk)
    h = D.hourly()
    fp = D.fuel_prices()
    avail = np.array([D.AVAILABILITY[t] for t in s.fleet.tech])
    idx = hours_sample(h, every)
    zeros = np.zeros(len(s.zone))
    one_zone = np.zeros(len(s.zone), dtype=int)
    rows, cache = [], {}
    t0 = time.time()
    # pass 1: one zone, flow-based domain, two zones flow-based, nodal
    for k, ts in enumerate(idx):
        r = h.loc[ts]
        hr = make_hour(s, r, fp, avail)
        a = M.clear_zonal(hr, one_zone)
        ra = M.redispatch(hr, P, limit, a["p"], a["cur"], zeros, RES_COMP)
        inj = M.injection(hr, a["p"], a["cur"], zeros)
        npn = inj[s.zone == 0].sum()
        fref = P @ inj - Pz @ np.array([npn, -npn])
        (lo, hi), ncne = M.fb_bounds(Pz, fref, limit)
        b = M.clear_zonal(hr, s.zone, (lo, hi))
        rb = M.redispatch(hr, P, limit, b["p"], b["cur"], zeros, RES_COMP)
        nd = M.nodal(hr, P, limit, np.where(np.abs(ra["flow_before"]) > 0.9 * limit)[0])
        dz = [hr.demand[s.zone == z].sum() for z in (0, 1)]
        rows.append({"time": ts, "load": r.load, "wind": r.wind_onshore + r.wind_offshore, "solar": r.solar,
                     "smard_price": r.price, "price_one": a["price"][0], "cost_one": a["cost"], "np_north_one": npn,
                     "rd_up_one": ra["up_mwh"], "rd_down_one": ra["down_mwh"], "rd_curt_one": ra["curtail_mwh"],
                     "rd_cost_one": ra["cost"], "overload_left_one": ra["overload_left_mw"],
                     "lines_over_one": ra["lines_overloaded_before"],
                     "fb_min": lo, "fb_max": hi, "n_cne": ncne,
                     "price_north_fb": b["price"][0], "price_south_fb": b["price"][1], "np_north_fb": b["np_north"],
                     "cost_fb": b["cost"], "rd_up_fb": rb["up_mwh"], "rd_down_fb": rb["down_mwh"],
                     "rd_curt_fb": rb["curtail_mwh"], "rd_cost_fb": rb["cost"], "overload_left_fb": rb["overload_left_mw"],
                     "cost_nodal": nd["cost"], "uns_nodal": nd["uns"], "curt_nodal": nd["cur"],
                     "uns_one": a["uns"], "uns_fb": b["uns"], "res_avail": hr.res.sum(), "curt_mkt_one": a["cur"].sum(),
                     "demand_north": dz[0], "demand_south": dz[1]})
        cache[ts] = hr
        if k % 100 == 0:
            print(k, len(idx), round(time.time() - t0), "s", flush=True)
    df = pd.DataFrame(rows).set_index("time")
    # pass 2: static NTC = 10th percentile of the hourly flow-based capacity in each direction
    ntc_ns, ntc_sn = float(df.fb_max.quantile(0.10)), float(-df.fb_min.quantile(0.90))
    for ts in idx:
        hr = cache[ts]
        c = M.clear_zonal(hr, s.zone, (-ntc_sn, ntc_ns))
        rc = M.redispatch(hr, P, limit, c["p"], c["cur"], zeros, RES_COMP)
        df.loc[ts, ["price_north_ntc", "price_south_ntc", "np_north_ntc", "cost_ntc", "rd_up_ntc", "rd_curt_ntc",
                    "rd_cost_ntc", "overload_left_ntc"]] = [c["price"][0], c["price"][1], c["np_north"], c["cost"],
                                                            rc["up_mwh"], rc["curtail_mwh"], rc["cost"], rc["overload_left_mw"]]
    df.to_csv(out / "hourly.csv")
    summary(df, every, split, ntc_ns, ntc_sn, out)


def summary(df, every, split, ntc_ns, ntc_sn, out):
    scale = 8784 / len(df)            # sampled hours -> one year
    res = {"hours": len(df), "every_nth_day": every, "split_lat": split, "ntc_north_to_south_mw": ntc_ns,
           "ntc_south_to_north_mw": ntc_sn,
           "model_vs_smard_price_corr": float(df.price_one.corr(df.smard_price)),
           "model_mean_price": float(df.price_one.mean()), "smard_mean_price": float(df.smard_price.mean())}
    for cfg in ("one", "fb", "ntc"):
        rd_resource = df[f"rd_cost_{cfg}"] - RES_COMP * df[f"rd_curt_{cfg}"]   # fuel effect only
        res[cfg] = {"redispatch_up_twh": float(df[f"rd_up_{cfg}"].sum() * scale / 1e6),
                    "redispatch_curtail_twh": float(df[f"rd_curt_{cfg}"].sum() * scale / 1e6),
                    "redispatch_cost_meur": float(df[f"rd_cost_{cfg}"].sum() * scale / 1e6),
                    "market_cost_meur": float(df[f"cost_{cfg}"].sum() * scale / 1e6),
                    "resource_cost_meur": float((df[f"cost_{cfg}"] + rd_resource).sum() * scale / 1e6),
                    "hours_with_overload_left": int((df[f"overload_left_{cfg}"] > 1).sum())}
    res["nodal_cost_meur"] = float(df.cost_nodal.sum() * scale / 1e6)
    for cfg in ("fb", "ntc"):
        spread = df[f"price_south_{cfg}"] - df[f"price_north_{cfg}"]
        res[cfg] |= {"mean_price_north": float(df[f"price_north_{cfg}"].mean()),
                     "mean_price_south": float(df[f"price_south_{cfg}"].mean()),
                     "load_weighted_north": float((df[f"price_north_{cfg}"] * df.demand_north).sum() / df.demand_north.sum()),
                     "load_weighted_south": float((df[f"price_south_{cfg}"] * df.demand_south).sum() / df.demand_south.sum()),
                     "share_hours_spread_gt_1": float((spread.abs() > 1).mean()), "mean_spread": float(spread.mean()),
                     "congestion_rent_meur": float((spread * df[f"np_north_{cfg}"]).sum() * scale / 1e6)}
    res["one"]["load_weighted_price"] = float((df.price_one * df.load).sum() / df.load.sum())
    gap = res["one"]["resource_cost_meur"] - res["nodal_cost_meur"]
    for cfg in ("fb", "ntc"):
        res[cfg]["share_of_gap_to_nodal_closed"] = float((res["one"]["resource_cost_meur"] - res[cfg]["resource_cost_meur"]) / gap) if gap else None
    (out / "summary.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--every", type=int, default=6)   # not 7: a 7-day step samples one weekday only
    ap.add_argument("--split", type=float, default=51.0)
    ap.add_argument("--name", default="main")
    a = ap.parse_args()
    main(a.every, a.split, a.name)
