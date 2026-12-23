"""200 hours of 2024 in 20 strata: market, line flows and redispatch in 2024 and 2030; screening of overloads against the full calculation.

Usage: python scripts/run_lines.py [PROCESSES]"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from run_operation import SYSTEMS
from run_study import LIMIT_SHARE, RES_COMP, make_hour

from bzones import data as D, lines as X, market as M, network as N

OUT = D.ROOT / "results/lines"
OFFICIAL_GWH = 30304        # Bundesnetzagentur, provisional total for 2024: reductions plus increases, with grid reserve and countertrading
TRAIN = 1000


def series():
    obs = D.hourly()
    obs["wind"] = obs.wind_onshore + obs.wind_offshore
    base = pd.read_parquet(D.RAW / "weather_years_de.parquet").astype(float).loc["2024"]
    base.index = pd.DatetimeIndex(base.index).tz_localize("UTC") if base.index.tz is None else base.index
    idx = obs.index.intersection(base.index)
    out = {"2024": obs.loc[idx, ["load", "wind_onshore", "wind_offshore", "solar", "wind"]]}
    for s in SYSTEMS[1:]:
        out[s.name] = X.hours_2030(base, s).loc[idx]
    return out


def system(name):
    s = D.build_system()
    return s if name == "2024" else X.fleet_2030(s, SYSTEMS[1].lignite, SYSTEMS[1].hard_coal)


def job(a):
    name, x, dc = a
    M._lp = X.lp                     # the same solver without the slow wrapper; the main study keeps scipy
    s = system(name)
    P, C = N.ptdf(s.buses, s.branches), N.incidence(s.buses, s.branches)
    limit, fp = LIMIT_SHARE * s.branches.fmax.to_numpy(), D.fuel_prices()
    avail = np.array([D.AVAILABILITY[t] for t in s.fleet.tech])
    zero, rows, before, after = np.zeros(len(s.zone)), [], [], []
    links = X.link_matrix(s) if dc else None
    for ts, r in x.iterrows():
        t0 = time.perf_counter()
        h = make_hour(s, r, fp, avail)
        m = M.clear_zonal(h, np.zeros(len(s.zone), int))
        uns = s.load_w * m["uns"]                                    # demand not served is spread like the load
        t1 = time.perf_counter()
        q = M.redispatch(h, P, limit, m["p"], m["cur"], uns, RES_COMP, max_iter=15, links=links)
        t2 = time.perf_counter()
        inj = q["injection_after"]
        rows.append({"time": ts, "case": name + (" with HVDC" if dc else ""), "up": q["up_mwh"], "down": q["down_mwh"], "curtail": q["curtail_mwh"], "cost": q["cost"],
                     "overload_left": q["overload_left_mw"], "market_curtail": m["cur"].sum(), "unserved": m["uns"], "balance": max(abs(inj.sum()), np.abs(C.T @ q["flow_after"] - inj).max()),
                     "market_s": t1 - t0, "redispatch_s": t2 - t1})
        before.append(q["flow_before"] / limit); after.append(q["flow_after"] / limit)
    return pd.DataFrame(rows), np.array(before, "float32"), np.array(after, "float32")


def run(name, x, dc, ex, parts):
    r = list(ex.map(job, [(name, x.iloc[i], dc) for i in np.array_split(np.arange(len(x)), parts)]))
    return pd.concat([q[0] for q in r], ignore_index=True), np.vstack([q[1] for q in r]), np.vstack([q[2] for q in r])


def screening(name, full_x, s, idx, rel, table):
    """Overloads and redispatch volume without an LP. A: merit order and PTDF. B: linear regression of each line flow on national series.

    Both volume estimates are a line through the sum of overloads, fitted on half of the sampled hours and judged on the other half."""
    P, limit, fp = N.ptdf(s.buses, s.branches), LIMIT_SHARE * s.branches.fmax.to_numpy(), D.fuel_prices()
    avail = np.array([D.AVAILABILITY[t] for t in s.fleet.tech])

    def fast(r):
        h = make_hour(s, r, fp, avail)
        p, cur, uns = X.merit_order(h)
        return P @ M.injection(h, p, cur, s.load_w * uns) / limit

    t = time.perf_counter()
    a = np.array([fast(r) for _, r in full_x.loc[idx].iterrows()])
    ta = (time.perf_counter() - t) / len(idx)
    g = np.random.default_rng(1)
    tr = g.choice(full_x.index.difference(idx), TRAIN, replace=False)
    ft = np.array([fast(r) for _, r in full_x.loc[tr].iterrows()])

    def z(x):
        res = (x.load - x.wind_onshore - x.wind_offshore - x.solar).to_numpy()
        v = np.column_stack([x.load, x.wind_onshore, x.wind_offshore, x.solar, np.maximum(res, 0), np.maximum(res - 20000, 0), np.maximum(res - 40000, 0)]) / 1e4
        return np.column_stack([np.ones(len(x)), v])

    t = time.perf_counter()
    w = np.linalg.lstsq(z(full_x.loc[tr]), ft, rcond=None)[0]
    tf = time.perf_counter() - t
    t = time.perf_counter()
    b = z(full_x.loc[idx]) @ w
    tb = (time.perf_counter() - t) / len(idx)
    truth, vol, rows = np.abs(rel) > 1, (table.up + table.down + table.curtail).to_numpy(), []
    odd = np.arange(len(idx)) % 2 == 1
    for k, f, sec in (("merit order and PTDF", a, ta), ("regression on national series", b, tb)):
        hit = np.abs(f) > 1
        x = (np.maximum(np.abs(f) - 1, 0) * limit).sum(1)
        c = np.polyfit(x[~odd], vol[~odd], 1)
        e = np.maximum(np.polyval(c, x[odd]), 0) - vol[odd]
        rows.append({"case": name, "method": k, "overloaded_line_hours": int(truth.sum()), "found": (hit & truth).sum() / truth.sum(), "false_share": (hit & ~truth).sum() / max(hit.sum(), 1),
                     "volume_mae_mwh": np.abs(e).mean(), "volume_mean_mwh": vol[odd].mean(), "volume_correlation": np.corrcoef(np.polyval(c, x[odd]), vol[odd])[0, 1], "mae_of_the_mean": np.abs(vol[~odd].mean() - vol[odd]).mean(),
                     "seconds_per_hour": sec, "fit_seconds": tf if k.startswith("reg") else 0.0, "full_seconds_per_hour": (table.market_s + table.redispatch_s).mean()})
    return rows


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    OUT.mkdir(parents=True, exist_ok=True)
    x = series()
    s = X.sample(x["2024"])
    s.to_csv(OUT / "sample.csv")
    tab, line, screen = [], [], []
    sysn = {k: system(k) for k in ("2024", "2030")}
    z50 = X.in_50hertz(sysn["2024"])
    real = (sysn["2024"].branches.kind == "line").to_numpy()
    with ProcessPoolExecutor(n) as ex:
        for name, dc in (("2024", False), ("2030_base", False), ("2030_base", True), ("2030_high_demand", False), ("2030_high_demand", True)):
            t, b, a = run(name, x[name].loc[s.index], dc, ex, n)
            case = t.case[0]
            t["lines_over"], t["lines_over_50hertz"] = (np.abs(b[:, real]) > 1).sum(1), (np.abs(b[:, real & z50]) > 1).sum(1)
            tab.append(t)
            w = s.weight.to_numpy() / s.weight.sum()
            br = sysn["2024"].branches
            line.append(pd.DataFrame({"case": case, "id": br.id, "voltage": br.voltage, "kind": br.kind, "length_km": br.length_km.round(1), "in_50hertz": z50, "mean_loading": (np.abs(b) * w[:, None]).sum(0), "share_overloaded": ((np.abs(b) > 1) * w[:, None]).sum(0)}))
            if not dc and name != "2030_high_demand":
                screen += screening(case, x[name], sysn[name[:4]], s.index, b, t)
            print(case, t[["up", "down", "curtail", "overload_left", "balance", "market_s", "redispatch_s", "lines_over"]].mean().round(3).to_dict(), flush=True)
    t, li = pd.concat(tab), pd.concat(line)
    t.round(6).to_csv(OUT / "hours.csv", index=False)
    li[li.share_overloaded > 0].round(4).to_csv(OUT / "lines.csv", index=False)
    pd.DataFrame(screen).to_csv(OUT / "screening.csv", index=False)
    rows = []
    for c, q in t.groupby("case", sort=False):
        q, k = q.set_index("time"), li[(li.case == c) & (li.kind == "line")]
        r = {"case": c}
        for name, v in {"volume_twh": q.up + q.down + q.curtail, "curtailed_twh": q.curtail, "market_curtailed_twh": q.market_curtail, "cost_bn_eur": q.cost / 1e3}.items():
            r[name], r[name + "_low"], r[name + "_high"] = (u / 1e6 for u in X.total(v, s))
        r |= {"hours_with_redispatch_share": float((s.weight * (q.up + q.curtail > 1)).sum() / s.weight.sum()), "hours_with_overload_left": int((q.overload_left > 1).sum()), "largest_balance_error": q.balance.max(), "unserved_hours": int((q.unserved > 0).sum()),
              "lines_overloaded_10pct": int((k.share_overloaded > .1).sum()), "lines_overloaded_10pct_50hertz": int((k.share_overloaded > .1)[k.in_50hertz].sum()), "mean_loading": k.mean_loading.mean(), "mean_loading_50hertz": k.mean_loading[k.in_50hertz].mean(),
              "seconds_per_hour": (q.market_s + q.redispatch_s).mean()}
        rows.append(r)
    r = pd.DataFrame(rows); r.round(5).to_csv(OUT / "summary.csv", index=False)
    old = json.loads((D.ROOT / "results/main/summary.json").read_text())["one"]
    v = {"model_2024_twh": r.volume_twh[0], "low": r.volume_twh_low[0], "high": r.volume_twh_high[0], "study_1464_hours_twh": 2 * old["redispatch_up_twh"], "official_twh": OFFICIAL_GWH / 1000, "model_by_official": r.volume_twh[0] / OFFICIAL_GWH * 1000,
         "lines": int(real.sum()), "lines_50hertz": int((real & z50).sum()), "largest_balance_error_mw": r.largest_balance_error.max()}
    (OUT / "comparison.json").write_text(json.dumps({k: round(float(q), 9) for k, q in v.items()}, indent=1))
    pd.set_option("display.width", 250, "display.max_columns", 40)
    print(r.round(3).T.to_string(), pd.DataFrame(screen).round(4).T.to_string(), v, sep="\n")
