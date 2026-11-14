"""Figures from results/main/hourly.csv: zonal prices, flow-based capacity, redispatch by configuration, map."""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from bzones import data as D

R = D.ROOT / "results" / "main"
FIG = D.ROOT / "figures"
FIG.mkdir(exist_ok=True)
df = pd.read_csv(R / "hourly.csv", index_col=0, parse_dates=True)
summ = json.loads((R / "summary.json").read_text())

fig, ax = plt.subplots(2, 2, figsize=(12, 8))
a = ax[0, 0]
for col, lab, c in [("price_one", "one zone", "k"), ("price_north_fb", "north, flow-based", "tab:blue"),
                    ("price_south_fb", "south, flow-based", "tab:red")]:
    a.plot(np.sort(df[col].to_numpy())[::-1], color=c, label=lab)
a.set_ylabel("price (EUR/MWh)")
a.set_xlabel("sampled hours, sorted")
a.set_title("Price duration curves (island model, 2024 sample)", fontsize=9)
a.legend(fontsize=8)

a = ax[0, 1]
a.hist(df.fb_max, bins=40, color="tab:blue", alpha=0.7, label="flow-based capacity north to south")
a.axvline(summ["ntc_north_to_south_mw"], color="k", ls="--", label="static NTC (10th percentile)")
a.hist(df.np_north_one, bins=40, color="tab:grey", alpha=0.5, label="north export in the one-zone market")
a.set_xlabel("MW")
a.set_title("How much the north wants to export and how much the grid allows", fontsize=9)
a.legend(fontsize=7)

a = ax[1, 0]
cfgs = ["one", "fb", "ntc"]
labels = ["one zone", "two zones,\nflow-based", "two zones,\nstatic NTC"]
up = [summ[c]["redispatch_up_twh"] for c in cfgs]
cur = [summ[c]["redispatch_curtail_twh"] for c in cfgs]
a.bar(labels, up, color="tab:orange", label="thermal up-regulation")
a.bar(labels, cur, bottom=up, color="tab:green", label="renewable curtailment")
a.set_ylabel("TWh per year (scaled from the sample)")
a.set_title("Redispatch after the market", fontsize=9)
a.legend(fontsize=8)

a = ax[1, 1]
spread = df.price_south_fb - df.price_north_fb
a.scatter(df.wind, spread, s=4, alpha=0.5)
a.set_xlabel("wind generation (MW)")
a.set_ylabel("south minus north price (EUR/MWh)")
a.set_title("The split prices wind: spreads appear in windy hours", fontsize=9)
fig.tight_layout()
fig.savefig(FIG / "study_results.png", dpi=140)

s = D.build_system()
fig, a = plt.subplots(figsize=(6, 7))
br, b = s.branches, s.buses
pos = {k: i for i, k in enumerate(b.index)}
for r in br.itertuples():
    i, j = pos[r.bus0], pos[r.bus1]
    a.plot([b.x.iloc[i], b.x.iloc[j]], [b.y.iloc[i], b.y.iloc[j]], color="0.7" if r.voltage < 300 else "0.3",
           lw=0.4 if r.voltage < 300 else 0.8)
a.scatter(b.x, b.y, s=4, c=np.where(s.zone == 0, "tab:blue", "tab:red"))
a.axhline(summ["split_lat"], color="k", ls=":", lw=0.8)
a.set_title("OpenStreetMap 220/380 kV grid, north (blue) and south (red) zones", fontsize=9)
a.set_aspect(1.5)
fig.tight_layout()
fig.savefig(FIG / "grid_zones.png", dpi=140)
