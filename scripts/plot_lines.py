"""Map: share of the year in which a line is above its limit before redispatch, 2024 and 2030."""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection

from bzones import data as D, lines as X

s = D.build_system()
li = pd.read_csv(D.ROOT / "results/lines/lines.csv")
li["id"] = li.id.astype(str)
xy, br = s.buses[["x", "y"]], s.branches
seg = np.stack([xy.loc[br.bus0].to_numpy(), xy.loc[br.bus1].to_numpy()], 1)
real = (br.kind == "line").to_numpy()
g = json.loads((D.RAW / "states_50hertz.geojson").read_text(encoding="utf-8"))
fig, ax = plt.subplots(1, 2, figsize=(9.6, 6), constrained_layout=True)
for a, case, title in ((ax[0], "2024", "2024"), (ax[1], "2030_base", "2030, before new HVDC links")):
    for f in g["features"]:
        c = f["geometry"]["coordinates"]
        for poly in c if f["geometry"]["type"] == "MultiPolygon" else [c]:
            q = np.array(poly[0])[:, :2]
            a.fill(q[:, 0], q[:, 1], color="#eef2f5", zorder=0)
    v = br.id.astype(str).map(li[li.case == case].set_index("id").share_overloaded).fillna(0).to_numpy() * 100
    o = np.argsort(v)
    o = o[real[o]]
    m = LineCollection(seg[o], array=v[o], cmap="YlOrRd", clim=(0, 60), linewidths=np.where(v[o] > 10, 2.4, .8), zorder=1)
    m.set_cmap(matplotlib.colors.LinearSegmentedColormap.from_list("g", ["#c3cad1", "#f0a35e", "#c8553d", "#6d1a12"]))
    a.add_collection(m)
    a.autoscale(); a.set(aspect=1.55, xticks=[], yticks=[]); a.spines[:].set_visible(False); a.set_title(title, loc="left", fontsize=11)
for k, (_, _, p, q) in enumerate(X.LINKS):
    ax[1].plot([p[0], q[0]], [p[1], q[1]], color="#2e6f95", lw=1.2, ls="--", label="HVDC links assumed in the second case" if k == 0 else None)
ax[1].legend(frameon=False, fontsize=8, loc="lower left")
fig.colorbar(m, ax=ax, shrink=.6, label="% of the hours above the limit before redispatch")
fig.savefig(D.ROOT / "figures/v03_lines.png", dpi=160)
