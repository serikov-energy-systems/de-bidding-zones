"""Figure of the short report: 4 h changes over the day, return levels, inertia against renewable output."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from bzones import operation as O
from run_operation import OUT, RAW, ROOT, SYSTEMS

C = {"2024": "#4c566a", "2030_base": "#c8553d", "2030_high_demand": "#e0a458"}
L = {"2024": "2024", "2030_base": "2030", "2030_high_demand": "2030, hohe Last"}
base = pd.read_parquet(RAW / "weather_years_de.parquet").astype(float)
f = {s.name: O.hourly(base, s) for s in SYSTEMS}
fig, ax = plt.subplots(1, 3, figsize=(11, 3.3), constrained_layout=True)
for n in ("2024", "2030_base"):
    g = f[n].ramp4.groupby(f[n].index.hour)
    ax[0].fill_between(range(24), g.quantile(.01) / 1e3, g.quantile(.99) / 1e3, color=C[n], alpha=.3, lw=0)
    ax[0].plot(range(24), g.median() / 1e3, color=C[n], label=L[n])
ax[0].set(xlabel="Stunde (UTC), Ende des Zeitraums", ylabel="Änderung in 4 h (GW)", title="Residuallast: Median und 1-99 %")
ax[0].legend(frameon=False)
r = pd.read_csv(OUT / "return_levels.csv").query("quantity=='ramp4_up' and system!='2030_high_demand'")
for i, x in enumerate(r.itertuples()):
    for j, p in enumerate((1, 5, 20)):
        v, lo, hi = getattr(x, f"rl{p}"), getattr(x, f"rl{p}_lo"), getattr(x, f"rl{p}_hi")
        ax[1].errorbar(j + .12 * (2 * i - 1), v / 1e3, [[(v - lo) / 1e3], [(hi - v) / 1e3]], fmt="o", color=C[x.system], capsize=3,
                       label=L[x.system] if j == 0 else None)
ax[1].set(xticks=range(3), xticklabels=["1", "5", "20"], xlabel="Wiederkehrperiode (Jahre)", ylabel="Anstieg in 4 h (GW)", ylim=(0, None),
          title="Extreme Anstiege, 95-%-Intervall")
ax[1].legend(frameon=False)
for n in C:
    k = f[n].kinetic_gws.sort_values(ascending=False).to_numpy()
    ax[2].plot([i / len(k) * 100 for i in range(0, len(k), 500)], k[::500], color=C[n], label=L[n])
ax[2].set(xlabel="Anteil der Stunden (%)", ylabel="Kinetische Energie (GWs)", title="Synchrone Maschinen am Netz", ylim=(0, None))
ax[2].legend(frameon=False)
for a in ax:
    a.spines[["top", "right"]].set_visible(False)
fig.savefig(ROOT / "figures/operation_2030.png", dpi=200)
