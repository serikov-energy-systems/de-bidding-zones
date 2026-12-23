# Two German bidding zones? Market coupling, redispatch and a nodal benchmark on the open transmission grid

[![tests](https://github.com/serikov-energy-systems/de-bidding-zones/actions/workflows/tests.yml/badge.svg)](https://github.com/serikov-energy-systems/de-bidding-zones/actions/workflows/tests.yml)

What changes if Germany is split into a northern and a southern bidding zone? The study clears the 2024 day-ahead
market in three configurations (one zone; two zones with flow-based capacity calculation; two zones with a static
NTC), runs cost-based redispatch on the 220/380 kV grid after each market, and compares all of them with a nodal
benchmark (DC optimal power flow) on 1,464 sampled hours of 2024, every sixth day so that all weekdays are covered.

Everything is open data and plain linear programming in Python (SciPy with HiGHS): the OpenStreetMap transmission
grid prebuilt for PyPSA-Eur (780 buses, 1,172 lines and transformers), the powerplantmatching fleet in operation
in 2024 mapped to buses, hourly SMARD load, wind and solar, monthly gas, coal and CO2 prices.

## Method

| Step | Implementation |
|---|---|
| Network | DC power flow, nodal PTDF; operational limit 70% of the thermal rating as an N-1 proxy |
| Supply | 2,548 plant groups (bus x technology) with vintage-dependent efficiency and availability; wind and solar distributed by installed capacity per bus |
| Demand | SMARD load distributed by population around 156 DWD stations, each shared by its ten nearest buses |
| Zones | north and south of 51.0 degrees N (sensitivity 50.5 and 51.5): the north holds 45% of the load, 79% of onshore wind and all offshore wind |
| Flow-based | zonal PTDF with generation shift keys (installed capacity), critical branches with a zone-to-zone PTDF difference of 5% or more, reference flow from the one-zone base case, remaining capacity floored at 70% of the limit (minRAM) |
| NTC | static, the 10th percentile of the hourly flow-based capacity in each direction |
| Redispatch | least-cost change of the market schedule that removes every overload: up-regulation paid at marginal cost, down-regulation saves it, extra curtailment of wind and solar compensated at 60 EUR/MWh |
| Nodal benchmark | least-cost dispatch respecting every branch limit (lazy constraint generation) |

## Results (2024 sample, scaled to a year)

| | one zone | two zones, flow-based | two zones, static NTC |
|---|---|---|---|
| redispatch up-regulation (TWh) | 31.0 | 28.4 | 31.5 |
| extra curtailment in redispatch (TWh) | 3.6 | 3.5 | 3.1 |
| redispatch cost (million EUR) | 899 | 771 | 564 |
| congestion rent between the zones (million EUR) | | 612 | 980 |
| load-weighted price north / south (EUR/MWh) | 93.6 | 90.1 / 97.1 | 86.7 / 100.3 |
| hours with a price difference above 1 EUR/MWh | | 45% | 68% |
| generation cost after redispatch vs nodal optimum | +0.03% | +0.05% | +0.17% |

**1. The north wants to export more than the grid carries.** In the one-zone market the north exports a median
10.5 GW to the south (90th percentile 16.1 GW). The flow-based domain allows a median 11.0 GW (10th percentile
8.7 GW) and binds in 48% of the hours.

**2. A split prices wind.** The price difference correlates with wind output (0.62): 1.6 EUR/MWh on average when
wind is below 10 GW, 27.8 EUR/MWh above 30 GW. Redispatch doubles in windy hours as well (6.5 GW against 3.1 GW of
up-regulation on average).

**3. A split moves money more than it saves resources.** With ideal cost-based redispatch, the one-zone market
reaches the nodal optimum within 0.03% of generation cost: redispatch is itself a nodal optimisation started from
the market schedule. The split cannot improve on that in this model; it changes who pays. Redispatch cost
(socialised through network tariffs) falls by 14% with flow-based coupling and by 37% with a static NTC, a
congestion rent of 0.6 to 1.0 billion EUR appears, and southern consumers pay 7 to 14 EUR/MWh more than northern
ones. A conservative static NTC suppresses more trade than the flow-based domain and raises total generation cost
slightly (+0.14%). The model test suite checks the underlying identity on a toy network: perfect redispatch after a
copper-plate market costs exactly as much as the nodal optimum.

**4. Where the border lies matters.**

| border | price difference (mean) | hours with a difference | redispatch up-regulation | redispatch cost |
|---|---|---|---|---|
| 50.5 degrees N | 12.7 EUR/MWh | 78% | 36.6 TWh (one zone: 31.5) | 591 (one zone: 898) million EUR |
| 51.0 degrees N | 6.3 EUR/MWh | 45% | 28.4 TWh (one zone: 31.0) | 771 (one zone: 899) million EUR |
| 51.5 degrees N | 7.5 EUR/MWh | 26% | 30.5 TWh (one zone: 31.5) | 708 (one zone: 898) million EUR |

(50.5 and 51.5 on every twelfth day.) A border drawn south of the main bottlenecks cuts redispatch cost but raises
its volume, because the zonal market now creates flows the grid inside the zones cannot carry.

![Results](figures/study_results.png)

## Model quality and what the checks found

- **Automated tests** (`tests/`): PTDF against the DC power flow equations, power balance at every bus, zonal
  PTDF as the GSK-weighted nodal PTDF, market prices equal to marginal cost, price separation under a binding
  constraint, the 70% minRAM floor, redispatch removing overloads, and the redispatch = nodal identity.
- **Load distribution:** with each station's load on its three nearest buses, some 220 kV stub buses carried over
  400 MW and overloaded their only lines whatever the dispatch (the 110 kV network that spreads urban load is not
  modelled). From ten buses on, every overload is solvable by redispatch except below.
- **Sampling:** a first run on every seventh day sampled only Wednesdays (higher load and prices; SMARD mean 92
  instead of 79 EUR/MWh). The study now samples every sixth day.
- **Residual overloads:** in 35 of 1,464 hours (2.4%), all at high load and low wind (for example 4 December 2024),
  redispatch cannot remove the last 52 MW at most. The model has no grid reserve plants and no imports, which cover
  such hours in reality.
- **Prices:** Germany is an island here, so model prices are higher than SMARD (mean 93 vs 79 EUR/MWh, hourly
  correlation 0.77); the comparison between configurations is the result, not the price level.

![Grid and zones](figures/grid_zones.png)

## v0.2: which hours of 2030 are hard to operate?

Two-page report in German: [`docs/kurzbericht`](docs/kurzbericht/Kurzbericht_Systembetrieb_2030.pdf). The 2024 system and two
2030 systems (115 GW onshore, 30 GW offshore, 215 GW solar DC, coal on the KVBG path, 3 million more heat pumps, with and without
100 TWh of extra flat demand, both assumed) run through the hourly weather of 1991-2025. A fixed merit order decides which
synchronous machines are on line and how much kinetic energy they store.

| | 2024 | 2030 | 2030, high demand |
|---|---|---|---|
| 4 h rise of residual load, 1-year level (GW, 95% interval) | 43 (43 to 44) | 85 (84 to 86) | same |
| 4 h rise, 20-year level (GW) | 51 (48 to 54) | 100 (94 to 107) | same |
| hours per year above the 2024 99% quantile of 4 h rises | 88 | 883 | 883 |
| kinetic energy, median (GWs) | 188 | 49 | 122 |
| hours per year below the 2024 5% quantile of kinetic energy (29 GWs) | 454 | 2,522 | 1,789 |
| both within the next 4 h, hours per year | 38 | 356 | 306 |
| own 5% lowest inertia followed by own 5% largest rise, against independence | 4.7 (4.5 to 5.0) | 2.9 (2.8 to 3.1) | 3.7 (3.5 to 4.0) |

Validation against SMARD (`results/operation/validation.csv`): residual load correlation 0.97 in 2024 and 2025, mean absolute error
2.6 and 2.8 GW; 4 h change correlation 0.96, 99% quantile 28.9 GW modelled and 29.5 GW observed in 2024 (34.8 and 35.9 GW in 2025,
so large rises are slightly underestimated). Part of 2024 and 2025 was used to fit the weather-to-power and load models.

**Threshold.** With the first threshold (99.5% quantile) the fitted distribution ended below the largest value in the data. Four
thresholds and two estimators were compared with the 35 annual maxima (`threshold_check.csv`); the 99.9% quantile reproduces them.

**Limits.** Island without trade, storage and flexible demand, all of which dampen the rises; pumped storage not counted as inertia.
Stored energy only, never frequency or dynamic stability. Inertia constants of 3 to 5 s, a 70% loading of machines on line, constant
biomass output and the added demand are assumed. Line loading and redispatch follow in v0.3.

```
python scripts/run_operation.py     # about 15 s; writes results/operation and a DuckDB database (not stored in git)
python scripts/plot_operation.py
```

## v0.3: line loading and redispatch in 2024 and 2030

200 hours were drawn from the weather and demand of 2024 in 20 strata (wind output by residual demand), not only the hard ones, and
scaled to the year; intervals come from drawing hours again inside the strata. Each hour runs through the one-zone market, the DC power
flow on 780 buses and the redispatch LP. The 2030 systems are those of v0.2 with every site scaled by the same factor. The last two
columns of 2030 add five HVDC links of 2 GW each (assumed to be in operation, places approximate; `src/bzones/lines.py`).

| | 2024 | 2030 | 2030 with HVDC | 2030, high demand | the same with HVDC |
|---|---|---|---|---|---|
| Redispatch, up plus down, TWh (95% interval) | 67 (63 to 71) | 102 (96 to 107) | 71 (66 to 76) | 131 (126 to 137) | 83 (78 to 88) |
| of it renewables curtailed, TWh | 3 | 44 | 33 | 50 | 36 |
| Cost in the model, bn EUR | 1.0 | 5.9 | 3.8 | 8.0 | 4.9 |
| Lines above the limit in more than 10% of the hours before redispatch, of 1,019 | 52 | 159 | same | 200 | same |
| of these in the eastern control area, of 184 | 4 | 10 | same | 11 | same |
| Sampled hours with an overload that redispatch cannot remove, of 200 | 6 | 5 | 5 | 40 | 40 |

![Lines](figures/v03_lines.png)

- **The level is too high.** For 2024 the Bundesnetzagentur reports 30.3 TWh (provisional, reductions plus increases, with grid reserve
  and countertrading); the model gives 2.2 times as much. The main study with 1,464 hours gives 62 TWh in the same count, so the sample is
  not the reason. Likely reasons, not tested one by one: no trade with neighbours, one national profile for wind and sun, a fixed 70% limit
  instead of an outage calculation, no switching or phase shifters. The comparison between cases is the result, not the level.
- **From 2024 to 2030** the volume grows by about half. Curtailed wind and sun account for all of the growth, while plants are turned down
  less than in 2024. Overloads concentrate on the lines from the North Sea coast to the Ruhr area. The eastern control area (grey in the map)
  has few critical lines: a pair of 380 kV lines of 78 km is above the limit in about a third of the hours in both years, and a short 220 kV
  line in about two thirds.
- **Five links** reduce the volume by 30% and the cost by 36% (with high demand by 36% and 39%). They are steered at no cost by the same LP, which is
  the best case.

**Fast screening against the full calculation** (`results/lines/screening.csv`). A merit order without a solver plus the PTDF matrix finds 99% of the
overloads of 2024 and 95% of 2030 (false alarms 0.4% and 11%) in 0.03 s per hour instead of 0.9 and 2.0 s. A linear regression of each line flow
on national load, wind and sun, fitted on 1,000 other hours, finds 78% and 89% (false alarms 14% and 15%) in below 1 ms. Both also give a rough
redispatch volume from the sum of overloads: the mean error on hours not used in the fit is 31% and 46% of the mean volume in 2024 and 22% and
24% in 2030. The fast methods are fit to choose hours for the full calculation, not to replace it.

Checks: the balance of every bus closes to 1e-8 MW in all 1,000 runs. Limits: capacity of 2030 grows where it stands today; coal is reduced
everywhere by the same share; renewables that the market already curtailed (80 TWh in 2030, an island without storage and trade) are not called back in
redispatch, which raises its cost. 2030 uses the weather of 2024 only.

```
python scripts/run_lines.py 4       # about 10 minutes
python scripts/plot_lines.py
```

## Limitations (v0.1)

Island model (no imports, exports or neighbouring flows, which matter a great deal for German flow-based
coupling); no unit commitment, ramping, storage or demand response; wind and solar distributed by capacity with
one national profile (no regional weather); no N-1 security analysis (70% loading as a proxy); renewable
compensation set at 60 EUR/MWh; latitude borders instead of the configurations of the official bidding zone review;
OpenStreetMap line ratings. The study shows mechanisms and orders of magnitude, not a forecast of a real split.

## Run it

```
python -m venv .venv && .venv/Scripts/activate
pip install -e ".[test]"
pytest -q
python scripts/run_study.py --every 6 --name main          # about 1.5 hours (PYTHONPATH=src)
python scripts/run_study.py --every 12 --split 50.5 --name split_50_5
python scripts/plot_results.py
```

## Data

| Data | Source | Licence |
|---|---|---|
| 35 weather years, hourly (v0.2) | ERA5 through the load and weather-to-power models of [de-power-adequacy](https://github.com/serikov-energy-systems/de-power-adequacy) | Copernicus, CC BY 4.0 |
| Installed capacity (v0.2) | Energy-Charts, Fraunhofer ISE | CC BY 4.0 |
| Inertia constants (v0.2) | chosen inside the ranges of the ERCOT inertia primer (2018) | assumed |
| Transmission grid | Prebuilt Electricity Network for PyPSA-Eur based on OpenStreetMap Data, v0.7 (Xiong et al.), Zenodo 18619025 | ODbL |
| Power plants | powerplantmatching (PyPSA) | open licences of its sources |
| Hourly load, wind, solar and day-ahead price 2024 | Bundesnetzagentur, SMARD | CC BY 4.0 |
| Population weights | around DWD stations, as in de-windstorm-risk | derived |
| Gas, coal and CO2 prices, monthly | World Bank, ECB and EEX public series | public |
