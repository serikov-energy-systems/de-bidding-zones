import numpy as np
import pandas as pd
import pytest

from bzones import operation as O


def base(n=8760, seed=0):
    rng = np.random.default_rng(seed)
    i = pd.date_range("2001-01-01", periods=n, freq="h", tz="UTC")
    return pd.DataFrame({"load": 50000 + 8000 * rng.normal(size=n), "hp_per_pump": 0.0005, "hydro": 1500.0,
                         "cf_onshore": rng.uniform(0, .8, n), "cf_offshore": rng.uniform(0, .9, n),
                         "cf_solar": rng.uniform(0, .6, n)}, index=i)


S = O.System("t", 60000, 9000, 90000, 15000, 15000, 35000, 9000)


def test_synchronous_and_inverter_output_cover_the_load():
    d = O.hourly(base(), S)
    served = d.load - d.unserved_island
    ke_min = (3 * 9000 * O.BIOMASS_CF + 3 * 1500) / .63 / 1000
    assert (d.kinetic_gws >= ke_min - 1e-9).all()
    assert d.inverter_share.between(0, 1).all()
    assert (served > 0).all()


def test_more_renewables_never_raise_kinetic_energy():
    b = base()
    more = O.System("m", 115000, 30000, 200000, 15000, 15000, 35000, 9000)
    assert (O.hourly(b, more).kinetic_gws <= O.hourly(b, S).kinetic_gws + 1e-9).all()


def test_ramps_do_not_cross_gaps():
    b = base().drop(base().index[100:110])
    d = O.hourly(b, S)
    assert np.isnan(d.ramp1.iloc[100]) and d.ramp4.iloc[100:104].isna().all()


def test_gpd_return_level_recovers_known_distribution():
    from scipy.stats import genpareto
    p = 10 + genpareto.rvs(-0.1, scale=2, size=20000, random_state=1)
    xi, sigma, lev = O.gpd_levels(p, 10, 1000, [10])
    assert xi == pytest.approx(-0.1, abs=0.03)
    assert lev[0] == pytest.approx(10 + genpareto.ppf(1 - 1 / 200, -0.1, scale=2), rel=0.02)


def test_coincidence_is_one_for_independent_events():
    rng = np.random.default_rng(3)
    i = pd.date_range("1991-01-01", periods=8760 * 10, freq="h")
    r = O.coincidence(pd.Series(rng.random(len(i)) < .05, i), pd.Series(rng.random(len(i)) < .05, i), n_boot=200)
    assert r["ratio_lo"] < 1 < r["ratio_hi"]
