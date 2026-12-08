"""Write a synthetic COHO-like cache into data/ so the pipeline runs offline.

Physics is cartoonish but structured: Parker-like |B| falloff, 26-day and 11-yr
modulation, GCR step-ups at the heliopause, ACR peak at the termination shock,
injected Forbush decreases. Used by tests/test_pipeline.py to check that the
analyses recover what was injected.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from voyager import catalog, hapi  # noqa: E402

FORBUSH = {1: ["1991-06-20", "2001-04-10", "2005-01-25"], 2: ["1991-07-01", "2003-11-20", "2010-03-01"]}


def build(sc, seed=0):
    rng = np.random.default_rng(seed + sc)
    t = pd.date_range("1977-09-01", "2025-06-30", freq="1h")
    yrs = (t - t[0]).total_seconds().values / 3.156e7
    v_au = 3.6 if sc == 1 else 3.3
    r = 1 + v_au * yrs
    lat = np.full(len(t), 30.0 if sc == 1 else -30.0) * np.clip(yrs / 15, 0, 1)
    cyc = np.sin(2 * np.pi * yrs / 11.0)
    rot = np.sin(2 * np.pi * (t - t[0]).total_seconds().values / 86400 / 26.0)
    ts, hp = (pd.Timestamp(catalog.CROSSINGS[sc][k][0]) for k in ("termination_shock", "heliopause"))
    reg = np.where(t < ts, 0, np.where(t < hp, 1, 2))

    V = 430 + 60 * rot + 20 * rng.standard_normal(len(t))
    V[reg >= 1] = 150 + 10 * rng.standard_normal((reg >= 1).sum())
    from voyager.analysis import parker_B
    B = parker_B(r, lat, V.clip(100)) * (1 + .3 * cyc) * np.exp(.25 * rng.standard_normal(len(t)))
    B[reg == 1] *= 2.0
    B[reg == 2] = 0.48 * np.exp(.03 * rng.standard_normal((reg == 2).sum()))
    n = 7 / r ** 2 * np.exp(.3 * rng.standard_normal(len(t)))
    n[reg == 1] *= 2.5
    T = 1e5 * r ** -0.5 * np.exp(.3 * rng.standard_normal(len(t)))

    gcr = (1 + .05 * r / 10) * (1 - .25 * cyc) * (1 + .01 * rot)
    gcr[reg == 2] *= 1.3
    acr = (0.2 + r / 94) * (1 - .4 * cyc)
    acr[reg >= 1] *= 2.0
    acr[reg == 2] *= 0.02
    for d in FORBUSH[sc]:
        dd = (t - pd.Timestamp(d)).total_seconds().values / 86400
        gcr *= 1 - 0.15 * np.where(dd >= 0, np.exp(-np.clip(dd, 0, None) / 15), 0)
        B *= 1 + 1.5 * np.exp(-(dd / 3) ** 2)
    gcr *= np.exp(.01 * rng.standard_normal(len(t)))
    acr *= np.exp(.05 * rng.standard_normal(len(t)))

    if sc == 1:   # V1 PLS died ~1980
        dead = t > pd.Timestamp("1980-11-15")
        V[dead] = n[dead] = T[dead] = np.nan
    else:         # V2 PLS until 2018-11
        dead = t > pd.Timestamp("2018-11-05")
        V[dead] = n[dead] = T[dead] = np.nan
    # random data gaps (tracking)
    gap = rng.random(len(t)) < 0.3
    B[gap] = np.nan

    phi = np.arctan(2.865e-6 * r * 1.496e8 / np.where(np.isfinite(V), V, 400))
    sgn = np.sign(rot + .1)
    df = pd.DataFrame({
        "heliocentricDistance": r, "heliographicLatitude": lat, "heliographicLongitude": 0.0,
        "ABS_B": B, "F": B, "BR": sgn * B * np.cos(phi), "BT": -sgn * B * np.sin(phi), "BN": 0.1 * B,
        "V": V, "elevAngle": 0.0, "azimuthAngle": 0.0, "protonDensity": n, "protonTemp": T,
        "protonFlux1_LECP": acr * 10, "protonFlux2_LECP": acr * 3, "protonFlux3_LECP": acr,
        **{f"protonFlux{i}_CRS": (acr * (5 - i) if i <= 4 else gcr * 1e-3) for i in range(1, 16)},
    }, index=t)
    df.index.name = "time"
    return df


def write(sc):
    ds = f"VOYAGER{sc}_COHO1HR_MERGED_MAG_PLASMA"
    df = build(sc)
    meta = {"startDate": f"{df.index[0]:%Y-%m-%dT%H:%M:%SZ}", "stopDate": f"{df.index[-1]:%Y-%m-%dT%H:%M:%SZ}",
            "parameters": [{"name": "Time", "type": "isotime"}] +
                          [{"name": c, "type": "double", "fill": "-1.0E31"} for c in df]}
    p = hapi.DATA_DIR / "info" / f"{ds}.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(meta))
    out = hapi.DATA_DIR / "raw" / ds
    out.mkdir(parents=True, exist_ok=True)
    start, stop = pd.Timestamp(meta["startDate"][:-1]), pd.Timestamp(meta["stopDate"][:-1])
    t0 = start
    while t0 < stop:
        t1 = min(t0 + pd.Timedelta(days=3650), stop)
        df[t0:t1 - pd.Timedelta("1ns")].to_csv(out / f"{t0:%Y%m%d}_{t1:%Y%m%d}.csv.gz", compression="gzip")
        t0 = t1
    print("synthetic", ds, df.shape)


if __name__ == "__main__":
    for sc in (1, 2):
        write(sc)
