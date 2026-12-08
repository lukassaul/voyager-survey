"""Build analysis-ready tables from the raw cache.

Outputs (data/tables/):
  v{1,2}_hourly   COHO merged hourly + derived quantities + regime label
  v{1,2}_daily    daily means of the hourly table, joined with daily means of
                  every other fetched dataset (columns prefixed by dataset tag)
  coverage        fraction of valid samples per dataset-column per year
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from voyager import analysis as A, catalog, hapi  # noqa: E402

MP = 1.67262192e-27
KB = 1.380649e-23
MU0 = 4e-7 * np.pi


def derive(h):
    h = h.copy()
    if {"protonDensity", "V"} <= set(h):
        h["Pdyn_nPa"] = MP * h.protonDensity * 1e6 * (h.V * 1e3) ** 2 * 1e9
    if {"protonDensity", "protonTemp"} <= set(h):
        h["Pth_nPa"] = h.protonDensity * 1e6 * KB * h.protonTemp * 1e9
    if "ABS_B" in h:
        h["PB_nPa"] = (h.ABS_B * 1e-9) ** 2 / (2 * MU0) * 1e9
        if "Pth_nPa" in h:
            h["beta_p"] = h.Pth_nPa / h.PB_nPa
    if {"heliocentricDistance", "heliographicLatitude", "ABS_B"} <= set(h):
        V = h["V"].fillna(400.0) if "V" in h else 400.0
        h["B_parker"] = A.parker_B(h.heliocentricDistance, h.heliographicLatitude, V)
        h["B_over_parker"] = h.ABS_B / h.B_parker
    if {"BR", "BT"} <= set(h):
        # spiral angle in RT plane, and sector polarity (sign of BR relative to spiral)
        h["phi_B_deg"] = np.degrees(np.arctan2(h.BT, h.BR)) % 360
        h["polarity"] = np.sign(h.BR - h.BT)   # +1 ~ outward-spiral, -1 ~ inward
    crs = sorted([c for c in h if c.endswith("_CRS")], key=lambda c: int(c[10:-4]))
    if crs:
        # proxies; check channel energies in the COHO docs before quoting physics
        pos = h[crs].where(h[crs] > 0)          # zeros are dropouts, not flux
        h["CRS_low"] = pos[crs[:4]].mean(axis=1)    # ACR/low-energy dominated
        h["CRS_high"] = pos[crs[-4:]].mean(axis=1)  # GCR dominated
    return h


tag = lambda i: (i.replace("VOYAGER-", "V").replace("VOYAGER", "V").replace("@", "_")
                 .replace("_MERGED_MAG_PLASMA", ""))
raw = hapi.DATA_DIR / "raw"
cov_rows = []

for sc in (1, 2):
    coho = f"VOYAGER{sc}_COHO1HR_MERGED_MAG_PLASMA"
    h = hapi.load_cached(coho)
    # outer-heliosphere focus: drop encounter windows and the inner (r < MIN_R_AU) cruise
    enc = catalog.encounter_mask(sc, h.index)
    inner = h["heliocentricDistance"] < catalog.MIN_R_AU
    num = h.columns.drop("heliocentricDistance")
    h.loc[enc | inner, num] = np.nan
    print(f"V{sc}: masked {enc.sum()} encounter + {inner.sum()} inner (<{catalog.MIN_R_AU} AU) hours")
    h = derive(h)
    h["regime"] = catalog.regime(sc, h.index)
    hapi.save_table(h, f"v{sc}_hourly")
    print(f"V{sc} hourly: {h.shape}")

    daily = A.resample(h.drop(columns="regime"), "1D", min_count=6)
    for d in catalog.DATASETS:
        if d.sc != sc or d.id == coho or d.priority > 2:
            continue
        if not (raw / d.id.replace("@", "_at_")).exists():
            continue
        print(f"  reading {d.id} ...", flush=True)
        df = hapi.load_cached(d.id).select_dtypes("number")
        if df.empty:
            continue
        c = A.coverage(df, "YS")
        for col in c:
            for yr, v in c[col].items():
                cov_rows.append((d.id, col, yr.year, v))
        df.loc[catalog.encounter_mask(sc, df.index)] = np.nan
        dd = A.resample(df, "1D").add_prefix(tag(d.id) + ":")
        daily = daily.join(dd, how="outer")
        print(f"  + {d.id}: {df.shape[1]} cols")
    daily["regime"] = catalog.regime(sc, daily.index)
    hapi.save_table(daily, f"v{sc}_daily")
    print(f"V{sc} daily: {daily.shape}")

hapi.save_table(pd.DataFrame(cov_rows, columns=["dataset", "column", "year", "frac"])
                .set_index("dataset"), "coverage")
