"""Minimal, dependency-light HAPI client with chunking, retries and a disk cache.

Only needs requests + numpy + pandas. Data is cached per chunk under
data/raw/<DATASET>/<start>_<stop>.csv.gz so interrupted runs resume.
"""
from __future__ import annotations

import io
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from .catalog import HAPI_SERVER

import os
DATA_DIR = Path(os.environ.get("VOYAGER_DATA", Path(__file__).resolve().parents[1] / "data"))
RESULTS_DIR = Path(os.environ.get("VOYAGER_RESULTS", Path(__file__).resolve().parents[1] / "results"))
SESSION = requests.Session()
SESSION.headers["User-Agent"] = "voyager-survey/0.1 (research; HAPI client)"


def _get(url, params, retries=5, timeout=300):
    for k in range(retries):
        try:
            r = SESSION.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                return r
            # HAPI 1201 = no data in interval; servers send it as 200 or 404
            if r.status_code == 404 and "1201" in r.text:
                return None
            if r.status_code in (400, 404):
                raise RuntimeError(f"{r.status_code} {r.url}\n{r.text[:500]}")
        except (requests.ConnectionError, requests.Timeout) as e:
            err = e
        time.sleep(2 ** k)
    raise RuntimeError(f"failed after {retries} tries: {url} {params}")


def catalog(server=HAPI_SERVER):
    return [c["id"] for c in _get(f"{server}/catalog", {}).json()["catalog"]]


def info(dataset, server=HAPI_SERVER, cache=True):
    p = DATA_DIR / "info" / f"{dataset.replace('@', '_at_')}.json"
    if cache and p.exists():
        return json.loads(p.read_text())
    j = _get(f"{server}/info", {"id": dataset}).json()
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(j, indent=1))
    return j


def columns_for(meta, parameters=()):
    """Expand HAPI parameter list into flat CSV column names and fill values."""
    cols, fills, units = [], {}, {}
    params = meta["parameters"]
    if parameters:
        keep = {"Time", *parameters}
        params = [p for p in params if p["name"] in keep or p is meta["parameters"][0]]
    for p in params:
        size = p.get("size", [1])
        n = int(np.prod(size)) if p["type"] != "isotime" else 1
        names = [p["name"]] if n == 1 else [f"{p['name']}_{i}" for i in range(n)]
        for nm in names:
            cols.append(nm)
            fills[nm] = p.get("fill")
            units[nm] = p.get("units")
    return cols, fills, units


def _parse_csv(text, cols, fills):
    if not text.strip():
        return pd.DataFrame(columns=cols)
    df = pd.read_csv(io.StringIO(text), header=None, names=cols, low_memory=False)
    tcol = cols[0]
    df[tcol] = pd.to_datetime(df[tcol].str.rstrip("Z"), errors="coerce", format="ISO8601")
    df = df.rename(columns={tcol: "time"}).set_index("time")
    for c in df.columns:
        df[c] = pd.to_numeric(df[c], errors="coerce")
        f = fills.get(c)
        if f not in (None, "null"):
            f = float(f)
            bad = np.isclose(df[c], f, rtol=1e-6)
            if abs(f) >= 1e30:
                bad |= df[c].abs() >= 0.99 * abs(f)
            df.loc[bad, c] = np.nan
    return df


def fetch(dataset, start=None, stop=None, chunk_days=365, parameters=(),
          server=HAPI_SERVER, verbose=True):
    """Download (or load from cache) a dataset over [start, stop)."""
    meta = info(dataset, server)
    start = pd.Timestamp(start or meta["startDate"].rstrip("Z"))
    stop = pd.Timestamp(stop or meta["stopDate"].rstrip("Z"))
    # trajectory datasets carry predicted ephemeris to 2099: never fetch the future
    stop = min(stop, pd.Timestamp.now().normalize())
    cols, fills, _ = columns_for(meta, parameters)
    outdir = DATA_DIR / "raw" / dataset.replace("@", "_at_")
    outdir.mkdir(parents=True, exist_ok=True)

    frames, t0 = [], start
    while t0 < stop:
        t1 = min(t0 + pd.Timedelta(days=chunk_days), stop)
        f = outdir / f"{t0:%Y%m%d}_{t1:%Y%m%d}.csv.gz"
        if f.exists():
            df = pd.read_csv(f, index_col=0, parse_dates=True)
        else:
            q = {"id": dataset, "time.min": f"{t0:%Y-%m-%dT%H:%M:%SZ}",
                 "time.max": f"{t1:%Y-%m-%dT%H:%M:%SZ}", "format": "csv"}
            if parameters:
                q["parameters"] = ",".join(parameters)
            r = _get(f"{server}/data", q)
            df = _parse_csv(r.text if r is not None else "", cols, fills)
            df.to_csv(f, compression="gzip")
            if verbose:
                print(f"  {dataset} {t0:%Y-%m-%d}..{t1:%Y-%m-%d}: {len(df)} rows")
        frames.append(df)
        t0 = t1
    frames = [x for x in frames if len(x)]
    if not frames:
        return pd.DataFrame(columns=cols[1:])
    out = pd.concat(frames).sort_index()
    return out[~out.index.duplicated()]


def load_cached(dataset):
    """Read whatever chunks of `dataset` are on disk. Never touches the network."""
    d = DATA_DIR / "raw" / dataset.replace("@", "_at_")
    files = sorted(d.glob("*.csv.gz")) if d.exists() else []
    frames = [pd.read_csv(f, index_col=0, parse_dates=True) for f in files]
    frames = [x for x in frames if len(x)]
    if not frames:
        return pd.DataFrame()
    out = pd.concat(frames).sort_index()
    out.index = pd.to_datetime(out.index, errors="coerce", format="ISO8601")
    out = out[out.index.notna() & (out.index <= pd.Timestamp.now())]
    return out[~out.index.duplicated()]


def save_table(df, name):
    p = DATA_DIR / "tables"
    p.mkdir(parents=True, exist_ok=True)
    try:
        df.to_parquet(p / f"{name}.parquet")
    except Exception:
        df.to_csv(p / f"{name}.csv.gz", compression="gzip")


def load_table(name):
    p = DATA_DIR / "tables"
    if (p / f"{name}.parquet").exists():
        return pd.read_parquet(p / f"{name}.parquet")
    return pd.read_csv(p / f"{name}.csv.gz", index_col=0, parse_dates=True)
