"""Build a self-contained interactive dashboard: results/dashboard.html (Plotly via CDN)."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from voyager import catalog, hapi  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = hapi.RESULTS_DIR
VARS = ["heliocentricDistance", "heliographicLatitude", "ABS_B", "B_over_parker", "BR", "BT",
        "BN", "V", "protonDensity", "protonTemp", "Pdyn_nPa", "beta_p", "CRS_low", "CRS_high"]


def col(df, c):
    return [None if not np.isfinite(v) else round(float(v), 5) for v in df[c].values] \
        if c in df else []


def csv(name):
    p = OUT / f"{name}.csv"
    return pd.read_csv(p).replace({np.nan: None}).to_dict("records") if p.exists() else []


data = {}
for sc in (1, 2):
    d = hapi.load_table(f"v{sc}_daily")
    d = d[[c for c in VARS if c in d]]
    data[sc] = {"t": d.index.strftime("%Y-%m-%d").tolist(), **{c: col(d, c) for c in d}}

payload = {
    "data": data, "vars": VARS, "crossings": catalog.CROSSINGS,
    "encounters": catalog.ENCOUNTERS,
    "steps": csv("E_step_candidates"), "periods": csv("D_periodicities"),
    "forbush": csv("F_forbush_like_events"), "regime": csv("C_regime_stats"),
    "anomalies": csv("I_anomalies")[:3000],
    "summary": json.loads((OUT / "summary.json").read_text()) if (OUT / "summary.json").exists() else {},
}

html = (ROOT / "dashboard" / "template.html").read_text()
html = html.replace("/*__PAYLOAD__*/null", json.dumps(payload, default=str, separators=(",", ":")))
(OUT / "dashboard.html").write_text(html)
print("wrote", OUT / "dashboard.html", f"{len(html)/1e6:.1f} MB")
