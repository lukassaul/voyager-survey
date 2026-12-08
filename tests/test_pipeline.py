"""End-to-end check on synthetic data: build -> analyze -> dashboard, and recovery of injected signals."""
import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def run(script, env):
    subprocess.run([sys.executable, str(ROOT / script)], check=True, env=env, cwd=ROOT)


def test_pipeline(tmp_path):
    env = {**os.environ, "VOYAGER_DATA": str(tmp_path / "data"),
           "VOYAGER_RESULTS": str(tmp_path / "results"), "VOYAGER_NSURR": "5"}
    for s in ["tests/make_synthetic.py", "scripts/02_build.py",
              "scripts/03_analyze.py", "scripts/04_dashboard.py"]:
        run(s, env)
    res = tmp_path / "results"
    S = json.loads((res / "summary.json").read_text())

    assert abs(S["radial_fits"]["protonDensity_v2"]["k"] + 2.0) < 0.05
    assert abs(S["radial_fits"]["protonTemp_v2"]["k"] + 0.5) < 0.05
    for k, v in S["crossing_recovery"].items():
        assert v["nearest_step_days"] <= 3, k
    fd = pd.read_csv(res / "F_forbush_like_events.csv")
    assert len(fd) == 6
    per = pd.read_csv(res / "D_periodicities.csv")
    v = per[(per["var"] == "V") & per.significant]
    assert ((v.period_days > 24) & (v.period_days < 28)).any()
    assert (res / "dashboard.html").stat().st_size > 1e5
