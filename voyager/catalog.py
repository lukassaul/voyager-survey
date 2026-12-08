"""Registry of public Voyager datasets served by the CDAWeb HAPI server.

IDs verified against https://cdaweb.gsfc.nasa.gov/hapi/catalog (Nov 2026).
Run `python scripts/00_catalog.py` to re-list everything the server offers and
diff it against this registry, so new releases are not silently missed.

`chunk_days` keeps each HAPI request a manageable size.
"""
from dataclasses import dataclass, field

HAPI_SERVER = "https://cdaweb.gsfc.nasa.gov/hapi"


@dataclass(frozen=True)
class Dataset:
    id: str
    sc: int                 # 1 or 2
    instrument: str         # MAG, PLS, CRS, LECP, PWS, MERGED, TRAJ
    cadence: str            # nominal cadence (informational)
    chunk_days: int         # request size
    priority: int = 1       # 1 = core survey, 2 = extended, 3 = heavy / high-rate
    notes: str = ""
    parameters: tuple = field(default=())   # empty = all parameters


DATASETS = [
    # --- Merged hourly: the backbone of the survey (MAG + PLS + LECP + CRS + position)
    Dataset("VOYAGER1_COHO1HR_MERGED_MAG_PLASMA", 1, "MERGED", "1h", 3650, 1,
            "COHOWeb merged; 1977-2025. Plasma is fill after ~1980 (V1 PLS failure)."),
    Dataset("VOYAGER2_COHO1HR_MERGED_MAG_PLASMA", 2, "MERGED", "1h", 3650, 1,
            "COHOWeb merged; 1977-2025."),
    Dataset("VOYAGER1_HELIO1HR_POSITION", 1, "TRAJ", "1h", 3650, 1),
    Dataset("VOYAGER2_HELIO1HR_POSITION", 2, "TRAJ", "1h", 3650, 1),

    # --- Magnetometer
    Dataset("VOYAGER1_1HR_MAG", 1, "MAG", "1h", 3650, 1),
    Dataset("VOYAGER2_1HR_MAG", 2, "MAG", "1h", 3650, 1),
    Dataset("VOYAGER1_48S_MAG", 1, "MAG", "48s", 365, 2),
    Dataset("VOYAGER2_48S_MAG", 2, "MAG", "48s", 365, 2),
    Dataset("VOYAGER1_48S_MAG-VIM@0", 1, "MAG", "48s", 365, 2, "Interstellar mission era"),
    Dataset("VOYAGER1_48S_MAG-VIM@1", 1, "MAG", "48s", 365, 2, "Interstellar mission era"),
    Dataset("VOYAGER2_48S_MAG-VIM@0", 2, "MAG", "48s", 365, 2, "Interstellar mission era"),
    Dataset("VOYAGER2_48S_MAG-VIM@1", 2, "MAG", "48s", 365, 2, "Interstellar mission era"),
    Dataset("VOYAGER1_10S_MAG@0", 1, "MAG", "9.6s", 60, 3),
    Dataset("VOYAGER1_10S_MAG@1", 1, "MAG", "9.6s", 60, 3),
    Dataset("VOYAGER2_10S_MAG@0", 2, "MAG", "9.6s", 60, 3),
    Dataset("VOYAGER2_10S_MAG@1", 2, "MAG", "9.6s", 60, 3),
    Dataset("VOYAGER1_2S_MAG", 1, "MAG", "1.92s", 15, 3),
    Dataset("VOYAGER2_2S_MAG", 2, "MAG", "1.92s", 15, 3),

    # --- Plasma (V1 PLS effectively ends 1980; V2 runs into the heliosheath to 2018)
    Dataset("VOYAGER1_PLS_HIRES_PLASMA_DATA", 1, "PLS", "~96s", 365, 1),
    Dataset("VOYAGER2_PLS_HIRES_PLASMA_DATA", 2, "PLS", "~96s", 365, 1),
    Dataset("VOYAGER2_PLS_HIRES_PLASMA_DATA_HSH", 2, "PLS", "~96s", 365, 1, "Heliosheath"),
    Dataset("VOYAGER1_PLS_COMPOSITION", 1, "PLS", "var", 365, 2),
    Dataset("VOYAGER2_PLS_COMPOSITION", 2, "PLS", "var", 365, 2),
    Dataset("VOYAGER1_PLS_IONS_L", 1, "PLS", "var", 180, 3),
    Dataset("VOYAGER1_PLS_IONS_M", 1, "PLS", "var", 180, 3),
    Dataset("VOYAGER2_PLS_IONS_L", 2, "PLS", "var", 180, 3),
    Dataset("VOYAGER2_PLS_IONS_M", 2, "PLS", "var", 180, 3),
    Dataset("VOYAGER1_PLS_ELECTRONS_E1", 1, "PLS", "var", 180, 3),
    Dataset("VOYAGER1_PLS_ELECTRONS_E2", 1, "PLS", "var", 180, 3),
    Dataset("VOYAGER2_PLS_ELECTRONS_E1", 2, "PLS", "var", 180, 3),
    Dataset("VOYAGER2_PLS_ELECTRONS_E2", 2, "PLS", "var", 180, 3),

    # --- Energetic particles / cosmic rays
    Dataset("VOYAGER1_CRS_DAILY_FLUX", 1, "CRS", "1d", 3650, 1, "H and He, 3-661 MeV/n; ends 2016"),
    Dataset("VOYAGER-1_LECP_ELEC-BGND-COR-1D", 1, "LECP", "1d", 3650, 1),
    Dataset("VOYAGER-2_LECP_ELEC-BGND-COR-1D", 2, "LECP", "1d", 3650, 1),
    Dataset("VOYAGER-2_LECP_LEV-2-DAILY-AVG", 2, "LECP", "1d", 3650, 1),
    Dataset("VOYAGER-2_LECP_LEV-2-HOURLY-AVG", 2, "LECP", "1h", 730, 2),
    Dataset("VOYAGER-2_LECP_LEV-2-SCAN-AVG", 2, "LECP", "scan", 365, 3),
    Dataset("VOYAGER-2_LECP_LEV-1-RATES", 2, "LECP", "var", 90, 3),

    # --- Plasma waves (density from electron plasma oscillations beyond the heliopause)
    Dataset("VG1_PWS_LR", 1, "PWS", "var", 30, 1, "Dense spectra: small chunks"),
    Dataset("VG2_PWS_LR", 2, "PWS", "var", 30, 1, "Dense spectra: small chunks"),
    Dataset("VG1_PWS_WF@0", 1, "PWS", "waveform", 30, 3, "Very large"),
    Dataset("VG1_PWS_WF@1", 1, "PWS", "waveform", 30, 3, "Very large"),
    Dataset("VG2_PWS_WF@0", 2, "PWS", "waveform", 30, 3, "Very large"),
    Dataset("VG2_PWS_WF@1", 2, "PWS", "waveform", 30, 3, "Very large"),
]

# Known gaps in HAPI coverage, to be pulled from the SPDF file archive or PDS:
#  - Voyager 2 CRS (no HAPI dataset; see spdf.gsfc.nasa.gov/pub/data/voyager/voyager2/particle/crs/)
#  - Voyager 1 CRS after 2016-12 (newer releases at voyager.gsfc.nasa.gov)
#  - Planetary encounter products (PDS PPI: pds-ppi.igpp.ucla.edu/mission/Voyager)
#  - PRA (planetary radio astronomy), LECP V1 level-2 rates
KNOWN_GAPS = [
    "V2 CRS (SPDF file archive voyager2/particle/crs)",
    "V1 CRS after 2016-12 (voyager.gsfc.nasa.gov / CRS team)",
    "Planetary encounters at full resolution (PDS PPI)",
    "PRA radio astronomy (PDS PPI)",
]

# Reference boundary crossings (literature values) used to label epochs
CROSSINGS = {
    1: {"termination_shock": ("2004-12-16", 94.0), "heliopause": ("2012-08-25", 121.6)},
    2: {"termination_shock": ("2007-08-30", 83.7), "heliopause": ("2018-11-05", 119.0)},
}

# Planetary closest approaches (for masking or encounter studies)
ENCOUNTERS = {
    1: {"Jupiter": "1979-03-05", "Saturn": "1980-11-12"},
    2: {"Jupiter": "1979-07-09", "Saturn": "1981-08-26",
        "Uranus": "1986-01-24", "Neptune": "1989-08-25"},
}


# Outer-heliosphere focus: blank out +/- this many days around each closest approach
# (magnetospheric data would otherwise contaminate solar-wind statistics).
# Set to 0 to keep encounters. Also restrict analyses to r >= MIN_R_AU.
ENCOUNTER_MASK_DAYS = 60
MIN_R_AU = 5.0


def encounter_mask(sc, t, days=None):
    """True where t is within +/-days of a planetary closest approach."""
    import numpy as np
    import pandas as pd
    days = ENCOUNTER_MASK_DAYS if days is None else days
    t = pd.DatetimeIndex(t)
    m = np.zeros(len(t), bool)
    for ca in ENCOUNTERS[sc].values():
        ca = pd.Timestamp(ca)
        m |= (t > ca - pd.Timedelta(days=days)) & (t < ca + pd.Timedelta(days=days))
    return m


def select(priority_max=1, sc=None, instrument=None):
    out = [d for d in DATASETS if d.priority <= priority_max]
    if sc:
        out = [d for d in out if d.sc == sc]
    if instrument:
        out = [d for d in out if d.instrument == instrument]
    return out


def regime(sc, t):
    """Return 'supersonic', 'heliosheath' or 'interstellar' for timestamps t."""
    import numpy as np
    import pandas as pd
    t = pd.to_datetime(t)
    ts = pd.Timestamp(CROSSINGS[sc]["termination_shock"][0])
    hp = pd.Timestamp(CROSSINGS[sc]["heliopause"][0])
    return np.where(t < ts, "supersonic", np.where(t < hp, "heliosheath", "interstellar"))
