# voyager-survey

A systematic survey of public Voyager 1 & 2 data, focused on the **outer heliosphere**:
outer solar wind, termination shock, heliosheath, heliopause, and the very local
interstellar medium (VLISM). Planetary encounter windows (±60 d around closest approach)
and the inner cruise (r < 5 AU) are masked by default (`voyager/catalog.py`:
`ENCOUNTER_MASK_DAYS`, `MIN_R_AU`).

## Quick start

```bash
pip install -r requirements.txt
python scripts/00_catalog.py            # list all Voyager datasets on CDAWeb HAPI; flags new ones
python scripts/01_fetch.py              # core datasets (~hundreds of MB); resumable
python scripts/01_fetch.py --priority 2 # + 48 s MAG (incl. VIM era), PLS composition, hourly LECP
python scripts/02_build.py              # analysis tables -> data/tables/
VOYAGER_NSURR=500 python scripts/03_analyze.py   # full analysis -> results/
python scripts/04_dashboard.py          # results/dashboard.html (self-contained)
```

Offline sanity check (synthetic data with known signals injected):

```bash
pytest -q tests/        # writes to a temp dir, never touches data/
```

Environment variables: `VOYAGER_DATA` (cache, default `./data`), `VOYAGER_RESULTS`
(default `./results`), `VOYAGER_NSURR` (Lomb–Scargle surrogate count, default 30).

## Data sources

All via the CDAWeb HAPI server (`https://cdaweb.gsfc.nasa.gov/hapi`), CSV, no CDF libs needed.
The backbone is **COHOWeb merged hourly** (`VOYAGERn_COHO1HR_MERGED_MAG_PLASMA`, 1977–2025):
position, |B|, RTN B, V, n, T, 3 LECP and 15 CRS proton channels. Every other registered
dataset is daily-averaged and joined column-wise into `vN_daily`.

| Instrument | Datasets | Notes |
|---|---|---|
| MAG | 1 h, 48 s, 48 s VIM, 9.6 s, 1.92 s | high rates are priority 3 |
| PLS | hi-res moments (V2 also heliosheath `_HSH`), composition, L/M ions, E1/E2 electrons | V1 PLS ends 1980 |
| CRS | V1 daily H/He flux (to 2016-12) | **V2 CRS not on HAPI** |
| LECP | V1/V2 bkg-corrected electrons, V2 level-2 daily/hourly/scan | |
| PWS | low-rate spectra, waveforms | LR gives VLISM density via f_pe |

**Gaps to fill from file archives / PDS** (listed in `catalog.KNOWN_GAPS`): V2 CRS
(SPDF `voyager2/particle/crs`), V1 CRS after 2016, PRA.

## Analyses (`scripts/03_analyze.py`)

| | Analysis | Output |
|---|---|---|
| A | Coverage by variable/year | `fig/A_coverage.png` |
| B | Radial profiles & power-law fits (supersonic wind, r ≥ 5 AU); \|B\| vs Parker | `B_radial_*.csv`, `summary.json` |
| C | Per-regime stats (supersonic / heliosheath / interstellar) | `C_regime_stats.csv` |
| D | Lomb–Scargle per variable per regime + shuffled-surrogate 99% thresholds | `D_periodicities.csv` |
| E | Blind step detection (log daily values), scored against known TS/HP crossings | `E_step_candidates.csv` |
| F | Forbush-like GCR decreases + superposed-epoch of B, V, n, ACR | `F_*.csv` |
| G | ±2 yr windows around each TS/HP crossing | `fig/G_crossings.png` |
| H | V1–V2 lagged cross-correlation (GCR, ACR, \|B\|) | `H_xcorr_*.csv` |
| I | Robust-z anomaly catalog over **every** daily column | `I_anomalies.csv` |
| J | Morlet wavelet spectrograms (GCR, \|B\|) | `fig/J_wavelet_*.png` |
| K | Sector polarity vs distance | `K_polarity_*.csv` |

### Caveats before quoting physics
- `CRS_low` / `CRS_high` are proxies (mean of the first/last 4 COHO CRS channels). Check
  channel energies in the COHOWeb docs and replace with named channels for publication.
- V1 MAG in the VLISM has known offset/calibration issues (Burlaga et al.); treat absolute
  |B| levels there with care and prefer the VIM 48 s product.
- Step-detector and anomaly thresholds (k = 8, |z| > 8) are tuned for recall on synthetic data;
  every candidate needs a manual look.

## Validation on synthetic data
With injected n ∝ r⁻², T ∝ r⁻⁰·⁵, 26-d rotation, 11-yr cycle, TS/HP jumps and 3 Forbush
decreases per spacecraft, the pipeline recovers k = −2.00 / −0.50, all four crossings within
≤ 1 day, all 6 Forbush onsets to the day, and the 26 d / ~11 yr periods well above threshold.
