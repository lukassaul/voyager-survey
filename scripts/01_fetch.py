"""Download Voyager datasets from CDAWeb HAPI into data/raw (resumable).

    python scripts/01_fetch.py                 # core survey (priority 1)
    python scripts/01_fetch.py --priority 2    # + 48 s MAG, composition, hourly LECP
    python scripts/01_fetch.py --priority 3    # everything, incl. 2 s MAG and PWS waveforms (large)
    python scripts/01_fetch.py --only VOYAGER2_48S_MAG
"""
import argparse
import sys
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from voyager import catalog, hapi  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--priority", type=int, default=1)
ap.add_argument("--only", nargs="*")
ap.add_argument("--sc", type=int)
args = ap.parse_args()

todo = catalog.select(args.priority, sc=args.sc)
if args.only:
    todo = [d for d in catalog.DATASETS if d.id in args.only]

failed = []
for d in todo:
    print(f"[{d.instrument}] {d.id}  ({d.cadence}, priority {d.priority})")
    try:
        df = hapi.fetch(d.id, chunk_days=d.chunk_days, parameters=d.parameters)
        print(f"   -> {len(df):,} rows, {df.shape[1]} columns, "
              f"{df.index.min()} .. {df.index.max()}")
    except Exception as e:
        traceback.print_exc()
        failed.append((d.id, str(e)[:200]))

if failed:
    print("\nFAILED:")
    for f in failed:
        print("  ", *f)
    sys.exit(1)
