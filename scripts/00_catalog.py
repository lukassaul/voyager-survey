"""List every Voyager dataset on the CDAWeb HAPI server and diff against the registry."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from voyager import catalog, hapi  # noqa: E402

ids = [i for i in hapi.catalog() if i.upper().startswith(("VOYAGER", "VG1", "VG2"))]
known = {d.id for d in catalog.DATASETS}
print(f"{len(ids)} Voyager datasets on server, {len(known)} in registry\n")
for i in ids:
    m = hapi.info(i)
    flag = "  " if i in known else "+ "
    print(f"{flag}{i:45s} {m['startDate'][:10]} .. {m['stopDate'][:10]}  "
          f"{len(m['parameters'])-1} params")
for i in sorted(known - set(ids)):
    print(f"- {i}  (in registry but not on server)")
print("\n+ = not yet in voyager/catalog.py")
