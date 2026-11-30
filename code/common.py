"""Locate the pinned release and route new outputs to a separate tree."""
import csv
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EARLY = Path(os.environ.get("SCFT_EARLY", ROOT / "inputs/early/SCFT_A_Boltzmann_Research")).resolve()
RECOVERY = Path(os.environ.get("SCFT_RECOVERY", ROOT / "inputs/recovered")).resolve()
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)
for folder in ("scripts", "boltzmann", "mcmc"):
    sys.path.insert(0, str(EARLY / folder))
os.environ.setdefault("SCFT_CLASS", str(EARLY / "build/class_scft/classy-3.3.4.0/class"))
os.environ.setdefault("SCFT_CACHE", str(ROOT / "cache"))
def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")
def write_rows(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
