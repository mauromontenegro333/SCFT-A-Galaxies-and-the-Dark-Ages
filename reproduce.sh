#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
python analysis/cross_calibration.py
python analysis/disk_lensing.py
python analysis/inclined_lensing.py
python analysis/figures.py
