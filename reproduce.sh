#!/bin/sh
set -eu
package_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
run_dir=$(realpath -m "${1:?Supply a new output directory for the reproduction run.}")
mkdir -p "$run_dir"
if [ -n "$(ls -A "$run_dir")" ]; then
    echo "Reproduction requires an empty output directory to preserve the delivered results." >&2
    exit 2
fi
cp -R "$package_dir/code" "$package_dir/manuscript" "$package_dir/inputs" "$run_dir/"
mkdir -p "$run_dir/gravitational-clock"
for project_item in analysis measurements results paper reproduce.sh requirements.txt; do
    cp -R "$package_dir/gravitational-clock/$project_item" "$run_dir/gravitational-clock/"
done
cd "$run_dir"
export SCFT_EARLY="$run_dir/inputs/early/SCFT_A_Boltzmann_Research"
export SCFT_RECOVERY="$run_dir/inputs/recovered"
export SCFT_CLASS="$SCFT_EARLY/build/class_scft/classy-3.3.4.0/class"
export SCFT_CACHE="$run_dir/cache"
export BS_BUILD="$run_dir/build/bs-class" FLUID_BUILD="$run_dir/build/bs-fluid"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
JOBS="${WORKERS:-4}" sh "$SCFT_EARLY/boltzmann/build_class.sh"
python3 code/build_dbi.py
python3 code/build_fluid.py
python3 code/galaxies_test.py
python3 code/spin.py
python3 code/symbols.py
python3 code/radiative_budget.py
python3 code/profile.py --workers "${WORKERS:-4}"
python3 code/accuracy.py --workers "${WORKERS:-4}"
for mode in frozen refits posterior; do python3 code/forecast.py "$mode" --workers "${WORKERS:-4}"; done
python3 code/recover_selection.py
python3 code/continuous.py --workers "${WORKERS:-4}"
python3 code/histories.py
python3 code/survey.py
python3 code/dbi.py 1e12 --iterations 0
python3 code/dbi.py 1 --iterations 6 --workers "${WORKERS:-4}"
python3 code/dbi_acoustic.py --workers "${WORKERS:-4}"
python3 code/dbi_crosscheck.py
python3 code/dbi_match.py
python3 code/index_cache.py
python3 code/figures.py
python3 code/verify_results.py
bash gravitational-clock/reproduce.sh
for figure in Matched_Disks Calibration Clock_Orbits; do
    cp "gravitational-clock/paper/figures/$figure.pdf" manuscript/figures/
done
(cd manuscript && latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex)
