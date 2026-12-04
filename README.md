# A Single Gravitational Clock for Dark Matter and Dark Energy

**Mauro Alfonso Montenegro**  
Cosmological and galactic tests of Space Clock Field Theory

[Read the combined manuscript](manuscript/main.pdf) · [LaTeX source](manuscript/main.tex) · [Self-contained LaTeX ZIP](submission/Discover_Space_LaTeX.zip) · [Evolving-annulus data and code](evolving-annuli/SCFT_A_Research_and_LaTeX.zip) · [Cosmology and isolated-disk data](https://github.com/mauromontenegro333/SCFT-A-Galaxies-and-the-Dark-Ages/releases/download/v1.2.0/SCFT_A_Unified_Research.zip)

The manuscript tests whether the charge of a single gravitational clock can cluster in the early universe, drive late-time acceleration and account for galaxy rotation and lensing. Its cosmological fits omit particle cold dark matter and a bare cosmological constant. Several kinetic profiles give similar primary microwave and distance likelihoods but predict different dark-age baryon velocities.

In the isolated thin-disk calculation, an acceleration fitted to 120 SPARC rotation curves is within 0.425% of that fitted to seven KiDS lensing bins at a stellar mass-to-light ratio of 0.5. The residuals still reject the fitted lensing shape at the stated covariance. At fixed equatorial rotation, the paper derives a signed face-on deflection difference against a spherical halo, shows how a flattened source can reproduce the same metric, and derives an orbital-time bound on a low-rate galactic center. Section 15 derives a spherical relation between circular force, optical curvature and clock evolution. Five numerical annuli support a displaced test star for a full revolution while the outer clock rate follows the cosmological fit. The same fields determine finite light paths. Each of the five uses one present outer speed and a fixed excess enclosed mass. UGC 12732 gives a smaller interior speed error than either comparison model. The constant-speed control has the lowest aggregate error across the 16 scored members of the 29-galaxy comparison sample. A rotating disk matched to the cosmological exterior and its full observable shear remain open.

## Manuscript and research materials

| Material | Location |
|---|---|
| Main article, figures, abstract and source package | [PDF](manuscript/main.pdf) · [Editable source](manuscript/main.tex) · [Figures](manuscript/figures) · [Submission files](submission) |
| Mathematical and clock-embedding supplements | [Complete mathematical supplement](supplements/ESM_1_Complete_Mathematical_Supplement.pdf) · [Clock-embedding proofs](supplements/ESM_2_Clock_Embedding_Proofs.pdf) |
| Microwave, distance, 21-cm and galactic analyses | [Code](code) · [Results](results) · [Solver-output index](data/Manifest.csv) |
| Disk deflections, inclined shear and isolated orbits | [Analysis](gravitational-clock/analysis) · [Numerical results](gravitational-clock/results) |
| Rotation-to-lensing calibration | [Fitted scales](gravitational-clock/results/cross_calibration.csv) · [Bin residuals](gravitational-clock/results/cross_calibration_bins.csv) · [Measurement inputs](gravitational-clock/measurements) |
| Clock-boundary test | [Radar bounds](gravitational-clock/results/radar_bounds.csv) · [Illustrative orbits](gravitational-clock/results/test_orbits.csv) |
| Evolving spherical annuli, tracer orbits, light paths and rotation tests | [Research archive, source, four input files and numerical results](evolving-annuli/SCFT_A_Research_and_LaTeX.zip) |
| Input provenance | [Cosmology and galaxy catalogs](DATA_SOURCES.md) · [Disk and lensing inputs](gravitational-clock/documentation/Data_Sources.md) |

The repository preserves the gravitational-clock project's tracked files under `gravitational-clock/`. Its standalone article is available there. The article at `manuscript/main.pdf` is the combined publication. The cosmology and isolated-disk research ZIP includes the raw-data volumes, optimizer caches, technical inputs and numerical logs from both projects. Each analysis retains its own directory structure. The raw-data volumes have 2,554 indexed solver records. For an auxiliary forecast selection, 40 of 128 previously selected positions have identifiable coordinates. The archive documents the 88 missing positions and the separate complete forecast evaluations used in the article.

## Build and reproduce

To compile the combined article with TeX Live, run `latexmk -pdf main.tex` from `manuscript/`. The self-contained LaTeX ZIP also builds with `latexmk -pdf SCFT_A_Dark_Matter_and_Dark_Energy.tex` after extraction.

The evolving-annulus archive opens with a README and a SHA-256 manifest. After extraction, install its pinned dependencies and run `sh reproduce.sh` from its top-level research directory to regenerate the numerical results for Section 15.

The isolated galactic analysis runs directly from a checkout using Python and the dependencies in `gravitational-clock/requirements.txt`.

```sh
bash gravitational-clock/reproduce.sh
```

To audit the stored solver products, extract the complete research ZIP, enter its top-level directory and run the following with the dependencies from `requirements.txt` installed.

```sh
sha256sum -c SHA256SUMS
python3 code/restore_outputs.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 code/verify_results.py
```

To repeat the full numerical pipeline with a compiler and TeX Live, run `WORKERS=4 sh reproduce.sh /path/to/new-output` from the extracted research directory. The script builds the three CLASS variants, recomputes the cosmological results, runs the disk and lensing analysis, and typesets the combined manuscript. Survey data and third-party software retain their original attributions and terms.
