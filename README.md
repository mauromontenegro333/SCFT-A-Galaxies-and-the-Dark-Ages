# A Single Gravitational Clock for Dark Matter and Dark Energy

**Mauro Alfonso Montenegro**  
Cosmological and galactic tests of Space Clock Field Theory

[Read the article](manuscript/main.pdf) · [Complete mathematical supplement, 222 pages](supplements/ESM_1_Complete_Mathematical_Supplement.pdf) · [Clock-embedding proofs, 8 pages](supplements/ESM_2_Clock_Embedding_Proofs.pdf)

[**Download all source code, analysis inputs and numerical outputs**](https://github.com/mauromontenegro333/SCFT-A-Galaxies-and-the-Dark-Ages/releases/latest/download/SCFT_A_Discover_Space_Repository.zip)

Space Clock Field Theory proposes that one gravitational clock field supplies a clustering component and drives late-time accelerated expansion. This repository accompanies Mauro Alfonso Montenegro's tests of that proposal in a Research article prepared for *Discover Space*. It contains the current article, its two supplements, editable source and figures, the numerical results, and the inputs needed to reproduce the new calculations.

## Findings

Across 298 measured radii in 29 SPARC galaxies, the lens-calibrated isolated clock gives smaller whole-curve errors than the specified median NFW halo in 22 systems. Simple AQUAL closely reproduces the clock prediction. The fully cored halo gives the lowest aggregate error of the prescriptions tested on this sample. The cosmological primary scores for matched flat ΛCDM and the sharper clock profiles are very close. Changing the kinetic profile changes the predicted dark-age 21-cm velocity signal. The rotating galaxy construction gives initial data and a local optical response. Multi-orbit evolution and integrated lensing remain open.

## Navigate the results

| Contents | Location |
|---|---|
| Article and 13 numbered figures | [PDF](manuscript/main.pdf) · [LaTeX](manuscript/main.tex) · [Figures](manuscript/figures) |
| Journal upload | [LaTeX ZIP with all cited figures](submission/Discover_Space_LaTeX.zip) · [Abstract](submission/Abstract.txt) · [Cover letter](submission/Cover_Letter.pdf) |
| Full mathematics | [Supplementary Information](supplements) |
| Measured and predicted speeds at 3,137 radii in 149 galaxies | [Rotation curves](results/galaxies/observed_and_predicted_curves.csv) · [Scores and lensing residuals](results/galaxies) |
| Cosmological fits and solver precision | [Matched comparison](results/profile/comparison.csv) |
| Fixed and continuously varied profile forecasts | [128 fixed-profile forecasts](results/forecast/posterior.csv) · [64 joint draws](results/continuous/draws.csv) |
| Galaxy initial data, symbolic identities and loop integrals | [Rotating cores](results/spin) · [Algebra](results/algebra) · [Quantum budget](results/radiative) |
| Competing relativistic model and measurement forecast | [DBI checks](results/DBI) · [Array designs](results/survey) · [Time-history checks](results/histories) |
| Solver outputs and cache | [Raw-file checksum index](data/Manifest.csv) · [Complete likelihood features in the research archive](https://github.com/mauromontenegro333/SCFT-A-Galaxies-and-the-Dark-Ages/releases/latest/download/SCFT_A_Discover_Space_Repository.zip) |
| Code, inputs and credits | [Analysis](code) · [All inputs in the research archive](https://github.com/mauromontenegro333/SCFT-A-Galaxies-and-the-Dark-Ages/releases/latest/download/SCFT_A_Discover_Space_Repository.zip) · [Upstream data sources](DATA_SOURCES.md) |
| Verification | [Raw-output audit](results/verification.json) |

The 128 new fixed-profile forecasts, all 64 continuous-profile calculations, and their raw numerical outputs are included. The earlier forecast selection is tracked separately. Forty historical positions have recoverable coordinates and 88 have missing states. The two local DBI optimization searches retain the final physical solutions and line-search records. Their temporary spectra at optimizer stencils can be regenerated. The 222-page mathematical supplement incorporates earlier work as part of its derivation history.

## Use the files

The manuscript ZIP is self-contained. Extract it and run pdfLaTeX on `SCFT_A_Dark_Matter_and_Dark_Energy.tex` until the references resolve. Upload the cover letter and supplementary PDFs separately in the journal portal. The author should review the final proof and complete the personal declarations in the submission system. [Discover Space submission guidelines](https://link.springer.com/journal/11038/submission-guidelines)

Download and extract the complete research archive linked above to use the reproduction and verification commands below. The raw volumes, optimizer cache, run logs and required upstream inputs are distributed in that archive. All new measurements, result tables, figures and analysis scripts can also be browsed in this checkout.

To audit the saved spectra, use Python 3.12 and the pinned dependencies. The restore script reconstructs the raw results in place and verifies each digest. The verification script recomputes the comparison tables from the preserved data.

~~~sh
python3 -m pip install -r requirements.txt
python3 code/restore_outputs.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 code/verify_results.py
~~~

To rerun the numerical calculations in a new directory, install the pinned dependencies, a C/C++ toolchain, make, patch and TeX Live with latexmk. Then run the following command from the checkout.

~~~sh
WORKERS=4 sh reproduce.sh /tmp/scft-reproduction
~~~

The reproduction script builds the three CLASS variants from the pinned source, regenerates the new numerical products and figures, audits the results and compiles the manuscript. The manuscript is the editable journal version. Historical coordinates and calibration inputs required by the new calculations are retained under inputs. The full earlier release archives and superseded standalone articles are excluded. Survey data and third-party code retain their original attribution and applicable terms. The attached research archive contains every raw-data volume.

To verify the files in the extracted full research archive, run the following command before restoring outputs.

~~~sh
sha256sum -c SHA256SUMS
~~~
