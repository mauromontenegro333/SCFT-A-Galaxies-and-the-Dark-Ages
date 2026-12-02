# The Gravitational Clock Hypothesis

**Mauro Alfonso Montenegro** · Cosmic acceleration, galactic orbits, and the bending of light

[Read the paper](paper/Gravitational_Clock_Cosmology.pdf) · [LaTeX source](paper/Gravitational_Clock_Cosmology.tex) · [Research question and investigation prompt](documentation/Research_Question.md) · [Download the full research companion](https://github.com/mauromontenegro333/Gravitational-Clock-Cosmology/releases/download/v1.0.0/Gravitational_Clock_Research.zip)

The article tests whether a common timelike field can supply the cosmological gravitating stress and also support a galaxy. The repository contains a proof of a rotation-matched lensing inequality in the isolated disk limit, forecasts for inclined disks, a clock-lifetime bound for an evolving embedding, and a transfer of an acceleration fit from 120 SPARC galaxies to seven KiDS bins. The full cosmologically embedded rotating solution remains open.

## Reproduce the article calculations

Use Python 3.11 or newer. With the dependencies listed in requirements.txt, run the following from the project root.

~~~sh
bash reproduce.sh
~~~

The program rebuilds the rotation calibration, 120 delete-one fits, 149 disk templates, 131 geometrically eligible shear forecasts, illustrative orbits, radar bounds and three vector figures. Results are in results/ and paper/figures/. The measured rotation speeds, stack profile and covariance, fixed cosmology tables, and numerical reference products are in measurements/. Independent projections and analytic checks are built into the numerical scripts.

To typeset the article, run the following with a standard TeX Live installation.

~~~sh
cd paper
latexmk -pdf Gravitational_Clock_Cosmology.tex
~~~

## Full research companion

The release ZIP includes this repository's scientific materials and the companion/ directory. It includes compact scores, inputs, survey definitions, cosmology and radiative calculations, matched initial data, computation logs, and 13 archives holding 2,554 individual raw solver records. The per-record byte lengths and SHA-256 digests are in companion/data/Manifest.csv. To verify and restore the archived spectra and transfers, run the commands below from the extracted project root.

~~~sh
sha256sum -c SHA256SUMS
python companion/code/restore_outputs.py
OPENBLAS_NUM_THREADS=1 python companion/code/verify_results.py
~~~

The verification reads stored spectra and recomputes scored summaries. The full optimization is a separate calculation. Records from a supplementary sampling sequence identify 88 missing accepted-state coordinates. Their individual coordinates cannot be reconstructed from the stored aggregate. See [data provenance](documentation/Data_Sources.md) for data sources, selections and third-party software.
