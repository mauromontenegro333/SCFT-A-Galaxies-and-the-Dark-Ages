# Data and code sources

- **SCFT-A.** The original routines and numerical reference tables are drawn from the [author’s original repository](https://github.com/mauromontenegro333/Space-Clock-Field-Theory-A/tree/d20ed5bc45f94c0b3f246ca746543ce3019d7b0b). The new calculations use the original action with the calibration choices documented in the revised article.
- **Cosmic chronometers.** The BC03 measurements and systematic error inputs are from the [Moresco cosmic chronometer covariance release](https://gitlab.com/mmoresco/CCcovariance/-/tree/881413330a7f1e1e5203607d6964db49b4c6c461).
- **Type Ia supernovae.** Binned magnitudes and systematic covariance are from [the Pantheon binned data release](https://github.com/dscolnic/Pantheon/tree/7eb29dc87ba223b4ec8457cd3cccba1216c36fb7/Binned_data).
- **Baryon acoustic oscillations.** The DESI DR2 Gaussian distance vector and full covariance are from [the Cobaya BAO data repository](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2).
- **Recombination.** The [HyRec-2 distribution](https://github.com/nanoomlee/HYREC-2/tree/038dc8d71baed5c30a4fdd55576b97637ba5b879) is included under `third_party/hyrec/` with its original license. The driver passes the model-specific expansion rate to HyRec.
- **Galaxy rotation.** The baryonic mass models and observed rotation speeds for DDO 154 and NGC 2403 use the [SPARC data release](https://zenodo.org/records/16284118).
- **Weak lensing.** The profile and covariance for the isolated-lens samples in Figures 4–5/C1 use the [Brouwer et al. KiDS data release](https://kids.strw.leidenuniv.nl/sci_data/brouwer2021_rar.tar).

The manuscript specifies the selection, covariance treatment, and fit assumptions for each comparison.

## Perturbations and posterior calculations

- **CLASS.** Version 3.3.4, from PyPI source distribution `classy-3.3.4.0.tar.gz`, SHA-256 `9696ae51ac759315cee62ba1fe223f2a6bc0c89eff8ee542c02fbb6597a37fff`. The original distribution is included byte-for-byte. Modifications are in `boltzmann/class-scft.patch`. [CLASS project](https://class-code.net) · [Pinned source distribution](https://pypi.org/project/classy/3.3.4.0/)
- **Independent GR solver.** CAMB 2.0.5, computed with linear sources and the same baryon, radiation, ionization and primordial prescriptions as the baseline CLASS comparison. [CAMB](https://camb.info)
- **Primary Planck likelihood.** High multipoles use the 2018 Plik-lite TTTEEE vector, covariance and windows distributed with the public Prince–Dunkley implementation. [Code and data, revision 2c0d0f6](https://github.com/heatherprince/planck-lite-py/tree/2c0d0f67e59ce781654cf62dd7fb10757b0e60be) · [Planck likelihood paper](https://arxiv.org/abs/1907.12875)
- **Low multipoles.** The two temperature and three E-mode offset-lognormal parameter sets and public comparison code are included. [Code and data, revision e5982cf](https://github.com/heatherprince/planck-low-py/tree/e5982cf27061ba4762a0f9bd6545d739b5699e1d) · [Prince & Dunkley](https://doi.org/10.1103/PhysRevD.105.023518)
- **Withheld CMB lensing.** Planck 2018 conservative minimum-variance extraction. The release supplies nine bandpowers and covariance, both sets of windows and the fiducial linear correction. [CosmoMC public release, revision 83f00ac](https://github.com/cmbant/CosmoMC/tree/83f00ac4742c7b48563204a22d7a7d3bb597a3e1/data/planck_lensing_2018) · [Lensing analysis](https://doi.org/10.1051/0004-6361/201833886)
- **Velocity amplitude.** The single 6dF redshift-space distortion measurement is recorded with its effective redshift and uncertainty in each velocity result. [Beutler et al.](https://arxiv.org/abs/1204.4725)
- **Rotating galaxies.** The full 175-object SPARC mass-model release and the catalogue are supplied. The 120-object selection, data cuts, last radii, central baryon properties, two model predictions and bootstrap are recorded under `results/galaxy_outer/`. [SPARC release](https://zenodo.org/records/16284118) · [Survey paper](https://arxiv.org/abs/1606.09251)
- **Halo reference.** Redshift-zero stellar-to-halo mass and halo-concentration relations are external inputs. [Moster et al.](https://arxiv.org/abs/1205.5807) · [Dutton & Macciò](https://arxiv.org/abs/1402.7073)
- **Sampling diagnostics.** Rank-normalized split R-hat and effective sample sizes use ArviZ-Stats 1.3.3. [Method](https://doi.org/10.1214/20-BA1221)

The release includes measurement tables, binnings and covariance information used for these calculations. Primary survey maps, individual supernova light curves and telescope images are available separately from their originating collaborations.

## Earlier dual-time manuscripts

The internal-time and orbital-motion derivations revise the arguments in the author-supplied 49-page *Dual Time Cosmology* submission (Secs. 5.0.4 and 5.3–5.5), 20-page *The Duality of Time* (Secs. 7 and 11), and 29-page *Dual Time Cosmology* (Sec. 1.2 and the single-metric lapse analysis). The new results use the single-metric SCFT-A action in the current article. A public record documents the earlier dual-time proposal and its associated data. [Earlier manuscript](https://doi.org/10.21203/rs.3.rs-7167213/v1) · [Earlier replication archive](https://doi.org/10.5281/zenodo.16820741)

## Disk deflection and rotation-to-lensing calibration

The imported analysis supplies the SPARC rotation curves and baryonic templates, the KiDS stack and covariance, and the adopted cosmological-fit inputs. Its source inventory records the selections and the distinction between measured and predicted quantities. [Disk and lensing data sources](gravitational-clock/documentation/Data_Sources.md) · [Measurement tables](gravitational-clock/measurements)
