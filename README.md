# Topological Gauss-Bonnet coupling from gravitational-wave mergers

Code and results for

> A. Agung, *Observational bounds on the four-dimensional topological Gauss-Bonnet
> coupling from GW250114 and the lightest binary black holes*
> (submitted to Modern Physics Letters A).

In four dimensions the Gauss-Bonnet term shifts the Jacobson-Myers entropy of a horizon by
2πγχ. Demanding the second law across a binary merger gives

    gamma <= gamma_max = DeltaA / (16 pi)
          = (1/2) [ Mf^2 f(af) - M1^2 f(a1) - M2^2 f(a2) ],   f(a) = 1 + sqrt(1 - a^2)

with source-frame masses and dimensionless spins. This repository evaluates gamma_max for
every posterior sample of public LIGO-Virgo-KAGRA parameter-estimation releases, for
GW250114 and 60 binary black holes from GWTC-2.1, GWTC-3, GWTC-4.1 and GWTC-5.0.

## Main results

| | 95% bound on gamma |
|---|---|
| GW250114 (most conservative of three waveform models) | 2.9 x 10^9 m^2 (sqrt = 54 km) |
| GW241109_115924, the lightest binary black hole (12.5 Msun) | 1.17 x 10^8 m^2 (sqrt = 10.8 km) |
| 60 catalog events combined | 1.11 x 10^8 m^2 (sqrt = 10.6 km) |

The bound scales as gamma_max = kappa M^2 with kappa ≈ 0.28, so it is set by the lightest
mergers. Only GW241109_115924, GW240413_022019 and GW190924_021846 contribute to the
combination; every other event has its 5th percentile above the combined bound.

## Event selection

All candidates in the GWOSC event lists of GWTC-2.1, GWTC-3, GWTC-4.1 and GWTC-5.0 with
median source-frame total mass below 25 Msun and P(m2 > 3 Msun) >= 0.95 in the samples
(55 events), plus five heavier events (30 to 240 Msun) that display the mass scaling.
The full list, with the Zenodo record of each event, is in `unduh_posterior.py`.

## Files

| File | Content |
|---|---|
| `gamma_bound_pilot.py` | Computes gamma_max per posterior sample, posterior quantiles, kappa, P(m2 > 3 Msun), scalar-Gauss-Bonnet shifts, and the combined bound over events |
| `unduh_posterior.py` | Downloads the 60 posterior files from Zenodo, taking the file names from the Zenodo API and checking MD5 sums |
| `make_figures.py` | Reproduces Figure 1 and the combined bound from `results/` |
| `results/catalogue_summary.csv` | Summary for the 60 catalog events, every waveform analysis in each file |
| `results/gw250114_summary.csv` | Summary for GW250114 (discovery release, IMRPhenomXPHM) |
| `results/<event>_IMRPhenomXPHM_gamma_max.npy` | gamma_max (m^2) per sample for the five lightest events |
| `figures/fig_bounds.png` | Figure 1 of the paper |

CSV columns: `gamma_max_median_m2`, `gamma_max_q05_m2` and `gamma95_m2` are the median,
5th and 95th percentiles of gamma_max in m^2; `kappa_median` is gamma_max/(G M/c^2)^2 with M
the source-frame total mass; `P_m2_gt3` is the fraction of samples with m2 > 3 Msun;
`dgamma_rel_EdGB` and `dgamma_rel_geser` are the relative shifts of the bound in dilatonic
and shift-symmetric scalar-Gauss-Bonnet gravity for sqrt(alpha) = 1.2 km;
`P_langgar_gamma0` is the fraction of samples with DeltaA < 0; `kolom` records which
columns were read (non-evolved remnant quantities are used where evolved ones are absent).
The scripts' messages and some column names are in Indonesian.

## Usage

    pip install -r requirements.txt

    # download the posterior files (about 22 GB) into posterior/
    python unduh_posterior.py --semua --cek     # show the plan only
    python unduh_posterior.py --semua

    # all events in a folder, with the combined bound
    python gamma_bound_pilot.py --dir posterior --out katalog

    # one file, or list its analyses and columns
    python gamma_bound_pilot.py GW250114=posterior_samples_PhenomXPHM.h5
    python gamma_bound_pilot.py --list X=posterior/<file>.hdf5

    # Figure 1 and the combined bound from results/
    python make_figures.py

## Data

The posterior samples are public LIGO-Virgo-KAGRA data products and are not included here.

- GW250114 discovery-paper release: doi:10.5281/zenodo.16877102
- GWTC-2.1 parameter estimation release: doi:10.5281/zenodo.6513631
- GWTC-3 parameter estimation release: doi:10.5281/zenodo.8177023
- GWTC-4.1 parameter estimation release: doi:10.5281/zenodo.20275769
- GWTC-5.0 parameter estimation release: doi:10.5281/zenodo.20348005 and doi:10.5281/zenodo.20348006

This research has made use of data obtained from the Gravitational Wave Open Science Center
(gwosc.org). See the paper for the full acknowledgment.

## License

Code: MIT License (see `LICENSE`). The LVK data used are released under CC BY 4.0.
