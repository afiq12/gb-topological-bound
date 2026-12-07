# Topological Gauss-Bonnet coupling from gravitational-wave mergers

Code and results for

> A. Agung, *Observational bounds on the four-dimensional topological Gauss-Bonnet
> coupling: GW250114 and the mass scaling across the gravitational-wave catalogue*
> (in preparation).

In four dimensions the Gauss-Bonnet term shifts the Jacobson-Myers entropy of a horizon by
2πγχ. Demanding the second law across a binary merger gives

    gamma <= gamma_max = DeltaA / (16 pi)
          = (1/2) [ Mf^2 f(af) - M1^2 f(a1) - M2^2 f(a2) ],   f(a) = 1 + sqrt(1 - a^2)

with source-frame masses and dimensionless spins. This repository evaluates gamma_max for
every posterior sample of public LIGO-Virgo-KAGRA parameter-estimation releases.

## Main results

| | 95% bound on gamma |
|---|---|
| GW250114 (most conservative of three waveform models) | 2.9 x 10^9 m^2 (sqrt = 54 km) |
| Seven events combined (set by GW190924_021846) | 1.4 x 10^8 m^2 (sqrt = 12 km) |

## Files

| File | Content |
|---|---|
| `gamma_bound_pilot.py` | Computes gamma_max per posterior sample, posterior quantiles, kappa = gamma_max/M^2, scalar-Gauss-Bonnet shifts, and the combined bound over events |
| `make_figures.py` | Reproduces the two figures of the paper from `results/` |
| `results/catalogue_summary.csv` | Summary for GW250114 (IMRPhenomXPHM) and six catalogue events (all available waveform analyses) |
| `results/GW250114_NRSur7dq4_gamma_max.npy` | gamma_max (m^2) for each of the 19,990 NRSur7dq4 samples of GW250114 |
| `figures/` | The two figures of the paper |

Column names in the CSV: `gamma_max_median_m2`, `gamma_max_q05_m2` and `gamma95_m2` are the
median, 5th and 95th percentiles of gamma_max in m^2; `kappa_median` is gamma_max/(G M/c^2)^2
with M the source-frame total mass; `dgamma_rel_EdGB` and `dgamma_rel_geser` are the relative
shifts of the bound in dilatonic and shift-symmetric scalar-Gauss-Bonnet gravity for
sqrt(alpha) = 1.2 km; `P_langgar_gamma0` is the fraction of samples with DeltaA < 0.
The script's messages and some column names are in Indonesian.

## Usage

    pip install -r requirements.txt

    # list the analyses and columns in a file
    python gamma_bound_pilot.py --list GW250114=posterior_samples_NRSur7dq4.h5

    # one event
    python gamma_bound_pilot.py GW250114=posterior_samples_NRSur7dq4.h5

    # several events, with the combined bound (IMRPhenomXPHM analyses by default)
    python gamma_bound_pilot.py GW250114=posterior_samples_PhenomXPHM.h5 GW190924=GW190924.h5 --out catalogue

    # figures
    python make_figures.py

## Data

The posterior samples are public LIGO-Virgo-KAGRA data products and are not included here.

- GW250114 discovery-paper release: doi:10.5281/zenodo.16877102
  (`posterior_samples_NRSur7dq4.h5`, `posterior_samples_PhenomXPHM.h5`, `posterior_samples_SEOBNRv5PHM.h5`)
- GWTC-2.1 parameter estimation release, Zenodo record 6513631
  (`IGWN-GWTC2p1-v2-<event>_PEDataRelease_mixed_cosmo.h5` for GW190924_021846, GW190728_064510,
  GW190708_232457, GW190521_030229)
- GWTC-3 parameter estimation release, Zenodo record 8177023
  (`IGWN-GWTC3p0-v2-<event>_PEDataRelease_mixed_cosmo.h5` for GW191129_134029, GW191105_143521)

This research has made use of data obtained from the Gravitational Wave Open Science Center
(gwosc.org). See the paper for the full acknowledgment.

## License

Code: MIT License (see `LICENSE`). The LVK data used are released under CC BY 4.0.
