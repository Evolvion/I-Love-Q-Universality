# One case on an external equation of state

The [selection rule](PLAN.md) was fixed locally before accessing the two data archives. The rule selects row 2,415 of the first of 1,956 matched sequence identifiers. It minimizes the distance to $1.4\,M_\odot$ up to the first mass maximum, at row 4,766. The selected model has $\epsilon_c=350.37758822$ MeV/fm³, $M=1.3997357081\,M_\odot$, $R=12.939233818$ km and $\Lambda=651.93034232$. It is a model calculation on a public table. No astronomical measurement enters the comparison.

**What the archive contains.** The [published row](published.csv) has empty rotation results (`nan`). Its configuration disables both rotation outputs. We kept the selected row. The [predictions](prediction.json) use the published tide alone and were recorded before running the rotation solver. The [reference calculation](rotation.json) is our run of **unmodified QLIMR v1.0.0**, an external implementation of the slow-rotation equations. We therefore could not perform step two of the plan as a comparison to published rotation values. The test substitutes a new solver run at the printed central energy density. No choices depend on agreement with either prediction.

| Observable | Predicted from the published tide | External code, rotation enabled | $100(\mathrm{prediction}/\mathrm{calculation}-1)$ | Limit in the theorem |
|---|---:|---:|---:|---:|
| $\bar I=I/M^3$ | 14.08249925 | 14.12333428 | −0.28913% | 0.55% |
| $\bar Q=-QM/J^2$ | 6.43790853 | 6.42406568 | +0.21548% | 0.99% |

QLIMR defines these quantities in `D_First_Order.cpp` and `E_Second_Order.cpp`. Its printed table in `G_Output.cpp` gives the column order. The original source adds the point $(0,0)$ and uses Steffen interpolation with pseudo-enthalpy. Repeating the static integration at the quoted central energy density returns $\Lambda=651.92884237$, within 2.31 parts per million of the published value. The input to the prediction remains the published number. The relative mass and radius discrepancies are below $5\times10^{-9}$ with the original start radius. Turning on rotation leaves this static solution unchanged to the printed precision. Halving the start radius or changing both free rotation normalizations gives signed errors between −0.290% and −0.289% for inertia and between +0.215% and +0.218% for the quadrupole. These variations measure numerical sensitivity, with no rigorous error bar implied.

## Frozen inputs

The plan names the hash of the [original theorem note](frozen_theorem.txt), preserved verbatim as a record. Its proof links and commands refer to the earlier working tree. The replay verifies both original SHA-256 digests and checks that the [current statement](../../theory/mechanism/UNIFIED.md) through the profile restrictions, predictor coefficients and error bounds is byte-for-byte identical. The text after the statement was edited to use the present proof files. The hashes check integrity and do not establish an external registration date.

## Which model meets the theorem's hypotheses?

We used the same 256 pairs $(\epsilon,p)$ and the same quoted central energy density for a second, explicitly defined calculation. `compare.py` converts both columns with $1\,\mathrm{MeV/fm^3}=1.602176634\times10^{33}$ erg/cm³. It inserts log-linear knots at 40 or 160 intervals per pressure decade or finer, joins them linearly in $\epsilon(p)$, extends the first point to zero pressure with $d\epsilon/dp=1$, and inverts the polygon at the specified $\epsilon_c$. The binary64 knots and central pressures specify these models. On **each polygon**, the interval background check encloses the profile inside the sufficient class. The projected and unprojected integrations agree to within $4\times10^{-12}$ relatively on the recorded run for the five outputs. See [the full calculation](internal.json).

| Minimum intervals per decade | Knots | $M/M_\odot$ | $R$ (km) | $\Lambda$ | $\bar I$ | $\bar Q$ |
|---|---:|---:|---:|---:|---:|---:|
| 40 | 758 | 1.398672 | 12.93688 | 652.25032 | 14.12518 | 6.42499 |
| 160 | 2501 | 1.398554 | 12.93651 | 652.48490 | 14.12656 | 6.42571 |

The source tabulation alone does not specify the interpolation. The small differences in mass and tide matter for identifying precisely which star is certified. We have no interval membership proof for QLIMR's own interpolant. This case checks a prediction at one point. It gives no population validation or observational test.

## Data credit and reproducibility

Carlos Nikolas Cruz Camacho, [Sensitivity of neutron star observables to microscopic nuclear parameters of realistic equations of state (dataset), v2](https://doi.org/10.5281/zenodo.22103288), published 25 August 2026, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See also [Cruz-Camacho and colleagues](https://arxiv.org/abs/2603.16019). The selected sequence is `chi_mean_field_vacuum_value_394_698955266`. The files [eos_validated.csv](eos_validated.csv) and [config_validated.yaml](config_validated.yaml) are unchanged from `qlimr_input/<sequence>/`. The one-line `published.csv` is a verbatim excerpt of `qlimr_output/<sequence>/observables.csv`, one-based row 2,415. The JSON files are new calculations. No other extract is required.

The [QLIMR module v1.0.0](https://doi.org/10.5281/zenodo.14525356) is by Carlos Alfonso Conde Ocazionez, Hung Tan and Nicolas Yunes. Obtain the source ZIP separately. The solver code is not redistributed. The source archive and both data archives are checked by SHA-256 in [selection.py](selection.py). For the local run we used the C++17 compiler, GSL 2.9 and yaml-cpp 0.9. The Python scripts require Python 3.11 or later. Run from this directory.

~~~sh
python3 -B compare.py
python3 -B compare.py --solve
python3 -B selection.py /path/to/data-archives
python3 -B qlimr.py /path/to/qlimr-v1.0.0.zip
~~~

The first two commands use only this repository. The third compares all excerpts and the prediction against both archives. The fourth builds the pinned external solver in a fresh temporary directory. If the libraries are outside the compiler search path, pass `--gsl PREFIX --yaml PREFIX`. The GSL prefix should contain static libraries in `lib`. The external solver changes only its temporary configuration, replacing the sequence by the single printed central energy density, then enabling inertia and quadrupole. Two control runs change the start radius or the two rotation normalizations. The replay tolerances allow small compiler and library differences. The archived results are never overwritten.
