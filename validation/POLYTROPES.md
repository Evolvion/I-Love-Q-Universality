# Additional piecewise-polytropic sequences

The frozen sufficient condition in `mechanism/UNIFIED.md` passes across the full
1.2–1.6 solar-mass range for AP3, WFF2, WFF3, FPS, MS1b and ALF4. H3 also
passes on a sequence spanning 1.2–1.42. ALF3 passes on a sequence spanning
1.2–1.24. At 1.4 solar masses this gives seven laws with a certified example
inside the class and four with an example outside it. GS1 has no 1.4 bracket
in this calculation. Exclusion from the class leaves the prediction error
undetermined.

## Intervals

Central rest density is in units of 10¹⁵ g cm⁻³. Each row covers its entire
closed central-density interval. The two mass columns are outward enclosures
in solar masses at the left and right endpoints. Mass continuity puts every
mass between the first upper bound and the second lower bound on that sequence.
No monotonicity or uniqueness is used.

| Law | Profile | Central rest density | Left mass | Right mass |
|---|---|---|---|---|
| AP3 | In | 0.680–0.850 | [1.1359, 1.1367] | [1.6343, 1.6347] |
| WFF2 | In | 0.840–1.080 | [1.1516, 1.1521] | [1.6424, 1.6428] |
| WFF3 | In | 0.910–1.370 | [1.1565, 1.1569] | [1.6192, 1.6195] |
| FPS | In | 0.950–1.480 | [1.1704, 1.1708] | [1.6221, 1.6224] |
| MS1b | In | 0.403–0.488 | [1.1553, 1.1561] | [1.6404, 1.6410] |
| ALF4 | In | 0.770–0.980 | [1.1600, 1.1605] | [1.6391, 1.6395] |
| H3 | In | 0.510–0.660 | [1.1878, 1.1881] | [1.4228, 1.4231] |
| H3 | Out | 0.730–0.900 | [1.4975, 1.4983] | [1.6239, 1.6247] |
| ALF3 | In | 1.067–1.200 | [1.1695, 1.1698] | [1.2488, 1.2491] |
| ALF3 | Out | 1.450–1.852 | [1.3489, 1.3496] | [1.4320, 1.4328] |
| PAL6 | Out | 1.120–1.950 | [1.1810, 1.1818] | [1.4213, 1.4225] |
| BGN1H1 | Out | 0.590–1.990 | [1.1771, 1.1776] | [1.6080, 1.6097] |
| GS1 | Out | 1.645–3.050 | [1.1862, 1.1875] | [1.3585, 1.3605] |
| GNH3 | Out | 0.500–0.771 | [1.1909, 1.1927] | [1.6195, 1.6204] |

**Causality.** Every row has positive sound speed squared strictly below unity
at positive pressure. Both slopes are checked at joins. The limiting sound
speed vanishes at the surface.

**Radial stability.** Every row passes the independent upper comparison for the
regular zero-frequency ratio through the cutoff and the outer tail. The
barotropic radial problem therefore has no negative squared frequency under
the assumptions of `mechanism/CERTIFICATE.md`, section 5. There is no
frequency-gap claim. H3 and ALF3 also pass the causal and radial checks
through the gaps between their two rows. Profile membership on those gaps
remains unclassified. No claim concerns the full mass curve, a maximum mass,
or other parametrizations bearing the same names.

## What was checked

The core table in `validate_poly.py` reproduces all 48 coefficients of the
two supplied local lists. The integers represent thousandths of the decimal
logarithm of pressure in dyn cm⁻² and the three adiabatic indices. At
10^14.7 g cm⁻³ the dimensionless pressure is 10^(log10 p₁ − 15)/c², with
c = 29979245800 cm s⁻¹. The next join is at 10¹⁵ g cm⁻³. The four crust
powers meet at their exact pressure intersections. This uses the
pressure-continuous convention in the supplied catalogue. The calculation
adopts the fixed solar mass 1.98841 × 10³³ g and gravitational constant
6.67430 × 10⁻⁸ in cgs. The names identify these precise approximations.
No independent external check of the coefficient provenance was made.

The script reuses the interval arithmetic and the regular centre, annular
steps and surface proof from `mechanism/profile/models.cpp`. The two former
upper profile curves are removed. A positive adiabatic index and positive
enthalpy density give nonincreasing density outwards, hence q ≤ 1 everywhere.
For the inner row the code compares (1−q)/y with
1+w+w²+w³+6w⁴/(1+40y). This is algebraically equivalent to the required
density floor for y > 0. The regular centre uses the limit. The outer row
uses q/w⁹ ≥ 1+9w⁴, including the tail. Any tube that might meet the seam
must pass both rows for admission, which suffices for the union at equality.
All positive rows pass the A bounds too. The positive sweep used 2,118
closed central-density cells and 1,851,047 successful integration steps.

The exclusion test first checks the entire physical sequence with profile
tests disabled. A second sweep covers its central-density interval with
closed children. For each child a strictly positive-length interior step
has an enclosing tube wholly within one active row and an upper bound
q−q₀ < −10⁻⁶. The tube encloses the trajectory before the Taylor endpoint
update, so returning its witness immediately is sufficient. Failed attempts
at finding a witness only force subdivision or an unresolved result.
This part took 614 closed cells. GNH3 fails on the outer side very close
to the seam, with every witness inside 0.25 < y < 0.252. The other five
exclusions have inner-row witnesses.

## Reproduction

From the theory root, give the script the path to the directory containing
`mechanism/` and `include/`. Only Python 3 and a C++17 compiler are needed.
The script compiles a temporary translation unit and leaves the original
checker unchanged. The same IEEE arithmetic conditions as in the main
certificate apply.

~~~sh
python3 -B ../validation/validate_poly.py .
python3 -B ../validation/validate_poly.py . --source
~~~

The second command prints the translation unit for inspection. In
`../validation/results/polytropes.txt`, + and − (ASCII minus) denote the two profile outcomes.
Rows marked p check physical coverage through the H3 and ALF3 gaps.
The density endpoints in the log are in thousandths. V bounds the squared
sound speed. Y bounds the regular radial ratio through the cutoff, with the
tail checked separately. Mass endpoints are rounded outwards. Printed
witness coordinates and gap diagnostics use ordinary decimal rounding.
The strict sign checks are made before printing.
