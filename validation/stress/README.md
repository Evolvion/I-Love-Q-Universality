# Frozen predictors on causal piecewise-linear pressure laws

Run `python3 -B run.py` in this directory with Python 3.10+ and a C++17 compiler available as `c++`. The script compiles `solve.cpp` temporarily, integrates the catalogue, compares fresh results with `cases.csv.gz`, prints counts and checks selected extrema with `crosscheck.py`. Only the Python standard library is needed. The predictors and error thresholds are fixed to the one-sided theorem in UNIFIED.md.

**All 1,942 sampled members met both targets.** Among 4,943 further configurations failing only the density floor, 1,146 missed at least one target. The screen tests finite samples of a continuous profile. It cannot certify membership between samples. These are deliberately selected equilibrium configurations. No radial stability calculation, observational inference or estimate of population frequencies is included.

## Results

Errors use prediction divided by the true response minus one. The targets are absolute errors strictly below 0.55% for inertia and 0.99% for quadrupole. Each miss column uses its own target.

| Sample | Cases | Inertia misses | Quadrupole misses | Either | Max absolute inertia error | Max absolute quadrupole error |
|---|---:|---:|---:|---:|---:|---:|
| All | 13,878 | 3,833 | 4,487 | 4,562 | 8.309366% | 3,211.886510% |
| Sampled members | 1,942 | 0 | 0 | 0 | 0.424155% | 0.698865% |
| Excluded | 11,936 | 3,833 | 4,487 | 4,562 | 8.309366% | 3,211.886510% |
| Unresolved | 0 | — | — | — | — | — |
| Only density floor violated | 4,943 | 766 | 1,146 | 1,146 | 4.735313% | 8.874267% |
| Compactness in [1/10, 9/34] | 8,818 | 844 | 1,265 | 1,265 | 4.735313% | 8.874267% |
| Tidal deformability in [4.61, 26,696] | 10,263 | 901 | 1,305 | 1,324 | 4.735313% | 8.874267% |

The final three rows overlap earlier rows. At the common 1% threshold, 2,438 cases missed inertia and 4,463 missed quadrupole. No target decisions fell in the numerical uncertainty band.

| Design | Total | Sampled members | Excluded | Either target missed among all | Max inertia error in screen | Max quadrupole error in screen |
|---|---:|---:|---:|---:|---:|---:|
| Single slope | 126 | 34 | 92 | 55 | 0.416431% | 0.693399% |
| Sharp jump | 4,536 | 570 | 3,966 | 1,499 | 0.424154% | 0.698865% |
| Narrow softening | 4,536 | 575 | 3,961 | 1,499 | 0.424155% | 0.698865% |
| Wide softening | 4,536 | 691 | 3,845 | 1,509 | 0.424147% | 0.698861% |
| Boundary pairs | 144 | 72 | 72 | 0 | 0.370080% | 0.664291% |

Outside the density-only group, the disjoint exclusion counts are 1,519 below the A window alone, 229 above it alone, 3,962 below it together with a density failure and 1,283 above it together with a density failure.

The maxima among sampled members occurred at IDs 9710 for inertia and 632 for quadrupole. The extreme error at ID 12636 is an extrapolation to compactness 0.01606 and tidal deformability about 234 million. The more relevant negative controls are IDs 13642 and 13643. Both have outer and inner slopes 6 and 8, central pressure 1.3, transition pressure 0.13 and jump fraction 3. The sharp and narrowly softened profiles have tidal deformabilities near 5,028 and 5,031 respectively. Despite A staying within the sampled window, the sharp case gives +4.7341% inertia and −8.8743% quadrupole errors. The narrowly softened case gives +4.7353% and −8.8719%. Both violate the density floor. Neither contradicts the theorem.

## Catalogue and integration

Normalize the positive surface density to one. All laws are self-bound. For pressure p below the transition the energy density is 1 + ko p. Above the transition it is (1 + ko pt)(1 + jump) + ki (p − pt), with pt = f pc. A sharp transition drops outward at fixed pressure. For positive width replace the transition by the line joining the two laws at pt ± width × min(pt, pc − pt). All slopes dε/dp are at least one. Hence the smooth phases have positive sound speed squared at most one. Every jump lowers density outward, which implies q ≤ 1 analytically. The solver rejects a negative mean-minus-local density.

The 4,536 transition settings use all products of three outer slopes, four inner slopes, nine central pressures, seven transition fractions and six jump fractions in `catalogue()`. Each uses widths 0, 0.02 and 0.4. The 126 single-slope controls use nine slopes and fourteen central pressures. For 72 additional settings, 25 bisections in jump fraction on [0.00001, 3] bracket a sign change in the minimum background margin. Keep 0.99 and 1.01 times the final midpoint. Neither the predictors nor the responses enter the selection. Bisection probes are excluded from the catalogue counts.

The primary solver advances the TOV background, frame dragging and both unprojected Hartle metric pairs in log(1 − p/pc) with fourth-order Runge–Kutta. It uses regular central limits and evolves the difference between mean and local densities. Steps land at every material join. The metric variables are continuous through jumps and the surface. The exterior matching uses the decaying series through index 121. The profile screen samples step endpoints, both material traces, the central limit and the surface. A detected crossing of w = 3/4 is localized by 28 bisections and tested on both limiting sides. At equality the two closed intervals are united. All final runs detected a single crossing.

The three screen margins are min A − 1/8, 9/16 − max A and min (q − q₀)/(1 − w). The central limit of the last is 10 − 12(1 + 3x) ki x/(1 + x) for x = pc/εc. Two successive runs must agree in the sign beyond absolute guard bands of 0.000005 for A and 0.00005 for the normalized density gap. A robust violation suffices for exclusion. Otherwise ambiguous cases are unresolved. Failed integration or a log change exceeding 0.00001 in compactness, tidal deformability, inertia or quadrupole also leaves a case unresolved.

All rows use two resolutions. Halving the step control also moves the initial pressure offset inward by a factor of 16. Near-threshold cases, target misses, boundary pairs and extrema receive further refinement. The finest levels 1, 2 and 3 contain 8,929, 4,862 and 87 rows respectively. A target decision is unresolved within five times the last change in signed fractional error or 10⁻⁹, whichever is larger. The CSV stores the final values, signed fractional errors, changes, status and reason. A separate enthalpy-coordinate solver using the projected equations recomputed 15 extrema. The largest relative difference across the four observables was below 2.0 × 10⁻⁸. Both solvers share the physical equations and exterior conventions. These convergence checks provide numerical evidence only.
