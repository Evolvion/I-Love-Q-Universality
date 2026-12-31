# Lean proof map

The [paper](../I-Love-Q-Universality.pdf) uses analytical arguments, computer-assisted inequalities and numerical examples. This package formalizes selected mathematical steps of the first two. Each theorem states the inputs still required from outside Lean. [S11](../I-Love-Q-Universality.pdf#page=18) summarizes the boundary.

## Build and inspect

This directory is an independent Lake project. It needs Lean `v4.35.0-rc3` and the mathlib revision in [lake-manifest.json](lake-manifest.json). With Elan, Git and Make available, run the following in `lean/`.

~~~sh
lake exe cache get
make formal
~~~

Lake may need network access for the pinned dependencies and cache. The build uses warnings as errors. [Audit.lean](Audit.lean) checks that the imported project modules are exactly the expected twelve, inspects the transitive axiom dependencies of every declaration in those modules and prints the dependencies of the main results. Only `propext`, `Classical.choice` and `Quot.sound` are allowed. The count includes automatically generated declarations and is unrelated to coverage of the paper.

## Read the statements first

The following names are relative to the `Universality` namespace. Each source link opens the file with the exact types and proofs.

| Paper | Formal result | Inputs and scope |
|---|---|---|
| S1 | [Flow.gauge, driven_wedge, project](Universality/Flow.lean) | Invariance under addition of a homogeneous solution and the differential identity for the projected variable. The two metric systems are inputs. |
| S2 | [Gap.positive_endpoint, readout](Universality/Gap.lean), [signed](Universality.lean) | A continuous weighted gap with a strictly positive source off finitely many joins has the desired sign. The stellar source bound and the exterior identification are required. |
| S3 | [Flow.endpoints, chord](Universality/Flow.lean) | Inward rates at the two density endpoints imply the sign throughout the interval. The chord lemma bounds a convex quadratic on the remaining drag interval. |
| S3–S4 | [Tube.Panel.encloses, Route, propagate](Universality/Tube.lean) | Finitely many continuous inequalities propagate through adjoining panels. At each active contact the derivative must be nonnegative almost everywhere on a short interval to its right, with absolute continuity there. A derivative sign only on a zero set would be insufficient. |
| S4 | [Surface.forward](Universality/Surface.lean), [Response.relative](Universality/Prediction.lean) | Given an entry condition, a route enclosing the surface variables, and four log-error tests, both percentage bounds follow. The functions, coefficients and error convention are explicit. |
| S6 | [Pair.obstruction, harmonic_attains](Universality/Prediction.lean), [equal_tide](Universality.lean) | Continuity, a crossing and quadrupole enclosures over the entire bracket imply the error floor for either R or J. The minimax value is attained by the harmonic mean. The actual stellar enclosures and mass rescalings are external. |
| S7 | [Rank.lower](Universality/Rank.lean) | Exact sign and quantitative bound for the explicit bivariate polynomial. The series calculation identifying this polynomial is external. |
| S7–S8 | [Directions.annulus](Universality/Directions.lean), [Restoration.block, hide](Universality/Restoration.lean) | A leading coefficient, invertible transport and localization give seven independent controls. Strict differentiability of the section map, specified derivatives, pressure support and an open admissible region are required. |
| S8 | [Catalogue.common_width, five_points](Universality/Catalogue.lean) | The pressure ordering and invertible blocks give one simultaneous adjustment for any sufficiently small positive width for a **fixed** catalogue. The estimation bound assumes two indistinguishable endpoint laws. |
| S8–S9 | [Number.coordinate, outer](Universality/Number.lean), [Layer.eliminate, transfer, thin](Universality/Layer.lean) | Scaled baryon evolution, transport through a shared exterior, cancellation of the singular density derivative and conditional transfer estimates. |
| S10 | [Layer.sly_width, cost](Universality/Layer.lean) | For this specific linear taper the outer sound-speed constraint gives a width threshold of $38/175$. The existence of the two finite layers is a separate interval calculation. |

## The polynomial connection

From the repository root run

~~~sh
python3 theory/mechanism/verify_unified.py --section rank
python3 theory/mechanism/verify_unified.py --section symbolic
~~~

The [generator](../theory/rank_lean.py) compares the checked-in Lean source to the polynomial obtained by exact rational computation. It fails on a difference. Lean verifies the resulting identities by polynomial normalization and proves the Bernstein bound with rational inequalities. A mistake shared by the series derivation and the generator would require a separate check. See [the pressure calculation](../theory/rank_pressure.py) and [the seven-coordinate derivation](../theory/BARYONS.md).

## Outside the kernel

The build does not derive the perturbation equations from general relativity, certify the full system of 96 comparison panels or instantiate it for observed matter. It does not import the numerical results as axioms. The centre and surface analysis, stellar regularity, interval evaluations, existence of physical controls, radial-mode arguments and example-star enclosures require their own review. The [reproduction instructions](../REPRODUCE.md) identify those checks separately.
