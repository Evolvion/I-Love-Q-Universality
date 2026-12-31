# I–Love–Q universality and the limits of resolving density jumps in neutron stars

**Jan Vorel** · [jan.vorel@evolvion.com](mailto:jan.vorel@evolvion.com) · Revised 31 December 2026

[Full paper with verification appendices](I-Love-Q-Universality.pdf) · [Evidence table](I-Love-Q-Universality.pdf#page=6) · [Reproduce the results](REPRODUCE.md) · [Lean proof map](lean/README.md)

This revision brings the article and S1–S11 into one PDF. The [original Zenodo preprint](https://zenodo.org/records/25663214) is the two-document edition of 26 December 2026. Its DOI identifies that edition. For the computational results, record the repository revision used.

A star can tell us how easily it spins up without telling us whether the density in its core changes abruptly. The two questions are connected by the information a core passes to the matter above it. At a fixed pressure the mantle needs the enclosed mass, the radius of the cut and three numbers describing the response to tides and rotation.

## Review the argument

[Read the paper](letter.html) · [Proof guide](index.html#proof) · [Lean review](index.html#review) · [HTML appendix](appendix.html)

Select a passage in the paper or appendix for an explanation, the original TeX and links to the relevant proof step. For example, follow [Eq. (9)](letter.html#eq-9) through [the error calculation in S4](index.html#proof/s4) to [the hypotheses of Surface.forward](index.html#review/Surface.forward). The viewer shows the bundled source. The [local build](REPRODUCE.md) runs Lean and the external checks.

**My notes** saves text in this browser profile, separately for each document and edition. Export a Markdown copy before changing browsers or clearing site data. **Email a comment** prepares a draft for Jan Vorel about one passage. Private notes stay out of the draft unless you choose **Insert this note**. Review and send the draft yourself in your email app.

## Try two stars

[Open the interactive guide](index.html) from a local copy of this folder. The simulator runs in your browser with JavaScript enabled. The local copy works offline without Python or a web server.

1. Choose **Light match** and **Wide**. On the left the density jumps by 10%. On the right it changes continuously over about 2.04% of the radius. The two models agree in mass, radius, tidal deformability, moment of inertia and spin quadrupole.
2. Choose **Heavy match**. The same two equations of state agree again. The same pressure interval spans only 1.09% of the radius.
3. Choose **Try 1.675 M☉**. The laws stay fixed. In this example the continuous model has a radius about 1.86 m smaller and a tidal deformability about 0.167% smaller. A third star can distinguish this particular pair in principle.
4. Switch to **Narrow** for a different construction that also keeps central enthalpy and baryon number fixed at both matched stars.

The browser integrates two stellar models at the selected mass. It uses decimal approximations to the laws. The existence of exact endpoint matches follows from a separate fixed-point calculation in [S10](I-Love-Q-Universality.pdf#page=17). The intermediate example is numerical.

## Two statements to check

**Prediction.** For a precisely defined [class of spherical profiles](theory/mechanism/UNIFIED.md), one value of the dimensionless tidal deformability predicts the dimensionless moment of inertia to better than **0.55%** and the spin quadrupole to better than **0.99%**. Errors are relative to the true response. The restriction on shell density and compactness is sufficient. A star outside the class can still meet both targets. There are also [causal, radially stable, self-bound examples](theory/mechanism/LIMITS.md) for which any prediction based on mass and tide misses at least one quadrupole by more than **1.103%**.

**Inference.** For each finite catalogue chosen from either of [two specified families](theory/CATALOGUE.md), one common replacement matter law can preserve the five observables of every listed star with any residual jump from zero to 10%. The law may depend on the catalogue and on the chosen jump. The construction gives no single pair agreeing on an entire stellar sequence. The [baryon-number extension](theory/BARYONS.md) has additional thermodynamic hypotheses.

Both statements concern perfect fluids in general relativity, static quadrupolar tides and uniform slow rotation through second order. The examples are model calculations. No observational detection is claimed.

## Reading the numerical evidence

- **Coverage.** Numerical exploration guided the choice of sufficient conditions and predictors. Fourteen piecewise polytropes have admitted intervals spanning 1.2–1.6 solar masses. [Six further laws](validation/POLYTROPES.md) have excluded intervals. H3 and ALF3 also have admitted intervals. Separately, [1,052 of 1,604 tabulated configurations](validation/results/coverage.csv) lie inside. Of the 552 outside, 473 still meet both error targets. See the [selection and interpolation rules](validation/DESIGN.md).
- **Limits of prediction.** R and J are extreme self-bound examples. Each low-quadrupole member saturates the causal sound-speed limit. In J the high member has a density ratio of 2.236 across the transition. The [sequence diagnostic](validation/j_branch.py) distinguishes rapid and slow conversion. The [interval proof for the matched stars](theory/mechanism/LIMITS.md) is independent of the intervening branch.
- **Exact versus numerical agreement.** A fixed point establishes simultaneous equality for two stars. The radial thicknesses of about 239 and 125 metres are [numerical evaluations](validation/layer_scales.py). For the specified finite catalogues, an estimator of the sharp jump alone incurs a worst-case error of at least five percentage points over the allowed endpoint laws.

## Where the evidence lives

| Question | Appendix | Material to inspect |
|---|---|---|
| What stays continuous across a jump? Why is the response gap positive? | S1–S2 | [Equations](theory/PROOF.md), [rational check](theory/sign.py) |
| Why do two endpoint densities suffice? | S3–S4 | [Comparison](theory/mechanism/CERTIFICATE.md), [second arithmetic implementation](theory/mechanism/REPLAY.md) |
| Which stars meet the restrictions? | S5 | [Continuous intervals](validation/POLYTROPES.md), [1,604 tabulated models](validation/results/coverage.csv), [stress cases](validation/stress/README.md), [external solver](validation/public_case/README.md) |
| How can every mass-and-tide predictor fail? | S6 | [Matched pairs](theory/mechanism/LIMITS.md), [branch calculation](validation/j_branch.py) |
| Why can one law fit a finite list? | S7–S8 | [Rank calculation](theory/RANK.md), [seven coordinates](theory/BARYONS.md), [catalogues](theory/CATALOGUE.md) |
| Which stability conditions are used? | S9 | [Radial analysis](theory/RADIAL.md) |
| How thick can a matching layer be? | S10 | [Interval construction](theory/mechanism/transition/README.md), [comparison at other masses](validation/sequence/sequence.csv) |
| What did the Lean kernel check? | S11 | [Formalization and assumptions](lean/README.md), [axiom audit](lean/Audit.lean) |

The formal proofs, interval certificates and numerical comparisons serve different purposes. A successful Lean build alone leaves the stellar equations, the physical hypotheses and the external enclosures to be checked.

## Related work

[Kyutoku (2025)](https://doi.org/10.1103/1lqx-fgrr) already eliminates the free rotational amplitude. [S1](I-Love-Q-Universality.pdf#page=7) shows how the auxiliary variable also determines the tide. This closes the three response equations. The [masquerade problem](https://doi.org/10.1086/430902) concerns closely similar mass–radius curves. Here a common law preserves five observables exactly for a prescribed finite list.

The companion preprint [*A Sharp Lower Bound on Interior Gravity from a Star’s Tidal Deformability*](https://doi.org/10.5281/zenodo.25658866) studies a different consequence of a measured tide. Its [interactive guide and sources](https://evolvion.github.io/Tide-and-Gravity/) are public. The present draft cites that result and has its own proof and calculation files.
