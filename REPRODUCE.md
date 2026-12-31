# Reproducing the unified manuscript

Run commands in the repository root unless stated otherwise. There are four separate checks. The Lean build checks implications, the certificate programs check inequalities, the stellar solvers test examples, and the document build checks the reading copies. None automatically substitutes for another.

## 1. Start with the files in this repository

The [combined PDF](I-Love-Q-Universality.pdf) and [browser guide](index.html) work without installing scientific software. For the scripts we tested Python 3.12.16 with the pinned packages below. Use Python with assertions enabled. Keep the same interpreter for every command.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
make check
~~~

`make check` needs Node (tested with 24) and the Python packages. It checks the PDF structure, local links, frozen inputs, headline arithmetic, archived tables, the numerical J sequence and the browser calculation against the reference sequence. It derives the table statistics anew from the archived rows. It does **not** solve all the stars or prove the interval inequalities. No upstream archives are needed.

For the combined PDF, install Tectonic (tested with 0.17.0, including REVTeX 4.2). The first run may download TeX packages. Both commands regenerate the figures. The second leaves the checked-in PDF in place.

~~~sh
python3 build.py
python3 build.py --check
~~~

To test an existing checkout before regenerating its copies, run the second command first. Add `--offline` for a populated TeX cache. The check compares page content and figure streams, bookmarks and internal and external link destinations, ignoring trailer identifiers. A different TeX bundle or different font metrics can change the layout. The [article](paper/article.tex) includes the [verification sections](paper/appendix.tex) using a [shared layout](paper/layout.tex) and one bibliography. The build checks the ordered S1–S11 bookmarks and references. The original Zenodo DOI refers to the earlier separate PDFs.

### Check the interactive edition

Open [index.html](index.html), [letter.html](letter.html) or [appendix.html](appendix.html) in a browser with native MathML. These files work offline. The source viewer reads a local bundle. Neither it nor the interactive examples run the Lean kernel or the interval certificates.

`make check` compares the bundled Lean files byte for byte, validates the guide links and checks the passage anchors and note export. To check the entire HTML build, also install Pandoc 3.11 and the rendering packages with the same Python environment as above.

~~~sh
python3 -m pip install -r guide/requirements.txt
make web-check
~~~

`make web-check` regenerates the intermediate plot PDFs and checks the HTML, displayed figures and source bundle against a fresh conversion. After a source edit, build the PDF first, then use `make web` to update the site. The paper text comes from `paper/article.tex` and `paper/appendix.tex`. The separate notes in `guide/annotations.py` refer to their source lines. Check those anchors, page boundaries and commentary after any manuscript change. Both web targets read the combined PDF to locate the appendix bookmarks. Review the article page boundaries and floats in `guide/reader.py` and the proof-step pages in `guide/proof.js` after reflow. The web targets leave the PDF untouched.

## 2. Kernel proofs

With Elan and Git installed, download the pinned mathlib cache once inside `lean/`. The project includes its own Lake manifest and does not import the first paper.

~~~sh
(cd lean && lake exe cache get)
make formal
~~~

See the [Lean proof map](lean/README.md) for all assumptions. The audit checks the transitive axiom dependencies of the project's declarations. The Lean kernel does not execute the C++ or Python programs.

## 3. Algebra and interval calculations

The verification programs use a C++17 compiler and Python. Keep round-to-nearest, gradual underflow and the supplied flags disabling fast math and contraction. The second interior check uses GMP with its C++ interface. The second exterior check and the layer calculations use FLINT 3 with Arb. We tested GMP 6.3.0 and FLINT 3.6.0 with `pkg-config`. Point `PKG_CONFIG_PATH` to the relevant installation if needed. The default compiler is `c++`. Set `CXX` to one compiler executable to change it.

~~~sh
pkg-config --modversion gmpxx flint
make certificates
~~~

Individual checks can be run separately. The section commands below use the driver `python3 theory/mechanism/verify_unified.py --section NAME`, with `NAME` replaced by a row in the table. The first command is standalone.

| Command or section | What to compare |
|---|---|
| `python3 theory/sign.py` | Inward signs and 2,784 rational coefficient pairs for the source in S2. |
| `symbolic` | Metric identities and the rank calculation in a pressure coordinate. |
| `forward` | S3–S4. All 96 panels, 2,532 signs, 88,366 subdivision nodes, then the exterior error bounds. |
| `integer` | A GMP interior implementation with a separate product and subdivision calculation. |
| `surface` | An Arb exterior calculation using the closed vacuum solution. |
| `models` | S5. Fourteen mass intervals and specified negative controls. |
| `limits --refined` | S6. Check a tide crossing and the entire pressure bracket in each pair at orders 16 and 12. |
| `rank` | S7. Exact rational determinants, direct checks and agreement with the generated Lean polynomial. |
| `baryons --refined` | S8–S9. Run the mantle checks and the two seven-coordinate constructions with SLy and H4. Use `mantles` to run the background checks separately. |
| `layers --refined` | S10. Both widths at two settings. Each alternative must match both stars with a single set of coefficients. |
| `material` | Additional sufficient conditions on a matter law, described in [MATERIAL.md](theory/mechanism/MATERIAL.md). |

The [driver](theory/mechanism/verify_unified.py) compiles into temporary directories and fails on a nonzero return. The [proposal](theory/mechanism/profile/one_sided.txt.gz) is an input to be verified. Its uncompressed SHA-256 is `e213c77b89438af263ee1e62b966354934240ed5e90a50d3d7a205eac290cf95`. A candidate generated by interpolation acquires no validity from the fitting procedure. See [the witness construction](theory/mechanism/UNIFIED.md#verification-record) and [the two arithmetic checks](theory/mechanism/REPLAY.md). These calculations share the same physical equations and can share model errors.

For an alternate witness, `--proposal PATH` takes **uncompressed text**. Use the same input for `forward`, `integer` and `surface`. The default run checks the pinned digest.

### Replaying Theorem 1

The [witness](theory/mechanism/profile/one_sided.txt.gz) is fixed. Each interior program reads the polynomial coefficients, checks adjacent slices, verifies entry from the centre and proves the required inequalities over full panels. The two exterior calculations bound errors after matching to the vacuum solution. Use the same input for each command.

~~~sh
python3 -B theory/mechanism/verify_unified.py --section forward
python3 -B theory/mechanism/verify_unified.py --section integer
python3 -B theory/mechanism/verify_unified.py --section surface
~~~

Compare the interior counts and the exterior log-error limits in [S3–S4](I-Love-Q-Universality.pdf#page=9). The arithmetic checks share the physical conventions. The [Lean proof map](lean/README.md) lists which implications remain conditional on these checks.

## 4. Numerical comparisons

~~~sh
make examples
~~~

This target uses only the included data and the compiler. It runs a direct metric integration at the two endpoint masses, the layer thickness calculation, an unprojected check of all 68 archived equal-mass comparisons, the 13,878-model stress test and the internal calculation for one public model. The stress screen tests a finite set of points. It does not certify continuum membership.

### The two branches of J

~~~sh
python3 -B validation/j_branch.py
~~~

`make check` runs this [diagnostic](validation/j_branch.py) and compares all six printed rows of the branch table with the numerical solution. The sequence uses the **high** member of J, with central pressure 0.73 at the match. The bracket near 0.23737 belongs to the low member. The script integrates the regular displacement and flux separately, changes phase exactly at the prescribed pressures and compares two solver tolerances. The mass minimum and the rapid-conversion surface flux zero occur near 0.31084. The slow-conversion flux stays positive on the sampled grid. Compare with [S6](I-Love-Q-Universality.pdf#page=13) and [the radial conventions](theory/RADIAL.md).

This scan neither proves stability over a continuous sequence nor counts modes. For the interval checks on the specified matches and heavier examples use the separate command below.

~~~sh
python3 -B theory/mechanism/verify_unified.py --section limits --refined
~~~

### Equal-mass comparisons

Recompute the equal-mass sequence from the two laws, including a new pressure search, with the following command. The new path must not already exist. The two sets of 34 masses include eight below the guide's slider range for each alternative. Figure 2 and the browser tests use the archived [sequence](validation/sequence/sequence.csv).

~~~sh
mkdir -p work
python3 validation/sequence/sequence.py --output work/new-sequence.csv
~~~

The browser [solver](guide/solver.js) integrates from [equation-of-state coefficients](guide/material.js), independently of the CSV. `python3 guide/material.py --check` compares the coefficients to the two layer proposals. It allows a relative tolerance of `1e-12` on finite floating-point values for platform roundoff, with no absolute tolerance. The JavaScript wrapper, keys, ordering and array lengths must match exactly. This tolerance applies only to the browser inputs. `node guide/test.js` checks four endpoint cases and both alternatives at 26 other masses. Changes use the sharp law as denominator. The predictor uses the true response as denominator.

### Recreate all 1,604 tabulated stars

[Selection and interpolation rules](validation/DESIGN.md) · [Coverage](validation/results/coverage.csv) · [All exceptions](validation/results/misses.csv)

`make check` reconstructs the [S5 coverage table](I-Love-Q-Universality.pdf#page=12) from [archived configurations](validation/results/tables.csv.gz). Each target mass uses only the available fixed-mass cases. Intermediate pressures and grid endpoints appear separately. The column `cs2max` records the largest segment slope Δp/Δε encountered in each star's interpolant. The separate `slope_screen` subset requires `cs2max <= 1 + 1e-8`. Of the 1,052 profiles inside Theorem 1, 154 exceed that threshold, including 30 above 2 from ALF2 and SQM1–3. The slope screen leaves 898 inside out of 1,348 configurations. It does not enter the theorem's membership test.

The upstream input is the [LALSuite 8.0.2 distribution](https://pypi.org/project/lalsuite/8.0.2/). Obtain the [specific data-bearing wheel](https://files.pythonhosted.org/packages/98/75/5bdf87241de7d6c07e71f80c6ede224f0e471f8a55b25cab383fe99e744b/lalsuite-8.0.2-cp313-cp313-manylinux_2_28_x86_64.whl) separately. It is read as a data archive, without installation or execution. Its platform tag does not have to match the host. The scripts verify both its SHA-256 and that of the included [pressure list](validation/pressures.csv).

~~~sh
python3 validation/rebuild_grid.py /path/to/lalsuite.whl
~~~

The script rebuilds four tables in a temporary directory, including two independent integrations and two orders of background enclosure. It reconciles the results by equation of state and target. The original run found 1,052 inside and 552 outside, with 79 misses, all outside. A row marked `max` is the endpoint of a grid and carries no proof of maximal mass. The wheel's SHA-256 is `a1fcdb80d4f8a7ce0cd6059164fefc3ac5c0dcdfbf2fab2c752da1b5852ead8a`.

### Repeat the external model

The [public-case instructions](validation/public_case/README.md) give the dataset, license, selection rule and the [QLIMR](https://doi.org/10.5281/zenodo.14525356) build. With the two unmodified [data archives](https://doi.org/10.5281/zenodo.22103288), the unmodified solver source archive, GSL and yaml-cpp, run

~~~sh
python3 validation/public_case/selection.py /path/to/data-archives
python3 validation/public_case/qlimr.py /path/to/qlimr-v1.0.0.zip
~~~

The published table provides the tide. Rotation was disabled there, so the rotation values come from rerunning the solver. The internal profile enclosures cover the stated polygonal interpolations only. These are simulated data.
