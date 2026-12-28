# A second arithmetic check of the one-percent result

Both checks start with the same [proposed polynomial boundaries](profile/one_sided.txt.gz) and [physical model](../PROOF.md). The second implementation uses different polynomial and exterior arithmetic. Sharing the model means that either check could inherit a mistake in that model. Neither implementation is a Lean proof.

From the `theory` directory run

~~~sh
python3 -B mechanism/verify_unified.py --section forward
python3 -B mechanism/verify_unified.py --section integer
python3 -B mechanism/verify_unified.py --section surface
~~~

The first line runs the primary proof. The additional checks require GMP with its C++ interface, FLINT 3 with Arb, and pkg-config. The GMP replay takes substantially longer than the primary check. Success requires an interior and an exterior pass on the same input. The [symbolic tests](identities.py) are available with `--section symbolic`.

## Interior in integer arithmetic

[integer_profile.cpp](integer_profile.cpp) reads the proposal directly. It verifies the 96 adjacent panels, exact agreement of their common faces, the split at $y=1/4$ and both endpoints. It evaluates a different factorization of the outward field and tests both densities on every panel, including $q=1$. The comparisons use the [central region and contact inequalities](CERTIFICATE.md), with the [one-sided changes](UNIFIED.md). The lower rotating face includes the full quadratic correction. Subtracting the coefficient of $v^2$ times one quarter of the squared interval width at both endpoints is the tangent at the midpoint. This gives a lower affine bound throughout. The upper face uses convexity.

[whole.hpp](whole.hpp) uses an integer array of coefficients and an integer upper error radius, both with denominator $D=2^{80}$. A rational constant is divided toward zero. If there is a nonzero remainder, the radius is one unit. The input polynomials are exact at this scale. Derivatives require an exact input.

Write $a,b$ for the sums of absolute integer coefficients of two polynomials and $r,s$ for their radii in the same units. The uncertainty of the product is at most $(as+br+rs)/D^2$. Multiplication uses
$$
 2T_i T_j=T_{i+j}+T_{|i-j|}
$$
in each of the three variables. The unreduced integer numerator therefore has denominator $8D^2$. The uncertainty contribution is $8(as+br+rs)$ in these numerator units. For each coefficient $m$ replaced by an integer $n$ at scale $D$, the code adds $|m-8Dn|$ to the error numerator. This includes discarding small terms and degrees above 31. The total is divided upwards by $8D$ for the next integer radius. Exponents are packed into three six-bit fields. At multiplication the largest indices are $31+31=62$, below 64.

On a half box the code constructs the exact transformation by expanding $T_n((1+x)/2)$ first in powers and then in Chebyshev polynomials. Reflection gives the other half. It accounts for any coefficient loss after this change of scale. A box is accepted only when the constant term exceeds the sum of all other absolute coefficients plus the radius. Otherwise both halves must pass. The work limit throws an error. It cannot grant an inconclusive pass.

## Exterior in real balls

[arb_surface.cpp](arb_surface.cpp) evaluates the surface face independently with 224-bit Arb balls. Set $c=M/R$, $h=c/(1-c)$, $X=1/h$ and let $Q_2$ be the Legendre function of the second kind. With the prime denoting $d/dX$,
$$
 F_H=\frac{(X^2-1)Q_2''(X)}{(1-h^2)h^3},\qquad
 F_V=\frac{-2Q_2'(X)}{h^4}.
$$
The [positive series](CERTIFICATE.md#3-witness-and-arithmetic) imply that each of these functions and its first two derivatives in $h$ are nondecreasing. Their endpoint evaluations use the closed form
$$
 Q_2(X)=\frac{3X^2-1}{4}\log\frac{X+1}{X-1}-\frac{3X}{2}.
$$
Writing $A=Z$ at the surface and $d=F_V+t(1-h)F_H$ gives
$$
 \Lambda=\frac{8(2-t+th)}{15 h^5 d},\quad
 \bar I=\frac{A}{(6v+2A)c^3},\quad
 \bar Q=1+\frac{8[L/A+1-t(1+c)]}{5(1+h)^4d}.
$$
The algorithm covers both proposed endpoints of $v$ and both endpoints of $L$ at the same tide. The expressions for inertia and quadrupole depend monotonically on their respective endpoint variables. Testing both values covers every state bracketed between them.

For the log error $E$ on a rectangle of half-widths $a,b$, the verifier uses the largest absolute corner value plus
$$
 \tfrac12 a^2\sup |E_{xx}|+\tfrac12 b^2\sup |E_{yy}|.
$$
Indeed, the difference between $E$ and its bilinear interpolant is the sum of one linear interpolation error and the interpolant of the other error. Linear interpolation is a contraction in supremum norm. This explains why no mixed derivative is needed. The corner values are evaluated on exact dyadic arguments. Interval differentiation covers the whole rectangle, with the bounds $1,n^2,n^2(n^2-1)/3$ on $T_n$ and its first two derivatives. The verifier splits when a domain or error test is unresolved.

The exterior passed on 4,496 rectangles of maximum depth 17. The absolute log errors were strictly below $0.00507$ and $0.009795$. An additional Arb exponential calculation checks that the corresponding fractional errors are below **0.51%** and **0.985%**. The joint theorem retains the more conservative limits **0.55%** and **0.99%** used in the primary proof.

## Density and stress checks

[material_independent.py](material_independent.py) reads only the two arrays of quartic controls from the [material criterion](material_rule.py). It obtains the background inequalities in separate algebra and uses rational substitutions on positive variables. The endpoint and jump checks include a strict margin at the change of density formula.
