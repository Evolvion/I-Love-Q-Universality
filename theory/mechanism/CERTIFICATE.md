# Checking the joint prediction bound

This note specifies the verifier for [Theorem 1](UNIFIED.md) and the separate coverage checks for the eight initial polytropes. Six additional positive law intervals and negative cases are treated in [the expanded model calculation](../../validation/POLYTROPES.md). None of the response tables is an input to the universal comparison.

## Replay

From the repository root run

    python3 theory/mechanism/verify_unified.py --section forward
    python3 theory/mechanism/verify_unified.py --section models

The first command compiles [verify.cpp](profile/verify.cpp) in its one-sided mode. The second runs the [model enclosures](profile/models.cpp) and additional law intervals. The response calculation requires a C++17 compiler with signed 128-bit integers. All checks require assertions and the arithmetic conventions below.

There are 96 panels, 2,532 sign checks and 88,366 subdivision nodes with maximum depth 17. The surface verification accepts 369,084 rectangles to depth 26. The enclosure of $\Lambda$ is contained in $[4.61,26696]$. The log error thresholds are $548/100000$ and $985/100000$. For an absolute log error below $b$, the relative error is below $e^b-1$. This gives the stated $0.55\%$ and $0.99\%$ thresholds.

## 1. Why the two density endpoints suffice

Write $P=w^{12}$, $W=1-P$, $B_0=5+6P$, $U=A B_0/5$ and $\alpha=PU/5$. These letters are local to this section. The definitions in the statement give

$$
 \alpha=\frac{u}{1+u},\quad Z=UW(1-\alpha),\quad g=UW(1+2\alpha),\quad
 a=\frac{3[q(1-\alpha)+\alpha]}{1+2\alpha},\quad
 d=\frac{3(1-q)(1-\alpha)}{1+2\alpha}.
$$

At fixed background coordinates and responses the unscaled field is affine in $q$, including $Dy,DA$. Each contact inequality is linear in that field. It suffices to check each of the two allowed densities, even if an admissible solution does not follow either endpoint law. At the change of law check both rows.

For a density endpoint $q=m_0 w^k/n$ put $p_k=w^{12-k}$ and
$$
\begin{aligned}
 G&=(3m_0w^k-n)(1+2Z),\\
 J_k&=W(1+2\alpha)\,[5m_0(1-\alpha)+nU p_k]-3p_k(n-m_0 w^k),\\
 F&=p_k G+(1-2\alpha)J_k .
\end{aligned}
$$
In the interior $D\log Z=G/n$, $D\log u=-J_k/(n p_k)$. With $\dot{}=n w^{11-k}D$ this gives
$$
 \dot y=WF/12,\qquad
 \dot A=w^{11-k}A\left[WG-\left(1+\tfrac15 U(1-2P)\right)w^k J_k
                +6WF w^k/B_0\right].
$$

The checker further multiplies the whole field by $B_0(1+2\alpha)$ and the $L$ inequalities by $1+2Z$. All factors are positive in the open star. The expressions extend polynomially to the closed boxes. In particular $F>0$ proves $Dy>0$ for $0<y<1$. The density endpoint scalings differ, so the interpolation argument applies **before** this rescaling. No division at the centre or surface is used. The condition on $A$ is a hypothesis along the background solution. The proof does not need inward response inequalities for either endpoint of $A$.

## 2. A comparison in the three response variables

At the regular centre $a_c=3/(1+2\alpha_c)$, $\eta/g\to4a_c/5$ and $B/g\to a_c/6$ in the notation of the statement. Hence the centre values for $(t,v,L)$ are
$$
 \tfrac12,\qquad v_c(A)=5/12+11A/30,\qquad L_c(A)=15v_c(A)/2 .
$$
For $0\le y\le2^{-13}$ the three enclosing intervals are centred on these functions of the **current** $A$ with half-widths $37/10000$, $28/10000$ and $25/1000$. The checker subtracts the drift of their centres. The $L$ test is affine in $t$ and convex quadratic in $v$, so use the two tide endpoints and the quadratic bound below. The centre limits are strictly interior to the intervals. On the first panel the five entry inequalities enclose the entire initial set, uniformly in the new tide coordinate.

On a panel let $T,V_-,V_+,L_-,L_+$ be given functions of $(y,A,X)$, where $X$ labels the tide and $0\le X\le1$. The verifier proves $T_X>0$, $T>0$, and $0<V_-<V_+$. At $t=T$ form
$$
 \mathcal A f=f_y\dot y+f_A\dot A,\qquad S=\dot t-\mathcal A T .
$$
The two tide tests are $S|_{X=0}>0$ and $S|_{X=1}<0$. In the interior $\dot X=S/T_X$. For each of the four remaining faces $b=f$ with $b=v$ or $L$, require
$$
 (\dot b-\mathcal A f)T_X-f_X S
 \quad\text{positive on a lower face, negative on an upper face.}
$$

The $L$-rate depends on the still free $v$. With the unscaled field its quadratic coefficient is $24a(H+t/2)\ge0$. The maximum occurs at an endpoint. Its minimum is bounded below by the smaller endpoint value minus $6a(H+t/2)(V_+-V_-)^2$, since the difference between the chord and a quadratic is bounded by the coefficient times one quarter of the squared width. This correction is applied before multiplication by $T_X$ and with the same positive rate scaling.

Here is the analytic step from signs to a global bound. Restrict first to a compact interior annulus in one panel. The fields extend continuously in the state for each control, with a uniform local Lipschitz bound in the response variables. The tide can be inverted across its two faces locally because $T_X>0$. Strict inward signs hold uniformly near each face on compact subintervals, for all controls in that row. A first contact from the interior would require an outward displacement while the derivative of that gap is inward almost everywhere in the preceding neighbourhood. Integration rules this out, including simultaneous contacts. An initial contact at a seam moves inward by the same argument. The regular centre supplies the starting inequalities at small positive radius. Bounded $t$ and positive bounded $v$ on compact annuli also preclude a pole from switching to logarithmic derivatives. Continuity of the first-order responses propagates the comparisons across interfaces. The panel end slices agree exactly. Pass to the surface by continuity, without continuing the scaled time beyond it.

For $L$ one can dispense with ordering the two proposed surfaces off the physical trajectory. Once $t,v$ have been bounded, write $DL=a_L L+b_L$. The two gaps satisfy $DG-a_LG>0$ independently. A positive integrating factor preserves each gap along every reached trajectory. This suffices even where the proposed surfaces cross elsewhere. At $w=3/4$ use the union of the two closed rows. The positive depth rate excludes residence at the seam.

## 3. Witness and arithmetic

The text in [one_sided.txt.gz](profile/one_sided.txt.gz) has uncompressed SHA-256
`e213c77b89438af263ee1e62b966354934240ed5e90a50d3d7a205eac290cf95`.
The hash identifies the specimen. The verifier derives all sign decisions from the data.

* The first line is the three degrees and panel count, here $8,8,20,96$. Panel edges are integers in units $2^{-20}$, contiguous from 128 to $2^{20}$ with a break at $2^{18}$. The normalized coordinates are $Y=(2y-y_r-y_l)/(y_r-y_l)$, $(32A-11)/7$, $2X-1$.
* For each panel the remaining integers are in units $2^{-52}$, in the order $Y$ slice, field, $A$ degree, $X$ degree. The five fields are $T,V_-,V_+,L_-,L_+$. The first two slices are the left and right endpoint functions. Start with their linear interpolation. Slice $j\ge2$ multiplies $T_j(Y)-T_{j\bmod2}(Y)$, where $T_j$ here is a Chebyshev polynomial. These terms vanish at both ends. The code checks successive endpoint slices for integer equality, panel order, the two regions and full coverage.
* [tensor.hpp](profile/tensor.hpp) represents each polynomial by signed integers times a shared power of two plus an absolute uniform remainder. The sum of the absolute stored integer coefficients is below $2^{60}$. In three dimensions the identity $T_iT_j=(T_{i+j}+T_{|i-j|})/2$ generates eight terms. Their total absolute weight before rescaling is below $2^{123}$, fitting the signed 128-bit accumulator. Addition shifts by at most 60 bits. Half-interval substitutions use the integer recurrence for $2^m T_m((1+x)/2)$ with row sums below $2^{34}$ and at most 30 further shift bits. The left half follows by parity.
* All discarded integer weights are added, rounded up, to a uniform error since $|T_i|\le1$. Products charge both linear and mixed remainder terms. Differentiation is applied only to the exact input polynomial, with a zero-remainder assertion. Positivity requires the constant coefficient to exceed the sum of all other absolute coefficients plus the entire remainder. On failure the verifier either proves **both** half boxes or stops without a proof. The variable chosen for splitting affects efficiency only.

At the surface [surface_band.hpp](profile/surface_band.hpp) uses two affine parameters on each rectangle for the normalized values of $A,X$. All final coefficients must convert exactly to binary64. Both endpoints in $v$ and $L$ are tested by monotonicity of the surface expressions. With $h=c/(1-c)\le2/5$, the exterior sums in the checker are
$$
 F_H=\sum_{j=3,5,\dots}(j+1)\frac{j-1}{j+2}h^{j-3},\qquad
 F_V=\sum_{j=3,5,\dots}2\frac{j-1}{j+2}h^{j-3},\qquad
 \mathscr D=\frac{F_V+t(1-2c)F_H/(1-c)}{(1-c)^4}.
$$
These follow by differentiating the exterior $Q_2$ series in [the matching equations](../PROOF.md). After $j=45$ either tail is bounded by $(2/5)^{44}[48/(1-0.16)+0.32/(1-0.16)^2]<3\cdot10^{-16}$.

[Interval](../include/interval.hpp) operations widen each rounded endpoint outwards by an adjacent binary64 number. [Affine forms](../include/aa.hpp) retain the two linear correlations and absorb nonlinear products in the interval constant. The log expansion at its interval constant uses a second derivative enclosure on the whole input, and [elementary.hpp](../include/elementary.hpp) encloses the scalar logarithm and exponential by range reduction with explicit series tails. Roots proposed by the math library are checked by powering. Use round-to-nearest IEEE binary64 with gradual underflow, no fast math or reassociation and no fused contraction. The driver sets the compiler flags and the programs check the rounding mode and subnormal behaviour. The arithmetic code, compiler, physical equations and comparison arguments remain part of the trust assumptions.

### Optional regeneration

[construct.py](profile/construct.py) proposes the witness using a floating-point method of lines. It interpolates between the two controls across the tide coordinate, evolves upper and lower offsets with upwind derivatives, adds a margin for the residual on a denser grid, and converts the panel samples by a Chebyshev transform. The search tolerances are design choices. No bound on the error of this search is required.

See [the reproduction notes](UNIFIED.md#verification-record) for proposal regeneration. Every replacement proposal needs to pass the verifier.

## 4. Checking entire model families

These eight examples are verified with extra upper-density inequalities. Dropping the extra restrictions preserves membership in the class of Theorem 1.

The [seven-segment laws](profile/polytropes.hpp) define the examples exactly. Each label denotes only the specific piecewise-polytropic approximation tested here. The pressure joins of the crust are the exact intersections of the specified powers. The energy offsets make $\epsilon$ continuous. Use units $10^{15}\ \mathrm{g\,cm^{-3}}$ for the rest density $\rho$, the energy mass density $e$ and the pressure divided by $c_{\rm light}^2$. The numerical mass conversion uses $G=6.6743\times10^{-8}$ in cgs, $c_{\rm light}=29979245800\ \mathrm{cm\,s^{-1}}$ and $M_\odot=1.98841\times10^{33}\ \mathrm g$ as fixed constants of the calculation. This does not model uncertainty in those constants.

The following are outer roundings of the endpoint mass enclosures. The independent variable in each row is the central **rest** density. No interpolation between sampled output masses is used.

| Law | $\rho_c$ interval | Mass at lower endpoint ($M_\odot$) | Mass at upper endpoint ($M_\odot$) |
|---|---|---|---|
| SLy | [0.765, 1.060] | [1.157, 1.162] | [1.640, 1.644] |
| APR4 | [0.815, 1.045] | [1.163, 1.169] | [1.642, 1.649] |
| ENG | [0.690, 0.910] | [1.155, 1.161] | [1.644, 1.649] |
| H4 | [0.485, 0.730] | [1.157, 1.163] | [1.639, 1.642] |
| MPA1 | [0.612, 0.750] | [1.156, 1.161] | [1.632, 1.641] |
| MS1 | [0.386, 0.479] | [1.155, 1.161] | [1.641, 1.648] |
| ALF2 | [0.564, 0.822] | [1.158, 1.160] | [1.644, 1.647] |
| WFF1 | [0.976, 1.240] | [1.155, 1.160] | [1.643, 1.650] |

On each smooth piece set $h=\log(\rho_{\rm start}/\rho)$, $p=k\rho^\Gamma$, $H=e+p=a_i\rho+\Gamma p/(\Gamma-1)$ and $V=dp/de=\Gamma p/H$. In **this section** $X=4\pi\epsilon_0r^2$ in geometrized units, $B=\bar e$, $z=XB/3$, $W_d=B-e$, $S=B/3+p$. A prime denotes $d/dh$. Then
$$
 \rho'=-\rho,\quad p'=-\Gamma p,\quad e'=-H,\qquad
 X'=F_X=2V(1-2z)/S,\qquad W_d'=H-\tfrac32 W_d F_X/X .
$$

The laws have $\Gamma>0$. Positivity of $H$ continues within each layer from its lower join by $dH/d\log\rho=H+\Gamma p$. Density decreases outward, so $W_d\ge0$. Both $X$ and the mass are continuous at a join. Segment slopes may jump.

**Centre.** For a central-density cell the code starts the regular integration at a fixed $\rho_s$ just below the lower endpoint, using the binary value computed from $0.995\,\rho_{c,\rm lo}$. Enclose the initial material by its endpoint extrema and the hull of the encountered indices. The mean density lies between the smallest local density and the largest central density. Bound $X$ above by the elapsed $h$ times the upper bound on $2V/S$ and check $1-2z>0$. For $K=W_d/X$,
$$
 K'=[H-(5/2)F_X K]/X,\qquad
 K_c=2H_c/(5F_{X,c}).
$$
The extrema of $2H/(5F_X)$ on the initial tube give lower and upper solutions for $K$. This also works across a join by continuity. The check of $F_X>0$ justifies the initial tube up to first exit.

**Class inequalities.** With $\omega=B(1+p/B)^2/[15(p/B)(1-2z)]$ we have $P=w^{12}=1/(1+\omega X)$ and
$$
 y/X=\omega P/(1+w+\cdots+w^{11}).
$$
Near the centre evaluate $(1-q)/y$ as $K(1+w+\cdots+w^{11})/(B\omega P)$ to avoid a zero divided by zero. The first density row is exactly
$$
 1+w+\tfrac23 w^2\le(1-q)/y\le
 1+w+w^2+w^3+\frac{6w^4}{1+40y}.
$$
Farther out use $W_d/(By)$. The second row tests $q/w^7$ and $q/w^9$ directly. A tube overlapping the split passes **both** sets of tests. Twelfth-root proposals are checked by interval twelfth powers. The code also checks the stated range of $A$ and $0<V<1$ throughout the interior.

**Steps.** The step length is at most $1/32$, halved when necessary and shortened to end exactly at each layer boundary. The first tube uses $0\le W_d\le W_{d,0}+\Delta h\,\sup H$, $0<X'\le6V/B$ and $-9V/X\le B'\le0$. These inequalities continue while $1-2z>0$, which is checked on the enclosing tube. Two interval updates improve the bounds with $W_d'$ and $X'$. The Taylor recurrence in [models.cpp](profile/models.cpp) uses the start box through degree four and the degree-five coefficient over the full tube for the remainder. For the linear part use the monotonicity of the Euler map. $F_X$ decreases with both $X$ and $W_d$. The first component of the step increases with $X$ after checking $1-4\Delta h\,VB/(B+3p)>0$. The second increases with $X$ and $W_d$ after checking $1-3\Delta h F_X/(2X)>0$. This permits endpoint evaluations of the linear update without discarding its correlation with the start value. A failed cell can be bisected in central density. Both closed children must succeed.

**Surface.** From the binary cutoff near $\rho_0=10^{-11}$ to zero the outermost index is $1.58425$, $a_0=1$, and
$$
 \int V\,dh\le\frac{\Gamma k\rho_0^{\Gamma-1}}{\Gamma-1}.
$$
Use this in the bounds on $X'$ and $B'$ to close a finite tube by strict inclusion. For $N=5p+Z(B+p)^2/B$ evaluate
$$
 q/w^j=\frac{e/\rho}{B}\left(\frac{N}{5k}\right)^{j/12}\rho^{1-j\Gamma/12}.
$$
The last exponent is positive for $j=7$ and negative for $j=9$, so the cutoff bounds the required side in each case. Bound $w^4$ above by the cube root of the upper bound on $P$. The class inequalities extend to the surface by limits. The integrated tail bound also gives uniform convergence of the mass as the cutoff goes to zero. Continuous dependence of the regular solution on central pressure within and across the matched laws therefore yields the intermediate masses by continuity. No monotonicity of the mass curve is required.

The sweep covered 1,532 closed central-density cells and 1,282,722 accepted steps. A separate computation at each pair of endpoints checks the strict bracketing of $1.2$ and $1.6$ solar masses. The response theorem only uses the structural inequalities. The rest of the model check adds physical information about this particular application.

## 5. Radial stability on these intervals

Use the zero-frequency displacement $\zeta$, radial flux $F_s$ and variable $W_{\rm rad}$ defined in [the radial criterion](../RADIAL.md), with the local $\kappa=1/V$. Here the phase law is continuous and barotropic. Match $\zeta$ and flux across each change of slope. The regular ratio $Y=H W_{\rm rad}$ has $Y_c=1/(3V_c)$. In the density coordinate,
$$
 Y'=\frac{1-3VY}{g}
    +\left[V\left(\frac{H}{S}+1\right)-1\right]Y
    +V\left(g+4-\frac{2p}{S}\right)Y^2,\qquad g=\frac{XS}{1-2z}.
$$
In deriving this expression use $d\log H/dh=-(1+V)$, $d\log r/dh=V/g$ and $(e-B/3)/S=H/S-1$. The linear coefficient includes **both** $VH/S$ and $+V$. An early implementation omitted the latter term. All results given here use the corrected equation.

At zero the vector field is positive. Near the centre the code verifies a constant upper solution after multiplying by $g$. On each step it proposes a positive affine upper solution, and accepts it only when its slope strictly exceeds the right side over the whole tube. Convexity in $Y$ reduces the comparison to its two endpoint values. In the final tail the constant 1000 is a strict upper solution. Thus the positive ratio is finite at every interior point where $H>0$. A first zero of the flux would produce a pole because a nontrivial linear solution cannot have both components zero.

The regular $\zeta$ and $F_s$ are consequently positive in the open star. In the zero-mode factorization on a truncated interval the boundary term $\psi^2 F_s/\zeta$ at the outer edge is nonnegative. Let that edge tend to the surface for a regular finite-energy trial function. This proves nonnegativity of the radial quadratic form and excludes a negative squared frequency. No strict frequency gap, nonradial stability or statement about alternative phase-conversion laws follows.
