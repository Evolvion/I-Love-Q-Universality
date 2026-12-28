# Joint matching of stellar cores

Section S10 uses [the layer verifier](../layers/check.cpp). The closely related calculation here checks seven matches for each of two selected stars on each of the two reference mantles. Both implementations integrate the same eight-state system. They differ in the representation of the density correction, the active coefficients and the terminal rows. The [table of reference models](../../CATALOGUE.md) and [radial conventions](../../RADIAL.md) fix the physical inputs.

### Adding total baryon number

With `-DMATCH_BARYONS`, fit seven coefficients in each band and match the first seven entries. Use [SLy_baryons.txt](SLy_baryons.txt) at $w=\delta p/p_t=0.001$ and [H4_baryons.txt](H4_baryons.txt) at $w=0.01$. The corresponding layer thicknesses are 1.11608–1.11609 and 0.58890–0.58891 metres for SLy, 5.3353–5.3355 and 3.3789–3.3791 metres for H4. The squared sound speeds in the continuous layers are about 0.000379 and 0.00092 respectively. Both meshes use half-width $10^{-18}$. Upper bounds on the normalized image radii at degrees 32 and 34 are $1.16\cdot10^{-6}$ and $1.44\cdot10^{-6}$ for SLy, $2.36\cdot10^{-6}$ and $2.81\cdot10^{-6}$ for H4.

## 1. A fixed parameterization

Use $n_s=7$ in this directory.

On each mantle measure core pressure and energy density in units of $\epsilon_o$. Write $x_t=p_t/\epsilon_o$ in physical variables, and put
$$
 \tau=(p/x_t)^{1/19},\qquad \epsilon_b=(1.1-5x_t/14)\tau^5+5p/14,\qquad
 \tau_b=(1+w)^{1/19}.
$$
Here $x_t=0.038$ on SLy and $0.0095$ on H4. The pressure in the definition of $\tau$ is already dimensionless. The reference law is $\epsilon_b$ for $\tau>1$. Let $\tau_1,\tau_2$ be the central values for the two specified stars, obtained by solving $p_c/\epsilon_b(p_c)=11A_c/(25-11A_c)$. Set the replacement in $1\le\tau\le\tau_b$ equal to
$$
 \epsilon_b-0.1(1+w-\tau^{19})/w .
$$
On each of the next two intervals, with endpoints $(a,b)=(\tau_b,\tau_1)$ or $(\tau_1,\tau_2)$, put
$$
 v=\frac{b^5-\tau^5}{b^5-a^5},\qquad
 \epsilon=\epsilon_b+4v(1-v)\sum_{j=0}^{n_s-1} b_j T_j(2v-1).
$$
$T_j$ is the Chebyshev polynomial of the first kind. Each interval has its own $n_s$ coefficients. The endpoint corrections vanish, so the two central densities are fixed exactly. Beyond the highest sampled pressure any common causal continuation from the shared value suffices.

## The finite layers in S10

For the SLy examples in [layers](../layers/), use the same ramp but replace the polynomial corrections by quadratic splines with zeros at both endpoints. In each band take normalized coordinate $1-v$, so the knots increase with pressure. Repeat each endpoint three times in the knot vector. The two rows of indices in each proposal are one-based among the interior coefficients. Add the listed shifts, then allow an independent interval of half-width $10^{-18}$ (degree 32) or $10^{-19}$ (degree 34) around each active value. The [direct integration](../../../validation/independent_layer.py) reconstructs the proposal using SciPy. It supplies no interval evidence.

## 2. Eight equations, five or seven matching conditions

Use $s=1-\tau/\tau_c$, $X=4\pi\epsilon_o r^2=sS$, $h=(m/r)/X$, $f=1-2Xh$, $U_p=h+p$, $H=\epsilon+p$, $g=XU_p/f$. Define $\pi=-dp/ds$, $\beta=-d\epsilon/ds$, $K=\pi f/(S H U_p)$. The state is
$$
 Y=(S,h,t,e,b,\ell,N,Y_s),\quad e=\eta/X,\quad b=B/X,\quad
 \ell=H_d/s,\quad H_d=\int_p^{p_c}\frac{dp}{\epsilon+p},\quad Y_s=H W_{\rm rad}.
$$
Here $t,\eta,B$ use the [projected equations](../../PROOF.md). $W_{\rm rad}$ is the [radial ratio](../../CATALOGUE.md#radial-stability) with the same energy unit. Write a dot for $s\,d/ds$. Since $d\log r/d\log s=K$, the equations in [bridge.hpp](bridge.hpp) are
$$
\begin{aligned}
 \dot S&=(2K-1)S,&\dot h&=K(\epsilon-3h),\\
 \dot t&=K\{2/f+t[3-2t+X(2U_p+H)/f-2(\epsilon+3p)/U_p]\},\\
 \dot e&=K[-e(5+Xe)+H(4+Xe)/f],\\
 \dot b&=K\{[-2t-4+2X(H/f-e)]b\\
 &\qquad +[(1+g(1+tXU_p))(4H/f+Xe^2)+t(4H/f-Xe^2)/2]/6\},\\
 \dot\ell&=\pi/H-\ell,&\dot N&=K[H-(3+XH/f)N],\\
 \dot Y_s&=\frac{f(\beta-3\pi Y_s)}{S U_p H}
  +\frac{s}{H}[\pi(H/U_p+1)-\beta]Y_s
  +\frac{s\pi}{H}(g+4-2p/U_p)Y_s^2 .
\end{aligned}
$$
The regular central state is
$$
 (2\pi/(H U_p),\ \epsilon/3,\ 1/2,\ 4H/5,\ H/6,\ \pi/H,\ H/3,\ \beta/(3\pi)).
$$
The central Jacobian in order $h,S,t,e,b,\ell,N,Y_s$ is triangular with negative diagonal entries. The regular analytic branch exists by the same contraction on functions vanishing to first order as in [the catalogue proof](../../CATALOGUE.md#2-local-control-of-the-central-solution). The solutions depend continuously on the coefficients, including at the regular centre. All joins occur at fixed pressures and solutions are continued piecewise.

Require equality of the first five components at $\tau=1$ for each of the two stars. There $s$ is the same on both sides of each comparison. Thus $X,m/r,t,\eta,B$ agree. In the seven-row calculation the sixth component fixes the enthalpy drop. The reference tide uses the continuous projection through its density drop. The common mantle gives the same exterior readouts by uniqueness. The seventh state $N$ is the [baryon variable](../../BARYONS.md) with the fixed outer energy scale $\epsilon_o$. It is continuous at the interface. In the seven-row case it must also agree. With common outer normalization this fixes the total baryon number. The radial ratio is checked separately and need not agree.

## 3. Proving an exact match within the coefficient cube

[check.cpp](check.cpp) uses Arb real balls at 224-bit precision for all enclosure operations. [proposal.hpp](proposal.hpp) constructs untrusted Taylor polynomials. Taking the stored midpoint coefficients as exact dyadics, the verifier bounds their defects afresh. For the ordinary star the number of active parameters is $n=n_s$, for the heavy star $n=2n_s$, for either reference $n=0$.

**Affine approximation.** Write $a=a_0+\rho u$ with $|u_j|\le1$. On each radial slab compute proposed polynomials $P_0$ at the centre and $P_j$ at $u=e_j$. The candidate on the whole cube is
$$
 P(u)=P_0+\sum_j u_j(P_j-P_0).
$$
The material on each slab and the initial state are affine in $u$ since the central densities are fixed. The same combination of the individual seam errors, bounded with absolute weights $n+1,1,\ldots,1$, controls the incoming mismatch in addition to the previous propagated error.

**Residual.** In [defect.hpp](defect.hpp) the eight residuals $\dot P-F$ are multiplied by
$$
 D,\quad M,\quad M U_p,\quad M,\quad M f,\quad H,\quad M f,\quad M f,
 \qquad D=H U_p,\quad M=S D .
$$
These factors are strictly positive. Every numerator is evaluated as a full univariate polynomial in the local slab coordinate in $[0,1]$. The sum of the coefficient magnitudes bounds its absolute value. Divide by the corresponding positive interval over the entire affine proposal. The [symbolic check](../identities.py) compares the actual expressions to the original radial rates.

The residual of the affine proposal over the cube differs from the affine combination of these residuals only through the nonlinearity of $F$. Two nested derivatives enclose its directional second derivative for all states, densities and density derivatives in the affine image. Each component of a direction ranges independently over its symmetric sum of absolute variations. If $B_i$ bounds this second derivative, add $(n+1)B_i/2$ to the weighted residual for component $i$. This covers the Taylor remainder along $u$ and the $n$ coordinate remainders. There is no assumption of affine dependence of the true solution.

**Propagation.** Evaluate the state Jacobian over the proposal enlarged by $10^{-9}$ in each component. Use signed upper bounds $J_{ii}$ and absolute upper bounds $J_{ij}$ for $i\ne j$. Write $E_i$ for the defect bound, $r_i$ for a trial error radius, $a_i$ for the entering error and $B_i=E_i+\sum_{j\ne i}J_{ij}r_j$. The code requires a simultaneous strict check on all radii, each by one of

* $r_i>\max(a_i,B_i/(-J_{ii}))$ if $J_{ii}<0$,
* $r_i>a_i+\Delta[B_i+\max(0,J_{ii})r_i]$ if a finite upper bound $\Delta$ on the log-$s$ length is available.

The first check excludes first contact by its derivative sign, the second by integration. At the singular centre only the first is used. On regular steps $\log(1+h/s)\le h/s$. Every accepted radius remains below the assumed tube size, and successive substeps increase the radii. The last radius therefore bounds the entire slab. No accuracy claim about the proposal generator enters these tests.

**Existence.** Stack the two differences of length $n_s$. The steps above give
$$
 F_{\rm end}(u)=r+C u+e(u),\qquad |e_i(u)|\le E_i^{\rm end}.
$$
For a proposed point matrix $Q$ the checked row bounds are
$$
 |(Qr)_i|+\sum_j |(I-QC)_{ij}|+\sum_j |Q_{ij}|E_j^{\rm end}<1.
$$
Thus $Q$ is invertible by the norm test on $I-QC$. The continuous map $u-QF_{\rm end}(u)$ sends the closed cube strictly inside itself. Brouwer's theorem gives a zero of all $2n_s$ differences simultaneously. We do not claim uniqueness. The outward bounds for the two spline examples are in S10 of the appendix.

The two orders use the same implementation. The much smaller image radius relative to one is a margin in a fixed point calculation. It measures neither an astrophysical uncertainty nor a naturally likely range of parameters.

## 4. Physical checks for the two polynomial examples

On every core slab the verifier requires $H,U_p,f,S,\pi>0$, $\epsilon>p$ and $\beta>\pi$. Thus $0<dp/d\epsilon<1$ on the phases. The envelope is the common fixed law. For the two ordinary stars [profile.hpp](profile.hpp) checks extra upper-density inequalities in addition to the [required conditions](../UNIFIED.md) on both cores. At $s=0$ the difference $(3h-\epsilon)/X$ is treated by its equation
$$
 D_r[(3h-\epsilon)/X]=-5(3h-\epsilon)/X+\beta H U_p/(\pi f),\quad D_r=d/d\log r .
$$
It lies between the extrema of $\beta H U_p/(5\pi f)$ over the initial interval by the regular limit and scalar comparison. This avoids dividing by a radius interval containing zero.

$Y_s$ remains positive and finite through the cores. For each continuous replacement its value at the transition is strictly below 4. [jump_mass.py](../jump_mass.py) integrates the matched common mantle with the upper starting value enlarged to at least 4 after the reference rapid-conversion transfer. The ordinary envelope also passes the profile checks. Scalar order and the tail comparison in [the radial proof](../CERTIFICATE.md) apply to the smaller actual ratios, including slow conversion of the sharp model. The same routine checks the reference masses and dimensional density brackets used in the areal thickness calculation. This uses the equilibrium fluid radial problem and does not prove a spectral gap.


## Reproduction

Run both commands from the repository root.

    python3 theory/mechanism/verify_unified.py --section layers --refined
    python3 theory/mechanism/verify_unified.py --section baryons --refined

The first command suffices for the explicit S10 examples. The second covers the narrower polynomial examples on both reference mantles.
