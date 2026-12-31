# A single lower bound on local density for the I–Love–Q relation

The [equations](../PROOF.md) describe an isotropic relativistic fluid in hydrostatic equilibrium, with the static quadrupole tide and uniform slow rotation through second order. The following sufficient condition uses only the spherical background. It permits a finite density at the surface and finite interior jumps. The essential restriction is how far the local density falls below the mean at each pressure and compactness.

## Theorem

Assume a regular centre, a finite zero-pressure surface, positive interior pressure and density, no horizon or surface stress and the matching in the equations above. Work in geometric units. Allow finitely many regular pieces with one-sided limits. Put
$$
 z=m/r,\quad Z=z/(1-2z),\quad \bar\epsilon=3m/(4\pi r^3),
 \quad u=p/\bar\epsilon,\quad q=\epsilon/\bar\epsilon,
$$
$$
 w=\left(1+\frac{Z(1+u)^2}{5u}\right)^{-1/12},\quad y=1-w,\quad
 A=\frac{Z(1+u)+5u/(1+u)}{1+6w^{12}/5}.
$$

Require the following bounds along the interior, almost everywhere on each regular piece.
$$
 \frac18\le A\le\frac9{16},\qquad q\le 1,\qquad
 q\ge q_0(w)=
 \begin{cases}
 w^4(1+34y)/(1+40y),&3/4<w<1,\\
 w^9(1+9w^4),&0<w<3/4 .
 \end{cases}
$$
At $w=3/4$ take the union of the two closed intervals $[q_0,1]$ given by the limiting rows. In particular the lower restriction **also holds on the equality set**. Use one-sided limits at interfaces. The condition $q\le1$ means nonincreasing mean density. The additional lower bound depends on the local pressure and compactness. At the surface $A=Z$, so $1/10\le M/R\le9/34$.

For $s=(\log\Lambda-5.5)/4$, use these exact decimal coefficients, with natural logarithms.
$$
\begin{aligned}
 \log\widehat I &= 2.39094+0.98826s+0.20513s^2-0.02903s^3,\\
 \log\widehat Q &= 1.55483+1.26403s-0.01657s^2-0.10051s^3+0.04952s^4 .
\end{aligned}
$$

Then the true dimensionless responses $\bar I=I/M^3$ and $\bar Q=-QM/J_{\rm spin}^2$ satisfy
$$
 \left|\widehat I/\bar I-1\right|<0.0055,\qquad
 \left|\widehat Q/\bar Q-1\right|<0.0099.
$$
The direction of prediction matters. There is no assertion of an exact functional identity, optimal errors, a converse to the profile condition or a frequency with which a population meets it.

## Why the same condition controls both observables

The upper bound on $q$ controls the enclosed **mean** density. It permits a local outward increase of density as long as all bounds remain satisfied. Admission alone gives no radial stability or causality claim. The [comparison design](../../validation/DESIGN.md) and [additional polytropic intervals](../../validation/POLYTROPES.md) distinguish numerical selection from the subsequent test of the fixed rule.

The [projected equations](../PROOF.md#1-interior-equations) remove derivatives of the density, even at a discontinuity. At a fixed background and response state each radial rate is affine in $q$. This includes the tidal coordinate, frame dragging and the driven quadrupole. After the tide is used as a coordinate, bound the two remaining responses at that **same** tide. The largest possible outward rate across any comparison boundary then occurs at one of just two local densities, $q_0$ or 1. This is the reason the proof can cover arbitrary histories, without assuming that each history resembles a fitted equation of state.

The [detailed verification](CERTIFICATE.md#1-why-the-two-density-endpoints-suffice) gives the common derivation, central limits, coordinates, contact signs, chord error and exterior identities. The following steps explain how the comparison closes.

1. In the one-sided mode of [verify.cpp](profile/verify.cpp) the upper endpoint is $q=1$ on both rows. It is the triple $(k,m_0,n)=(0,1,1)$ of the contact calculation. Apply affineness to the original rates **before** the endpoint-dependent positive rescaling. The outward coordinate sign holds for both rows. Hence $y$ increases through the seam. The density may jump there. The inner and outer lower bounds at the seam differ, so use the corresponding one-sided traces. The same initial tube is enclosed by the new first panel.
2. On each panel use the five fields $T,V_-,V_+,L_-,L_+$ of the new [polynomial witness](profile/one_sided.txt.gz). The tide $t=T(y,A,X)$ has $T_X>0$ for $0\le X\le1$. The ordered positive drag interval for $v=g/\eta$ is preserved independently of $L=36Bv^2/g$. The equation for $L$ is affine in $L$, with a convex quadratic dependence on $v$. Both $L$ boundary tests use the entire drag interval, including the chord correction for the lower test.
3. No ordering of the two proposed $L$ functions is required on unreachable triples $(y,A,X)$. To see this, along a trajectory with already bounded $t,v$, write $\dot L=aL+b$ on a compact part of a panel, with the original outward time. Each of the two gaps $L-L_-$ and $L_+-L$ satisfies $\dot G-aG>0$ by its own face inequality. The integrating factor preserves both gaps starting from the entry tube, even if a separate check would fail to order the two functions elsewhere. This proves their ordering at every reached point. Panel endpoints agree exactly. Pass across an interface by continuity of the projected variables and to the surface by limits.
4. The [surface verifier](profile/surface_band.hpp) uses the coefficients above. The dimensionless inertia decreases with $v$ and the quadrupole increases with $L$ at fixed surface tide and compactness. Each pair of proposed endpoints is checked on every rectangle. Their independence suffices because the two error statements are separate. At a self-bound surface use the exterior tide after the density drop, equivalently the continuous projection $U$. The two log errors are strictly below $0.00548$ and $0.00985$. Exponentiation gives the claimed relative bounds.


## Verification record

From the repository root, enter the directory named `theory`.

~~~sh
python3 -B mechanism/verify_unified.py --section forward
~~~

* The interior used 96 panels, with degrees $(8,8,20)$ in the three coordinates, 2,532 signs and 88,366 subdivision nodes, maximum depth 17. The exterior used 369,084 accepted rectangles, maximum depth 26. The enclosure of $\Lambda$ lies inside $[4.61,26696]$. This is an outer range.
* [tensor.hpp](profile/tensor.hpp) uses 60-bit coefficient budgets and degree cap 30 in this mode. The half-panel recurrence checks row sums below $2^{34}$. With at most 30 further shift bits the absolute sum is below $2^{124}$, within signed 128-bit range. The other integer error and binary64 enclosure conventions are as in [the arithmetic notes](CERTIFICATE.md#3-witness-and-arithmetic). The margin in the surface log error for $Q$ is small. The bound depends on the verified signs, with no interpolation across unchecked rectangles.
* The uncompressed one-sided witness has SHA-256 `e213c77b89438af263ee1e62b966354934240ed5e90a50d3d7a205eac290cf95`. To regenerate the proposal with NumPy and SciPy, then check it, run

~~~sh
python3 -B mechanism/profile/construct.py --one-sided > /tmp/ilove-one-sided.txt
python3 -B mechanism/verify_unified.py --section forward --proposal /tmp/ilove-one-sided.txt
~~~

The witness was designed using numerical exploration. The proof checks the polynomial inequalities over the full stated class. A further [sufficient condition on the matter law](MATERIAL.md) avoids computing a stellar profile. [Matched counterexamples](LIMITS.md) show why extending the conclusion to a much larger class needs care.
