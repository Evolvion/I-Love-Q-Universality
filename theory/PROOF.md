# A positive remainder linking the three responses

## Claim and scope

Take a regular, nonempty, nonrotating, isotropic perfect fluid in general relativity, with a regular centre, no horizon, a finite zero-pressure surface and no surface stress. Assume piecewise smooth profiles, positive central density and pressure, nonnegative pressure and density, and nonincreasing **mean enclosed** density. Allow finitely many equilibrium density jumps. Use a static quadrupolar fluid tide, uniform slow rotation through second order in the spin, $G=c_{\rm light}=1$, and the conventions
$$
c=M/R,\qquad \bar I=I/M^3,\qquad \bar Q=-QM/J_{\rm spin}^2,\qquad
\Lambda=\lambda_{\rm tidal}/M^5 .
$$
Here $Q$ is the asymptotic mass quadrupole, negative for an oblate star. The rotation observables refer to the coefficients of the slow-rotation expansion. Under the stellar equations and matching below, the proposed result is
$$
\boxed{(\bar Q-1)\bar I^2-\Lambda>0.} \tag{1}
$$
The coefficient of $\Lambda$ is sharp in the weak-field limit. The result gives an exact signed remainder and a one-sided constraint. It does not bound the residual of an empirical fit to one percent. No stability, speed-of-sound or compactness cut enters the source sign proof.

This is an analytic derivation with a finite exact rational sign check. The physical inputs are the GR background, tide and Hartle equations written here and their usual exterior matching. The [Lean proof](../lean/README.md) handles the conditional integrating-factor argument and readout. The physical inputs and rational source check remain external. A check of the ODE conventions against an independent exterior matching implementation is described in the numerical notes.

## 1. Interior equations

Write $D=r\,d/dr$, $z=m/r$, $f=1-2z$, $A=4\pi r^2\epsilon$, $P=4\pi r^2p$, $s=z+P$,
$$
g=s/f,\quad a=(A+P)/s,\quad b=P/s,\quad
\alpha=ag,\quad d=1/f=1+2(1-b)g .
$$
Use $g_{tt}=-e^\nu$ in the background. The structure equations give
$$
 Dz=A-z,\quad DP=2P-(A+P)g,\quad D\nu=2g,\quad
 Dg=g[a+2b-1+(a-2)g],\quad
 Db=b(3-a-2b)-ag(1-b).
$$
For $j=e^{-\nu/2}\sqrt f$, $D\log j=-\alpha$. Write $\varpi=\Omega-\omega$ for the fluid angular velocity relative to local inertial frames, with $\Omega>0$. Its regular logarithmic derivative $\eta=D\log\varpi$ satisfies
$$
 D\eta=-\eta^2-3\eta+\alpha(4+\eta).
$$

Let $(h_H,v_H)$ be the regular homogeneous even-parity pair, normalized by positive $h_H/r^2$ at the centre, and $(h_2,v_2)$ any regular solution of the forced system. With $N=(rj\varpi)^2$, $m_0=2\alpha/3$, $n_0=\eta^2/6$, use
$$
\begin{aligned}
 Dh_2&=(a+2b-2-2g)h_2-2v_2/s+
 N\left[g(m_0+n_0)+(m_0-n_0)/(2s)\right],\\
 Dv_2&=-2g h_2+(1+g)N(m_0+n_0).
\end{aligned}
$$
The homogeneous system has both terms proportional to $N$ omitted. Define
$$
 U=v_H/h_H,\quad t=-U/s,\qquad B=(v_2-Uh_2)/N .
$$
Adding a multiple of the regular homogeneous pair leaves $B$ unchanged. With $Y=D\log h_H$ one gets
$$
\begin{aligned}
 Y&=a+2b-2-2g+2t,\qquad DU=-2g-UY,\\
 Dt&=2d+t[3-2a-4b+(2+a)g-2t],\\
 DB&=\ell B+F,\qquad \ell=-2t-2-2\eta+2\alpha,\\
 F&=(1+g-Ug)(m_0+n_0)+t(m_0-n_0)/2 .
\end{aligned} \tag{2}
$$
In particular the density derivative is absent. Across an interface $z,P,\eta,U,B$ are continuous and $Y_{\rm out}-Y_{\rm in}=(A_{\rm out}-A_{\rm in})/s$. The same rule is needed at a finite surface density. This follows by continuous matching of the first-order metric variables, or as the limit of a thin continuous transition at positive $s,f$. The regular expansions give $t\to1/2$, $\eta\sim 4(A+P)/5$, and $B\sim(A+P)/6$. Bounded $t$ gives bounded $Y$ away from the centre, so $h_H$ retains its positive sign.

### Relation to the four response equations

Use a subscript K for [Kyutoku (2025), Eqs. (10), (18), (20), (23) and (26)](https://arxiv.org/pdf/2503.00098). The regular solution has $w_{\rm K}=\eta$, $f_{\rm K}=-U=st$ and $\widetilde q_{\rm K}=j^2B$. Indeed, substituting $-U$ in the auxiliary Riccati equation gives the same radial derivative and regular central limit. The forced numerator $v_2+f_{\rm K}h_2$ then equals $v_2-Uh_2$. With the lapse convention $\nu=2\nu_{\rm K}$ the remaining difference in normalization is the factor $j^2$.

Kyutoku already removes the arbitrary homogeneous amplitude. Identifying the auxiliary function with the tidal direction supplies $y_{\rm K}=Y=a+2b-2-2g+2t$ on each smooth phase. This gives the tidal variable algebraically and closes the three first-order equations. Use the appropriate trace of $Y$ at a discontinuity.

## 2. Exterior normalization and the boundary scalar

Use $X=1/c-1$ and
$$
Q_2(X)=\tfrac14(3X^2-1)\log[(X+1)/(X-1)]-\tfrac32 X .
$$
The decaying exterior pair is $h_K=(X^2-1)Q_2''(X)$, $v_K=-2Q_2'(X)$. Both are positive by the expansion
$Q_2(X)=\sum_{m=3,5,\ldots}(m-1)X^{-m}/[m(m+2)]$.
The growing pair is $h_T=f_R/c^2,\ v_T=-2(1-c)/c$. Set
$$
\mathcal D=v_K-U_R h_K,\qquad Z=fU+2z(1-z).
$$
By the interior bounds below $\mathcal D>0$. The decaying to growing amplitude ratio of the homogeneous solution is $(U_R h_T-v_T)/\mathcal D=Z_R/(c^2\mathcal D)$. With these basis normalizations the tidal response multiplies that ratio by $8/15$. The rotational exterior particular solution at the surface is $(1+1/c,-1)J_{\rm spin}^2/R^4$. Its decaying addition contributes to $\bar Q-1$. Matching $\varpi(R)=\Omega-2J_{\rm spin}/R^3$ and $D\varpi(R)=6J_{\rm spin}/R^3$ gives
$$
 \bar I=\frac{\eta_R}{(6+2\eta_R)c^3},\quad
 \Lambda=\frac{8Z_R}{15c^2\mathcal D},\quad
 \bar Q=1+\frac{8c^4}{5\mathcal D}
 \left[\frac{36B_R}{\eta_R^2}+1+U_R(1+1/c)\right].
$$

Introduce the auxiliary extension
$$
 J_* =1-t\left(1+s+\frac{5b}{4-3b}\right),\quad
 \chi=1+\eta/3,\quad E=3B+\eta^2 J_*/12-\chi^2 Z .
$$
The extra pressure term vanishes at the surface, where $J_*=1+U_R(1+1/c)$. Thus
$$
 (\bar Q-1)\bar I^2-\Lambda=\frac{8E_R}{15c^2\mathcal D\chi_R^2},\qquad
 DE=\ell E+\mathcal R,\qquad
 \mathcal R=3F+(D-\ell)(\eta^2J_*/12-\chi^2 Z).
 \tag{3}
$$
The purpose of the pressure term is to make the source have a definite sign throughout the star. The interior extension is not unique. An attribution of a fraction of the surface gap to a particular shell depends on that choice.

## 3. Bounds on the flow

The mean-density condition is exactly $A\le3z$, hence $0\le b\le1$ and $b\le a\le3-2b$. The following three bounds hold up to the surface
$$
 0<g\le4-2b,\qquad 0<t\le2+2g,\qquad
 0<\eta\le kg,\quad k=12/5.
$$
In fact the upper $t$ inequality is strict, by applying the same scalar comparison to a strictly positive initial gap on each annulus. At the surface $c(2+2g_R)=2c(1-c)/f_R$, so this proves $Z_R>0$ and $\Lambda>0$ as well.

The upper faces of these inequalities have the following outward derivatives, evaluated on their respective faces
$$
\begin{array}{ll}
 D(g+2b)&=4(3-2b)(a-3+2b),\\
 D(t-2g)&=-4a-8b-4ag-16bg,\\
 D(\eta-kg)&=g[(4-k)(a-3+2b)-8b+k(2-k)g].
\end{array}
$$
All are nonpositive. At zero the two response derivatives are $2d$ and $4\alpha$. The regular centre lies strictly inside for sufficiently small positive radii since $p_c>0$ and $\lim\eta/g=(4/5)(3-2b_c)$. Positive $\eta$ stays positive by the linear integrating factor for $D\eta=(-3-\eta+\alpha)\eta+4\alpha$. The non-strict face comparisons follow by the scalar differential inequality for the positive part of each excess on compact annuli. For the first face one can use the polynomial for $D(g+2b)$ with $a,b$ fixed at their instantaneous values. The same argument applies to the remaining faces in order. Continuity glues the pieces. This also rules out a first pole of either logarithmic derivative.

## 4. Finite exact sign calculation

The only sizable algebra is the bound
$$
 \tfrac14(\alpha g+P)\ \le\ \mathcal R\ \le\ 108(\alpha g+P).
 \tag{4}
$$
Run `python3 sign.py` without optimized mode. Every coefficient in this step is a rational number. The small checker differentiates (3) directly and checks equality against a second expanded form. Here is a recipe for independent reproduction.

* Put $m_*=4-3b$, $\eta=(12/5)g\rho$. Form $p_*=d^2m_*^2\mathcal R/g$ after differentiation. Division by $g$ cancels exactly. There are 129 terms and the degrees in $(g,b,a,t,\rho)$ are $(4,5,1,1,2)$. The weight $q_*=d^2m_*^2(\alpha g+P)/g=m_*^2(ag d^2+bd)$.
* The two differences in (4) are separately affine in $a,t$. Check both endpoints of each, $a=b,3-2b$ and $t=0,2+2g$. Substitute $g=(4-2b)y$, then $b=(b'+i)/2$, $\rho=(\rho'+j)/2$ for $i,j=0,1$. This covers the full box by unit cubes.
* In the tensor Bernstein basis of degree vector $n$ the coefficient at index $u$ for a power polynomial with coefficients $p_v$ is $\sum_{v\le u}p_v\prod_l\binom{u_l}{v_l}/\binom{n_l}{v_l}$. Use the same degrees for the weight. The Bernstein basis is nonnegative and sums to one.
* Of 2,784 coefficient pairs, 78 have both zero. For every other pair the weight coefficient is positive and the ratio ranges from $39019012/145374075$ to $8084/75$. These are coefficient bounds, not asserted extrema of the physical ratio. This proves (4).

## 5. Integrate the source

Put $K=(h_H/g)/(h_H(R)/g_R)>0$. From (2), $D\log K=2t-1-\alpha$. The weight
$W=(r/R)^3j(\varpi/\Omega)^2 K$ obeys $D\log W=-\ell$ and $W_R=1/\chi_R^2$. The centre contributes zero since $W=O(r^3)$ and $E\sim P$. Equations (3) and (4) give
$$
\boxed{\displaystyle
 (\bar Q-1)\bar I^2-\Lambda=
 \frac{8}{15c^2\mathcal D}\int_0^R
 (r/R)^3 j(\varpi/\Omega)^2 K\,\mathcal R\,d\log r .}
 \tag{5}
$$
The integrand is positive in matter with $A+P>0$ and nonnegative elsewhere. This proves (1).

An alternative normalization uses the accrued angular momentum
$\mathcal J=r^3j\varpi\eta/6$, with $D\mathcal J=2r^3 j\varpi\alpha/3$ and $\mathcal J_R=I\Omega$. The same gap is
$$
 \frac{4c\bar I}{5\mathcal D}
 \int_0^R K\,\frac{\varpi}{\Omega}
 \frac{\mathcal R}{\alpha}\,\frac{d\mathcal J}{\mathcal J_R}.
$$
On intervals where $\alpha=0$, take the integrand against $d\mathcal J$ to be zero. In particular the comparison places the gap between $1/4$ and $108$ times a single weighted integral with $\mathcal R$ replaced by $\alpha g+P$. The numerical constants are deliberately loose.

For a uniform star as $c\downarrow0$, $Z_R\sim3c/2$, $\mathcal R=O(c^2)$ and the integral in (5) is $O(c^2)$. Thus $(\bar Q-1)\bar I^2/\Lambda\to1$.
