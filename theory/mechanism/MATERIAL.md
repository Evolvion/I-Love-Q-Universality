# A sufficient condition on the equation of state

This result gives a direct way to apply the [one-percent theorem](UNIFIED.md) before integrating the stellar equations. More than one jump is allowed. The test deliberately sets demanding conditions on stiffness. Failing it leaves the prediction undecided.

## Rule

Consider the regular central branch of a barotropic isotropic fluid. Assume $0\le p\le\epsilon$, with $0<dp/d\epsilon\le1$ on smooth pieces and finite, positive one-sided slopes at interior joins. Assume finitely many joins on the sampled pressure interval and no singular continuous part. At an interior discontinuity the density drops from $\epsilon_i$ to $\epsilon_o>0$ moving outwards at fixed pressure. At $p=0$ either vanishing or positive density on the fluid side is allowed. Use the same equilibrium, response and matching assumptions as in the profile theorem.

Write $x=p/\epsilon$ and $\Gamma=(\epsilon+p)(dp/d\epsilon)/p$. Require
$$
 1/8\le x_c\le1/6,\qquad
 \Gamma\ge1.34,\qquad
 \Gamma\ge2.85\quad\text{where } x\ge0.0048 .
$$
Here and below the stiffness conditions apply on the reaching phases at positive pressure, including their limiting values.

Read the law from the surface **inwards**, starting with $\lambda=0$ in the outer phase. Keep $\lambda$ constant between jumps. For a jump at $p_j$, let
$$
 J_j=\frac{\epsilon_i}{\epsilon_o},\qquad D_j=\frac{p_c-p_j}{\epsilon_c+p_j},\qquad
 W_{j,0}=\min\left(\frac9{10},
 \frac{1}{1+5p_j(\epsilon_c+3p_c)/(2D_j(\epsilon_i+p_j)^2)}\right).
$$
Update
$$
 \lambda_i=J_j\lambda_o+\frac{J_j-1}{W_{j,0}}.
$$
The drop to vacuum is excluded from this recursion. On every phase require

| Value on the phase | Additional condition |
|---|---|
| $\lambda=0$ | None |
| $0<\lambda\le0.08$ | $\Gamma\ge3.10$ throughout |
| $0.08<\lambda\le0.20$ | $\Gamma\ge3.85$ throughout |
| $\lambda>0.20$ | No conclusion |

**Conclusion.** The background reaches a finite surface and passes the one-sided profile condition. Both predictors in [the theorem](UNIFIED.md) have the stated errors. The rule alone makes no assertion about stability.

## Proof

Use the background variables and rates of [the profile calculation](CERTIFICATE.md#1-why-the-two-density-endpoints-suffice). Put $P=w^{12}$, $W=1-P$ and $D=d/d\log r$. Nonincreasing density gives $q\le 1$. We will preserve the stronger lower comparison
$$
 q\ge Q_\lambda=(1+\lambda W)Q_*,\qquad
 Q_*=
 \begin{cases}
 w^4(1+34y)(1+12y/25-y^2)/(1+40y), & 0\le y\le1/4,\\
 w^9(1+9w^4), & 1/4<y\le1.
 \end{cases}
$$
This strengthens the required inner bound since $12/25-y\ge0$ there. The inner trace exceeds the outer trace at the seam. The extra factor on the inner trace is $423/400$. A jump at the same seam therefore only relaxes the outgoing comparison.

### Entry and continuous phases

At the centre $A_c=25x_c/[11(1+x_c)]\in[25/99,25/77]$. No central limit of $\Gamma$ is needed. Near zero, $\bar\epsilon-\epsilon=r^{-3}\int_0^r -s^3\epsilon'(s)\,ds$ and $-s\epsilon'(s)=(\epsilon+p)^2g/(\Gamma p)$, with $g=(m+4\pi s^3p)/(s-2m)$. Use $\Gamma\ge2.85$ before taking the leading regular TOV expansion. This gives $\limsup_{r\to0}(1-q)/y\le 12(1+3x_c)/2.85\le18/2.85$, strictly below $9.52-12\lambda$, the slope of $1-Q_\lambda$ there. The inequality thus starts strictly inside for positive radius.

At the same time enclose $A$ between two piecewise quartics. Their exact controls are the arrays LOW and HIGH of [material_rule.py](material_rule.py), divided by $100000$. For panel $i$ use five consecutive entries starting at index $4i$ in the degree-four Bernstein basis of $s=(y-l)/(h-l)$. The panel edges are $0,1/40,2/25,1/4,1/2,1$. Adjacent endpoint values agree. The controls put both bounds inside $[1/8,0.42]$ and strictly bracket $A_c$ on entry. At $A=b(s)$ check the sign of
$$
 (h-l)b\,D\log A-b'(s)\,Dy
$$
on the two faces, positive below and negative above. The rates are affine in $q$, so the looser pair $q_0,1$ suffices. Here the prime differentiates with respect to the local coordinate $s$.

At density contact the sign needed is $D\log(q/Q_\lambda)>0$. The TOV identity is
$$
 D\log q=3(1-q)-g(q+u)^2/(\Gamma u q), \qquad g=Z(1+3u).
$$
The contact rate increases with $\Gamma$. In the inner region with $\lambda=0$, a contact has $x=u/q>0.0048$ since $u\ge\alpha=P A(5+6P)/25$ and the quartic lower bound proves $\alpha>0.0048 Q_*$. Thus the inner check uses $\Gamma=2.85$ there. For positive $\lambda$ use the corresponding higher threshold. In the outer region $\Gamma=1.34$ suffices for the full range.

For clarity, the following gives the cleared polynomial in the checker. At contact write $Q_\lambda=m w^k/n$ including the factor $1+\lambda W$ in $m$. Let
$$
\begin{gathered}
 r_k=w^{12-k},\quad U=A(5+6P)/5,\quad \alpha=PU/5,\quad
 E=m(1-\alpha)+nU r_k/5,\\
 d_0=kmn+w(m'n-n'm),\qquad G=(3mw^k-n)(1+2Z),\\
 J_k=5W(1+2\alpha)E-3r_k(n-mw^k),\qquad F=r_kG+(1-2\alpha)J_k .
\end{gathered}
$$
Primes on $m,n$ denote $w$ derivatives. Substitution of $Dy$ and multiplication by positive factors gives the condition
$$
 \Gamma(1-\alpha)\left[36r_kmn(n-mw^k)+d_0WF\right]
 -60nW(1+2\alpha)E^2>0 .
$$
It is quadratic in $\lambda$. Its three Bernstein coefficients on $[0,d]$ are its value at zero, twice its midpoint value less half the sum of endpoint values, and its right endpoint value. The checker uses $d=0,0.08,0.20$ at the indicated stiffness thresholds. It also checks $Q_\lambda<1$ for positive $y$. It converts the $A$ dependence on $[1/8,0.42]$ and then each panel variable to Bernstein form over exact rationals. A vanishing centre factor is removed only for positive radius. This proves 253 signs using 33,160 positive rational coefficients.

### Passing a jump

We need $W_j\ge W_{j,0}$ at the interface reached from the centre. This is automatic for $W_j\ge0.9$. Otherwise $w>4/5$ up to the jump by the outward coordinate comparison. Then $q\ge q_0\ge (4/5)^4(39/5)/9>1/3$, so $z=m/r$ increases. With $X_j=4\pi r_j^2$ and $f_j=1-2z_j$, the hydrostatic enthalpy drop obeys
$$
 D_j\le \int_{p_j}^{p_c}\frac{dp}{\epsilon+p}
 =\int_0^{r_j}g\,d\log r
 \le\frac{X_j(\epsilon_c+3p_c)}{6 f_j}.
$$
For the first inequality, causality and upward density jumps as pressure increases imply $\epsilon(p)\le\epsilon_c-p_c+p$. The convexity of the reciprocal then gives the claimed average. For the last, $f\ge f_j$ and $\bar\epsilon\le\epsilon_c$. Now
$$
 W_j^{-1}=1+\frac{15p_j f_j}{X_j(\bar\epsilon_j+p_j)^2}.
$$
Use the enthalpy inequalities and $\bar\epsilon_j\ge\epsilon_i$ to obtain $W_{j,0}$. Since $\bar\epsilon,p,w,A$ are continuous at a jump,
$$
 q_o=q_i/J_j\ \ge\ (1+\lambda_i W_j)Q_*/J_j\ \ge\ (1+\lambda_o W_j)Q_* .
$$
At a simultaneous seam use the weaker outer $Q_*$ on the last expression.

The smooth comparisons apply simultaneously up to a first exit. Their strict signs exclude it on regular pieces. The last argument propagates entry at each jump using only the verified past of that trajectory. The proof does not assume the profile test beyond the radius being reached.

### Surface

The bound on $A$ keeps $Z$ finite. If the branch extended to infinite radius the density would tend to zero. On the final smooth phase,
$d\log p/d\log\epsilon=\Gamma/(1+x)$ has a lower bound strictly greater than $4/3$, since $1.34/1.0048>4/3$ and $2.85/2>4/3$. The finite-surface argument below then gives a contradiction. This also covers a positive surface density since it precludes a vanishing density at infinity.


For completeness the regular central branch cannot hit a horizon while pressure stays positive. The comparison gives $Z=UW(1-\alpha)\le(9/16)(11/5)$, keeping $2m/r$ uniformly below one. On finite annuli a solution with positive pressure then continues by the regular equations. An infinite branch would have $\epsilon\to0$ since $m/r<1/2$ and density decreases. The index lower bound implies $x\to0$ and for sufficiently small density $d\log p/d\log\epsilon\ge\gamma_0>4/3$. Thus $p\le K\epsilon^{\gamma_0}$ there and the enthalpy $h=\int_0^p dp/(\epsilon+p)$ is bounded above by a constant times $\epsilon^{\gamma_0-1}$, by comparison with $\int_0^\epsilon dp/\epsilon$ and integration by parts. Hydrostatic balance gives $-h'\ge m/r^2$ so $h(r)\ge m(r)/r$ on an infinite branch. Putting $n_*=1/(\gamma_0-1)\in(1,3)$ would give $m'\ge c\,r^{2-n_*} m^{n_*}$ for some $c>0$. Integrating from a positive radius to infinity is impossible, since $\int_{m_0}^{\infty}m^{-n_*}dm$ is finite and $\int^{\infty}r^{2-n_*}dr$ diverges.

## Replay

From the repository root run

    python3 theory/mechanism/verify_unified.py --section material

This sufficient condition is an additional route into Theorem 1. Neither the finite catalogue argument nor the pressure-layer examples require it.
