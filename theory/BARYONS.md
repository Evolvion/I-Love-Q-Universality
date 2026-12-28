# Matching the total baryon number

## Stronger finite-catalogue result

The construction in [CATALOGUE.md](CATALOGUE.md) can also preserve the number of baryons in **every nonrotating star in the chosen finite list**. Each alternative still uses one common equation of state for all those stars. The qualitative result holds for the whole interval of sharp jump ratios $1\le J\le1.10$ in either of the two stated families. The width of a replacement layer can depend on the catalogue.

The additional assumptions are a cold fluid with a single conserved baryon density, a common normalization in the outer phase, continuous chemical potential at each equilibrium interface and no surface sheet carrying baryon number. Denote the local number density by $n$ and the chemical potential by $\mu=(\epsilon_{\rm phys}+p_{\rm phys})/n$. Within a phase we use $d\log\mu=dp/(\epsilon+p)$. This is an equilibrium statement. The calculation does not match a second-order rotational change in the baryon number.

It matters that the mass constraint alone would leave this question open. The gravitational mass is an integral of energy density in the mass coordinate, whereas baryon number is an integral of number density in proper volume. Matching both fixes the mass difference $m_b N_B-M$ for a common reference baryon mass $m_b$.

## 1. One extra regular state

Use $x=4\pi\epsilon_c r^2$, $z=m_{\rm phys}(r)/r$, $f=1-2z$, $a_*=(\epsilon+p)/f$ and $D=d/d\log r$. Here $p,\epsilon$ are scaled by the physical central energy density $\epsilon_c$. Let $g=(z+xp)/f$. Define
$$
 N_B(r)=\int_0^r\frac{4\pi s^2 n(s)}{\sqrt{f(s)}}\,ds,\qquad
 b_N(r)=\frac{\mu(r)N_B(r)\sqrt{f(r)}}{4\pi\epsilon_c r^3}.
$$

Since $D\log\mu=-g$ and $D\log\sqrt f=g-xa_*$, the last state in [rank.py](rank.py) obeys
$$
 Db_N=\epsilon+p-(3+xa_*)b_N,\qquad b_N(0)=(1+c)/3,\qquad c=p_c/\epsilon_c.
$$

The state is continuous even at a finite jump. Its equation contains no derivative of density. Matching it at $p_t$ fixes $N_B$ there because radius, mass and the outer normalization of $\mu$ are the same. The same mantle contributes the same remaining baryon number. Matching the separate enthalpy drop $H_d$ also fixes $\mu_c$ and $n_c$. None of these operations rescales one star relative to another.

## 2. Analytic rank test

Append $b_N$ after $H_d$ to the six-dimensional state in [the catalogue proof](CATALOGUE.md#2-local-control-of-the-central-solution). Its central diagonal entry is $-3$. The regular central solution argument therefore applies without modification. Let
$$
 \epsilon=1+k(p-c)+h(p-c)^2+j(p-c)^3+l(p-c)^4+O((p-c)^5).
$$
Use the same input $s_0 u(p)$ with $s_0=c+1/3$, the same Jacobian $J_y$ and the same column recurrence $G_{i+1}=(D-J_y)G_i$. Write $\det_n$ for the determinant of the first $n$ entries of columns $0,\ldots,n-1$.

For a short exact calculation use the monic polynomials
$$
 P_i(T)=\prod_{a=1}^{i}(T-\lambda_a),\qquad
 (\lambda_1,\ldots,\lambda_6)=(3,5,2,7,4,9).
$$
Replace column $i$ by $P_i(D-J_y)G_0$, including $P_0=1$. The change is unit triangular. The first seven transformed columns contain factors
$$
                  x^0,\ x^0,\ x^1,\ x^1,\ x^2,\ x^2,\ x^3.
$$
After their removal the determinant has zero constant coefficient. The coefficient of degree one, denoted $d_7$, thus gives
$$
                       \det_7=d_7 x^{10}+O(x^{11}).
$$
Only coefficients through degree four of the original columns are needed. Terms from differentiating the density law only add a rank-one feedback $G_0 v^\top$ to the Jacobian. By induction on column number this adds combinations of earlier columns, leaving every determinant unchanged. One may freeze the unperturbed density when differentiating. Consequently the unknown pressure terms of degree five and higher cannot enter the answer. The calculation with feedback for a quartic law gives the same answer and $l$ cancels too.

The short reproducible specification of $d_7$ is the recurrence above using [the radial field](RANK.md#1-centre-coordinates-and-input), $DH_d=g$ and the displayed $Db_N$. It has 285 nonzero rational monomials in $c,k,h,j$. The checker uses arbitrary-precision fractions, tests the column divisibilities and computes all three determinants. No numerical threshold is used to infer nonvanishing.

For constant central adiabatic index $\Gamma$, let $\beta=1/\Gamma$. Then
$$
 ck=(1+c)\beta,\qquad
 c^2h=\frac{\beta((1+c)\beta-1)}2,\qquad
 c^3j=\frac{\beta((1+c)\beta-1)(\beta-2)}6 .
$$
The polynomial $-c^6d_7$ has bidegree $(19,6)$ in $(c,\beta)$. On $c\in[1/18,1]$ use three consecutive intervals for $\beta$, with endpoints $0,1/4,1/2,1$. On each rectangle substitute the two affine unit coordinates, then convert the powers $x^j$ to degree $m$ Bernstein coefficients $\binom{i}{j}/\binom{m}{j}$ for $i\ge j$ and zero otherwise. **All 420 coefficients exceed $1/2500$**. The smallest is the exact rational number
$$
 \frac{43947913602816307}{106733962877866041600}.
$$
The nonnegative Bernstein weights sum to one. Hence $d_7<0$ throughout the stated rectangle for any finite $\Gamma\ge1$. Causality remains a separate hypothesis. The central ranges for the two reference families satisfy the rank condition, as do the centres in the eight specified continuous sequences with $\Gamma\ge1$ and $c\ge11/189$.

## 3. A separate calculation at fixed pressure

[rank_pressure.py](rank_pressure.py) solves a different regular system, with
$$
 s=\frac{2(c-p)}{(1+c)s_0},\quad
 \delta=\frac{\epsilon-1}{(1+c)s_0},\quad
 S=x/s,\qquad m=(z/x-1/3)/s_0 .
$$
Its state is $(S,m,t,\eta/x,B/x,H_d,b_N/f)$. Write
$$
 h_0=1+s_0(\delta-s/2),\quad u_0=1+m-(1+c)s/2,
 \quad K=\frac{d\log r}{d\log s}=\frac{f}{2S h_0 u_0}.
$$
Here $t=-v/u_0$ in the notation of [RANK.md](RANK.md). The last two rates in $\log s$ are $s s_0/(2h_0)$ and $K[a_*-(3+2g-xa_*)b_N/f]$. The input adds directly to $\delta$. This calculation uses formal series through degree five with independent polynomial coefficients. It first computes its own determinants and then compares them to the radial results.

To see the conversion factor, change a variation at fixed radius to a variation at fixed pressure by adding the time shift $\delta\pi/(x a_* u_0)$ in log radius. Here $\delta\pi$ denotes a variation of the scaled pressure variable of [RANK.md](RANK.md). The induced state map $T$ has determinant $2/[s(1+c)]$ to leading order. Indeed the first row picks out $\pi$ with coefficient $2/(s a_*u_0)$, the second keeps $m$ modulo that row, and $t$ has derivative $-1/u_0$ in $v$. The final factor $1/f$ for the seven-state calculation tends to one. Column $i$ transforms to $(1+c)K^{i+1}T G_i$ modulo earlier columns by the variational flow and the change of input. Since $K\to1/2$ and $x/s\to1$, the coefficient identities are
$$
 [s^{a_n-1}]\det_n^{(s)}
   = 2^{1-n(n+1)/2}(1+c)^{n-1}[x^{a_n}]\det_n,\qquad
     (a_5,a_6,a_7)=(4,6,10).
$$
They agree term by term, with 45, 86 and 399 monomials respectively. In the pressure calculation the eliminations use shifts $(1,3/2,5/2,7/2,2,9/2)$ and remove powers $(0,0,0,1,1,2,2)$. Degree three of the reduced seven-state determinant suffices.

## 4. One law for the list

At each selected central pressure choose **seven** disjoint pressure bumps in the interval above the preceding selected pressure, supported strictly inside a smooth region with strict causal slack. The transported-column argument in [section 3](CATALOGUE.md#3-from-local-rank-to-one-equation-of-state-for-many-stars) supplies the seven independent variations. A lower-pressure star cannot sample a higher-pressure support. Thus a list of $n$ distinct central pressures produces an invertible block triangular matrix of size $7n$.

The transfer through the shrinking layer converges to identity also for $b_N$ because its coefficients stay bounded on that positive-pressure region. The same implicit function argument now matches all seven section data. The compensating perturbations converge to zero in the fixed smooth supports. This preserves the strict profile and radial comparisons used in the original existence argument. No estimate uniform in the number or separation of the selected pressures is claimed.

## Reproduction

[rank_lean.py](rank_lean.py) regenerates the signed coefficient polynomial and compares the entire source of the [formal sign proof](../lean/Universality/Rank.lean). The derivation from the stellar equations and the two changes of coordinate are separate from the kernel proof of that sign.

From the theory directory run

~~~sh
python3 -B rank.py
python3 -B rank_pressure.py
python3 -B rank_direct.py
~~~

The first uses only the standard library. The second requires SymPy. The last checks four rational centres directly through degree ten without the column reductions. These are algebra and model checks. The analytic implication for arbitrary finite lists is given above.
