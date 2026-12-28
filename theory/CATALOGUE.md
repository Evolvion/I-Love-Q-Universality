# Can a finite stellar catalogue distinguish a sharp density jump from a continuous transition?

## Result

Fix either of the two [hybrid equations of state](RADIAL.md#two-reference-laws) with an H4 or SLy mantle specified below. The energy density on the inner side of its transition pressure is **1.10 times** that on the outer side. Use the isotropic general-relativistic fluid, static quadrupole tide and uniform slow rotation through second order in [the equations](PROOF.md). Consider any finite list of stars from the indicated central-pressure interval. Include the specified heavier star on the same law if desired.

**Finite-catalogue theorem.** For every such list and every $1\le J\le1.10$, there is **one** causal barotrope, shared by that entire list, whose only possible density discontinuity has ratio $J$ at the same pressure. It gives each listed star exactly the same

$$
             M,\quad R,\quad \Lambda,\quad \bar I,\quad \bar Q .
$$

It retains the low-pressure law, the central pressure, energy density and enthalpy of every listed star, and the same equilibrium solution and projected response variables from the transition pressure outwards. For $J=1$ the density is continuous. Both the original and the replacement models have no negative squared frequency in the stated barotropic radial problem. The ordinary-mass stars in the list remain in the [one-percent class](mechanism/UNIFIED.md). Each list can include a $1.4\,M_\odot$ star and a star heavier than $2\,M_\odot$. The one-percent assertion does not extend to the heavier star.

The [seven-state extension](BARYONS.md) simultaneously fixes the total baryon number under its additional thermodynamic hypotheses. The six-state proof below is useful when that extra constraint is unnecessary.

The order of the quantifiers matters. The replacement can depend on the finite list. We do not exhibit two different laws that agree on a complete mass–radius curve. The continuous alternative has a very soft layer of positive pressure width. No lower bound on that width or its sound speed is claimed. A law without a density discontinuity may still have a phase change.

**Consequence.** On this family, even a noiseless catalogue leaves the entire interval $[0,0.10]$ possible for the fractional sharp jump $(\epsilon_i-\epsilon_o)/\epsilon_o$. A single estimate based solely on these data has worst-case absolute error at least $0.05$, or five percentage points. This concerns the *discontinuous part* of the density change. The continuous alternative retains a rapid variation of similar total size. It does not show that the data cannot constrain softening over a resolved pressure range.

This is an analytic existence argument with exact polynomial identities and computer-assisted hypotheses for the specified stellar examples. No separate interval run has isolated a positive smoothing width for an arbitrary list. Section S10 of the appendix treats two finite widths separately.

## 1. The stars to which the result applies

Write $\chi=p_c/\epsilon_c$, $A_c=25\chi/[11(1+\chi)]$. On each low-pressure branch use the [specified piecewise-polytropic approximation](mechanism/profile/polytropes.hpp) up to $p_t/\epsilon_o=x_t$ on layer 4, counting from zero. At that pressure put $\epsilon_i=1.10\epsilon_o$ and match a constant adiabatic index $\Gamma=3.8$ above it. The [construction and mass check](mechanism/jump_mass.py) fixes the normalization without rescaling individual stars.

| Mantle | $x_t$ | Ordinary interval in $A_c$ | Endpoint masses bracketing $1.4\,M_\odot$ | Heavier $A_c$ | Heavier mass in $M_\odot$ |
|---|---:|---:|---|---:|---:|
| H4 | 0.0095 | 0.221–0.225 | 1.3930–1.3955 and 1.4158–1.4183 | 0.36 | 2.0755–2.0782 |
| SLy | 0.038 | 0.310–0.314 | 1.3914–1.3941 and 1.4050–1.4077 | 0.56 | 2.0203–2.0234 |

These rows use different laws. Choose one row at a time. The mass brackets use continuity, so no uniqueness of the star at a specified mass is required. Only pressures through the highest model enter. A common causal continuation can be attached beyond that pressure. The replacements keep the same energy-density law near every selected central pressure. Any additional lower-pressure stars entirely below $p_t$ are unchanged as well.

Three features of the [computer-assisted checks](RADIAL.md) will be used. The smooth core has strict causal slack on compact interior pressure intervals. The ordinary stars pass strict background comparisons at positive interior radius, including the two traces of the jump. For all indicated stars the regular zero-frequency radial solution passes strict finite upper comparisons through an outer cutoff and the remaining tail. We use these open inequalities in section 5.

## 2. Local control of the central solution

The [five-variable calculation](RANK.md) supplies the conventions. We need the state only at **positive** pressure. No assumption about a nonzero surface pressure derivative is necessary. Work in units of the central energy density, so the normalized central pressure is $c=\chi$. Here $c$ is not mass compactness. Put $s_0=c+1/3$ and $x=4\pi\epsilon_c r^2$ in geometric units. Near the centre let

$$
 \epsilon(p)=1+k(p-c)+h(p-c)^2+j(p-c)^3+O((p-c)^4).
$$

Add to the five state entries of [equation (1) of the rank calculation](RANK.md) the **enthalpy drop**
$$
  H_d(r)=\int_{p(r)}^{p_c}\frac{dp}{\epsilon(p)+p},
  \qquad D H_d=g,\qquad D=d/d\log r.
$$

Regular analytic central series exist on the constant-index inner phase. For example subtract the central value in the displayed system, giving $2xY'=J_0Y+O(x+|Y|^2)$. In triangular order the eigenvalues of $J_0$ are $0,-3,-5,-5,-5,0$. With $Y=O(x)$ the remainder can be integrated against $t^{-J_0/2}dt/(2t)$ at $tx$ from 0 to 1. The factor $O(tx)$ makes any logarithms from zero eigenvalues integrable. In the norm $\sup |Y(x)/x|$ this is a contraction in a fixed sufficiently large ball for small disk radius. The analytic coefficients and the integral give the regular analytic branch. All later controls are supported away from $x=0$.

For a density input $s_0 u(p)$ let $J_y$ be the state Jacobian of the log-radius field and $G$ its input derivative. Along the reference model form $G_0=G$, $G_{i+1}=DG_i-J_yG_i$. The sixth equation has no feedback from $H_d$ into the others. Define

$$
\begin{aligned}
 P(c,k,h)={}&14405+72015c+91065c^2+13455c^3\\
   &+ k(1+c)(3707+19774c+15267c^2)\\
   &+10 k^2(1+c)(42+344c+477c^2)\\
   &+175h(1+c)^2(1+3c)(3+13c).
\end{aligned}
$$

The leading coefficients of the five- and six-dimensional determinants are

$$
\begin{aligned}
 \det_5 &= \frac{128}{1575}s_0^2(2+3c)P\,x^4+O(x^5),\\
 \det_6 &= \frac{256}{175}(1+c)(5+k)s_0^4P\,x^6+O(x^7).
\end{aligned} \tag{1}
$$

Here $\det_m$ uses the first $m$ entries of $G_0,\ldots,G_{m-1}$. The [rational calculation](rank.py) verifies both identities with and without density feedback. Subtract $8G_{i-1}-15G_{i-2}$ from $G_i$ for descending $i\ge2$. Each changed column is divisible by $x$. After dividing those columns by $x$, the six-column determinant is needed through degree two, so original jets through degree three suffice. The cubic coefficient $j$ cancels. Differentiating higher EOS terms does not spoil the calculation. The change to $J_y$ from density feedback always has form $Gv^\top$ and therefore only adds earlier columns in the recurrence.

For a constant adiabatic index in the thermodynamic convention $\Gamma=(\epsilon+p)(dp/d\epsilon)/p$,

$$
 k=\frac{1+c}{\Gamma c},\qquad h=\frac{1+c-\Gamma}{2\Gamma^2 c^2}.
$$

After substitution, $2\Gamma^2 c^2P$ is the sum of
$28810\,\Gamma^2 c^2-525\,\Gamma+1365$ and a polynomial with nonnegative coefficients in $c,\Gamma$. The displayed quadratic has negative discriminant for $c\ge1/20$. Thus **every constant-index centre with $c\ge1/20$ and $\Gamma>0$ has full rank**. Strict causal slack is an additional condition for perturbing within a causal class. Our examples satisfy both. More generally the same rank test works for any regular analytic central EOS with $P\ne0$ and $k>1$.

### Check in a second coordinate

The [independent derivation at fixed pressure](rank_pressure.py) uses $s=2(c-p)/[(c+1/3)(1+c)]$ in central density units, where $c$ is the normalized central pressure. Section 3 of the [seven-state extension](BARYONS.md#3-a-separate-calculation-at-fixed-pressure) gives the change of variables, the determinant conversion factors and the agreement of the five-, six- and seven-state tests.

## 3. From local rank to one equation of state for many stars

At a fixed radius just beyond a small central annulus let $\Phi$ denote the propagator for the linearized system from a variable inside radius to the fixed radius. The derivatives in log radius of $\Phi G$ are $\Phi G_i$. Equation (1) implies that these transported inputs span all six directions on any sufficiently small open central annulus. Otherwise one constant nonzero covector would annihilate the function and all five derivatives. Choose six points with independent transported inputs. Disjoint smooth bumps of unit integral around these points give six independent integrated columns by continuity. They can be written as fixed smooth functions of pressure using the strictly monotone reference pressure. Movement of the pressure argument does not add a first-order term at zero bump amplitude.

Continue the six outputs to the section $p=p_t$, taking the inner limit for the reference. The section data are $(r,z,U,\eta,B,H_d)$. A fixed-radius section with pressure as a variable and a fixed-pressure section with radius as a variable are locally related by a diffeomorphism. The equation $dp/d\log r=-(\epsilon+p)g$ is strictly negative there, and the regular flow can be solved backwards. Use positive-pressure matching in the projected variables of [the stellar equations](PROOF.md). This proves that the six section responses to the six amplitudes have nonsingular derivative.

Sort the distinct central pressures of the chosen catalogue as $p_t<p_1<\cdots<p_N$, and set $p_0=p_t$ in this paragraph. For star $i$ choose its six bumps inside $(p_{i-1},p_i)$, arbitrarily close to but separated from $p_i$. A lower-pressure star never samples these changes. The derivative of the simultaneous map from $6N$ bump amplitudes to $6N$ section entries is **block lower triangular with invertible diagonal blocks**. All changes are to one function $\epsilon(p)$. The proof does not choose a different law for each star.

This gives more than parameter counting. Invertibility guarantees that all sufficiently small target corrections can actually be made. It gives no useful condition number when two central pressures are close.

## 4. Trade a sharp density jump for a continuous layer

Let $\epsilon_+(p)$ be the reference high-density phase. Write $\Delta=\epsilon_+(p_t)-\epsilon_o$ and choose $0\le d\le\Delta$ as the desired *remaining* discontinuity. For pressure width $\delta>0$ leave the outer phase unchanged, and on $p_t\le p\le p_t+\delta$ use the inner trace

$$
 \epsilon_{d,\delta}(p)=\epsilon_+(p)
       -(\Delta-d)\left(1-\frac{p-p_t}{\delta}\right). \tag{2}
$$

The residual jump ratio is $J=1+d/\epsilon_o$. Above the layer retain $\epsilon_+$ plus the controlled bumps. Take $\delta$ below the first bump and below all selected central pressures relative to $p_t$. The derivative within the layer is $\epsilon_+'+(\Delta-d)/\delta>1$. Thus its sound speed is positive and subluminal. At the edges a slope may change. The same causal inequalities persist on all bump supports for small enough amplitudes because they are a finite union of compact intervals with strict slack.

Use fractional layer position as coordinate. The right sides of the five projected pressure equations and the enthalpy equation involve density but **no density derivative**. They are smooth in the state and density around the reference interface. On the fixed unit interval they acquire a common prefactor $\delta$, so the transfer tends to identity with its first derivatives in the state and bump amplitudes. The extended map at $\delta=0$ is smooth. One can equivalently extend to signed $\delta$ just for the implicit function theorem, using the analytic high phase and the regular equations at $p_t>0$.

At $\delta=0$ and zero amplitudes the target section data are attained for every $d$. Section 3 gives an invertible Jacobian with respect to the amplitudes, independent of $d$ there. The implicit function theorem therefore gives amplitudes tending to zero that restore **all** the section data for every sufficiently small positive $\delta$. Compactness of $[0,\Delta]$ allows a common small width for a fixed finite catalogue. For $d=\Delta$ the original law already works.

Continue outwards through the common mantle. Equal $(r,z,U,\eta,B)$ at equal pressure imply identical solutions there and identical exterior readouts by uniqueness. The projection accounts for the jump of the usual tidal logarithmic derivative. No extra jump is to be applied to $U$ or $B$. Even when density vanishes at the surface the solutions are already identical at every positive mantle pressure and have the same limits.

Matching $H_d$ also fixes the central enthalpy relative to the surface. If a cold-fluid number density $n$ is desired, normalize it in the common mantle and use $d\log n=d\epsilon/(\epsilon+p)$ within phases, with continuous $(\epsilon+p)/n$ at an equilibrium transition. Then
$$
 d\log[(\epsilon+p)/n]=dp/(\epsilon+p).
$$
Hence the number density at each centre is unchanged too. This is a local thermodynamic statement. Equality of total baryon number requires the seventh state in [the extension](BARYONS.md).

## 5. Checks that require more than continuity of the five observables

### Profile membership

The [ordinary-mass interval verification](mechanism/jump_mass.py) checks strict inequalities for the background, using [the stellar enclosure routine](mechanism/profile/models.cpp) on both sides of the jump. Near each centre the law of that star is unchanged. Before entering any support its solution is identical. In the common outer mantle it is identical by the matching. On the remaining compact pieces away from the narrow layer, the strict comparisons persist by continuous dependence. For the layer itself, as $\delta\to0$, pressure, radius, mass and mean density converge uniformly to the interface data. The local density runs between the two original traces up to $o(1)$. At these fixed background coordinates the allowed values of $q=\epsilon/\bar\epsilon$ form an interval, and both limiting traces lie strictly inside it. If the two radial rows meet there, the verification tests both rows at the seam. Thus the whole layer passes for sufficiently small $\delta$. This uses the profile theorem directly. The replacement need not pass the more restrictive input-only tests.

### Radial stability

A bare continuity argument for the equilibrium alone would be insufficient, since $d\epsilon/dp$ in (2) can diverge. Use the regular [zero-frequency variable](RADIAL.md) $W=(\zeta/r^3)/(e^{-N_m}F_s/\epsilon_0)$, measuring pressure and density in common units. Let $H=\epsilon+p$, $S=\bar\epsilon/3+p$, $g=(m/r+4\pi r^2p)/(1-2m/r)$ in geometric units. On any smooth segment with outward parameter $v$, $a=-dp/dv$ and $b=-d\epsilon/dv$, the radial equation gives

$$
 \frac{dW}{dv}
  =\frac{b}{gH^2}+
  \frac{a}{H}\left(\frac H S+2-\frac3g\right)W+
  a\left(g+4-\frac{2p}{S}\right)W^2. \tag{3}
$$

A direct way to see the cancellation is to put $U_r=W-1/(gH)$. With $dg/dv=(a/H)[(H+2p)/S-1+(H/S-2)g]$, (3) becomes
$$
 \frac{dU_r}{dv}=a\left[\left(g+4-\frac{2p}{S}\right)U_r^2+
 \frac{gH/S+4g+5-4p/S}{gH}U_r+\frac{1+2g}{g^2HS}\right].
$$
The large density derivative has disappeared. $U_r$ is continuous at a rapid interface. The [Lean calculation](../lean/Universality/Layer.lean) checks both cancellations and the layer estimate conditional on a bound for this drift.

Across (2), $v=(p_t+\delta-p)/\delta$, $a=\delta$, $b=\Delta-d+\delta\epsilon_+'(p)$. At this positive-pressure interface $g,H,S$ are bounded away from zero. The initial $W$ stays bounded by convergence on the inner phase. The limiting equation on $[0,1]$ is a bounded forcing with the last two terms zero. Uniform convergence follows by ordinary continuous dependence on a compact tube around this finite limiting solution. Write $H_i=\epsilon_o+\Delta+p_t$, $H_d^*=\epsilon_o+d+p_t$ and $H_o=\epsilon_o+p_t$. The limiting layer increment is
$$
 \frac{1}{g_t}\left(\frac1{H_d^*}-\frac1{H_i}\right).
$$
For rapid conversion the remaining jump adds $(1/H_o-1/H_d^*)/g_t$ in the limit. The sum is **exactly the rapid-conversion increment of the original jump**. For slow conversion the discrete increment is omitted, so the resulting $W$ is smaller. Positive solutions cannot cross on the common subsequent smooth layers by scalar uniqueness. Positive forcing at zero keeps the regular ratio positive.

Consequently, for the rapid case the perturbed regular ratio converges to the verified finite reference solution through any fixed outer cutoff. Its positive, finite bound persists there, including the bridge. The high-mass reference also passed that check. The common outer layer has the strict tail bound $Y=HW<1000$ at the cutoff and a negative rate at $1000$ all the way to the surface, as checked by the routine named “surface” in [models.cpp](mechanism/profile/models.cpp). The same comparison thus applies to these perturbed initial values and the smaller slow-conversion values. The [zero-mode factorization](RADIAL.md) excludes a negative squared radial frequency. This uses the specified barotropic laws, without a claim about a positive frequency gap, other conversion kinetics or nonradial stability.
