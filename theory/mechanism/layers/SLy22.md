# What the five exact matches leave different

For [SLy22](SLy22.txt) one continuous law preserves $M,R,\Lambda,\bar I,\bar Q$ for both reference stars. The following distinctions hold throughout both certified parameter cubes. Interpret the baryon comparison at any matched zero, where the section geometry is identical.

## The ordinary star meets the one-sided criterion

Both ordinary realizations satisfy [UNIFIED](../UNIFIED.md). The core checker verifies the bounds on $A$ and the lower density curve. Monotonicity gives $q=\varepsilon/\bar\varepsilon\le1$. The [reference and mantle checks](../jump_mass.py) supply the remaining profile bounds.

The checker also tests an auxiliary tighter upper-density restriction at $p=17p_t/4$. The wide replacement fails this extra restriction. It is absent from Theorem 1. There is no profile guarantee for the heavy pair.

## Enthalpy and baryon number

Use replacement minus reference. The following intervals are rounded outward. $H_c$ is the central log enthalpy, and $b_N$ is the [scaled enclosed baryon state](../../BARYONS.md) at $p_t$.

| Star | $\Delta H_c$ | $\Delta b_N$ | Fractional change in core baryon number |
|---|---:|---:|---:|
| Ordinary | $[-2.222,-2.221]\,10^{-6}$ | $[-1.530,-1.529]\,10^{-7}$ | $[-3.267,-3.266]\,10^{-7}$ |
| Heavy | $[5.237,5.238]\,10^{-7}$ | $[-2.702,-2.701]\,10^{-8}$ | $[-5.119,-5.118]\,10^{-8}$ |

The sixth terminal entry is the enthalpy drop divided by $s_t=1-1/\tau_c$. The common mantle cancels from the difference. With a common cold-fluid normalization, the conversion factor from $b_N$ to the enclosed baryon number is identical at the matched section. The mantle adds the same number of baryons to each star in a pair. **Total baryon number decreases in both replacements.** The fractions in the table use only the reference core as denominator.

## Replay

Run from the layers directory.

~~~sh
python3 -B verify.py --case SLy22 --mesh both
python3 -B check_sly22.py
~~~

The [independent rational check](check_sly22.py) needs only Python 3. It proves $0.05017<c_s^2<0.99912$ over the altered core, including the two slopes at interior joins. On each knot span, the variable part of $d\varepsilon/dp$ has form $(V+Wt)/(y+vt)^{14/5}$ in local position $t$. Its derivative has an affine numerator whose endpoint signs agree. The ramp has monotone slope.

The same check integrates the enthalpy difference directly. Write $H=\varepsilon_{\rm ref}+p$ and $C=\varepsilon_{\rm alt}-\varepsilon_{\rm ref}$. The integrand in local position is $F=-Cp'/[H(H+C)]$. For a panel of length $h$, integrate its midpoint cubic and bound the remainder by $h^5F_4/80$, where $F_4$ encloses $F^{(4)}/4!$ on the entire panel. All arithmetic rounds outwards on a rational grid. This calculation uses the larger cube of half-width $10^{-18}$, which contains the refined cube.
