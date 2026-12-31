# How far can the one-percent guarantee extend?

Even an arbitrary nonlinear estimator of $\bar Q$ from $(M,\Lambda)$ cannot achieve one-percent relative error on all stable causal barotropes. A counterexample can have **continuous density throughout the fluid**, apart from the final drop to vacuum. Both members of each pair below have a positive surface density. Each lower member has $c_s^2=1$ throughout. These extreme equations of state test the proposed guarantee under the stated assumptions. They are poor proxies for ordinary neutron stars with a crust.

## Two exact obstructions

Take the lower-$\bar Q$ member of each pair to have $\epsilon=1+p$ in its own units. The higher-$\bar Q$ laws use $\epsilon(0)=1$ at **zero pressure**. They have the following forms.

* **R.** For $p_j=0.08j$ and $0\le j<24$, take $dp/d\epsilon=0.017(j+4)$ on $[p_j,p_{j+1}]$. Match the density continuously at all joins. Take $p_c=1.92$. Extend with $dp/d\epsilon=1$ above the last join.
* **J.** Take $\epsilon=1+p/0.36$ until $p=0.16$, then $\epsilon=3.23+(p-0.16)/0.68$ until $p=0.34$. Extend continuously above $0.34$ with $dp/d\epsilon=1$. Take $p_c=0.73$. There is one interior density jump at $0.16$.

The target $\Lambda$ is the value of the higher-$\bar Q$ member. The low member's central pressure is allowed to vary across the indicated bracket. Values in the table are outward bounds or conservative lower bounds.

| Pair | Matched $\Lambda$ | Low pressure bracket | Higher $\bar Q$ | Lower $\bar Q$ throughout bracket | Minimax error exceeds |
|---|---|---|---|---|---|
| R | [155.7566564, 155.7566567] | [0.25307981, 0.25307982] | [4.1666705, 4.1666706] | [4.0756794, 4.0757273] | 1.103% |
| J | [191.5122252, 191.5122255] | [0.23736852, 0.23736854] | [4.4395672, 4.4395674] | [4.3508261, 4.3510354] | 1.007% |

The [interval program](matched_width.cpp) proves opposite strict signs for $\Lambda_{\rm low}-\Lambda_{\rm high}$ at the endpoints. The regular solutions depend continuously on pressure over the bracket. Thus the match exists even without monotonicity of $\Lambda$. The quadrupole enclosures cover every candidate in the bracket. For two positive values $a<b$ of the target at identical input, the least possible worst relative error is $(b-a)/(a+b)$. Equating $z/a-1=1-z/b$ gives the optimal single prediction $z=2ab/(a+b)$. Even this prediction fails.

Each law can be given its own density scale to put both stars at one physical mass, since changing the scale leaves $\Lambda,\bar I,\bar Q$ invariant. Fix each scale once. For R the common mass is $1.6\,M_\odot$ and two other models on those same laws at central pressures 8 and 0.5 have masses above 2.108 and 2.214 solar masses. For J the common mass is $1.4\,M_\odot$ and pressures 4 and 1.4 give masses above 2.099 and 2.458 solar masses. These are individual witnesses. The calculation does not locate a global maximum mass or impose common low-density matter. Both pressure brackets and the heavier examples pass the [radial sign argument](../RADIAL.md), including the rapid-conversion transfer at the jump. The slow solution is bounded above by the rapid one.


## The high member of J along a sequence

The density ratio at the transition is $3.23/(1+0.16/0.36)=2.23615\ldots$. The [numerical diagnostic](../../validation/j_branch.py) keeps the high law and its density scale fixed. The mass falls immediately above $p_c=0.16$ and reaches a local minimum near $0.31084$. The high member at $0.73$ lies on the subsequent rising branch. The pressure near $0.23737$ belongs to the low law.

In the notation of the [radial equations](../RADIAL.md), evolve $a_F=\zeta/r^3$ and $b_F=e^{-N_m}F_s/\epsilon_0$ with $b_F(0)=1$. This avoids a singular quotient when $b_F$ crosses zero. Only rapid conversion adds $b_F(1/H_o-1/H_i)/g_t$ to $a_F$ at the outward jump. The rapid surface flux is negative at the sampled interior pressures just beyond onset and crosses zero near the mass minimum. This supports an intervening unstable segment under rapid conversion. The slow surface flux stays positive in the sampled models. The [interface conditions](https://doi.org/10.3847/1538-4357/aabfbf) matter. A turning point alone does not classify the modes for both prescriptions.

The scan is numerical. The certificate for the selected stars is independent of it.

## Reproduction

    python3 -B validation/j_branch.py


    python3 theory/mechanism/verify_unified.py --section limits --refined
