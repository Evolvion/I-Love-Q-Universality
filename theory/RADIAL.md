# Radial stability on the specified models

This criterion refers only to the perfect-fluid **barotropic radial** pulsation problem. With the convention $g_{tt}=-e^\nu$ here let $L_m=-\log(f)/2$ and $N_m=L_m+3\nu/2$. For the regular zero-frequency displacement variable $\zeta\sim r^3$ define
$$
 P_s=\epsilon_0 H e^{N_m}/(\kappa r^2),\quad
 Q_s=\epsilon_0 H e^{N_m}(g^2+4g-2P/f)/r^4,\quad
 F_s=P_s\zeta',\quad F_s'=-Q_s\zeta .
$$
Ordinary $r$ derivatives are used in this paragraph. Match $\zeta,F_s$ at slope changes. The interval state uses $W=(\zeta/r^3)/(e^{-N_m}F_s/\epsilon_0)$ with
$$
 DW=\kappa/H+[-3+(A-z)/f+3g]W
 +H(g^2+4g-2P/f)W^2,\qquad W(0)=\kappa_c/(3H_c).
$$
Here $\epsilon_0$ is the fixed physical density unit, $H=\epsilon+p$ in that unit, $P=4\pi r^2p_{\rm phys}$ and $\kappa=d\epsilon/dp$. The radial variable in [the profile verification](mechanism/CERTIFICATE.md#5-radial-stability-on-these-intervals) is $Y=HW$. The equilibrium problem is barotropic. The conversion assumptions at a discontinuity matter.

## Interface term

The regular central displacement and flux are positive. As long as $W$ stays finite and positive on compact annuli they cannot first vanish there, by uniqueness of the linear system. For rapid conversion the flux is continuous and
$$
 W_o-W_i=\frac{1/H_o-1/H_i}{g_t},\qquad \zeta_o-\zeta_i=\sigma F_s,\quad
 \sigma=\frac{r_t^3 e^{-N_m}}{\epsilon_0 g_t}(1/H_o-1/H_i)>0 .
$$
For slow conversion take continuous flux and displacement. The scalar solution on the next phase cannot cross the larger rapid solution. On any smooth interval,
$$
 P_s\psi'^2-Q_s\psi^2=P_s\zeta^2[(\psi/\zeta)']^2+(\psi^2F_s/\zeta)' .
$$
Add the interface term $[\psi]^2/\sigma$ at a rapid transition to the two neighbouring boundary contributions. The result is $(\zeta_o\psi_i-\zeta_i\psi_o)^2/(\sigma\zeta_i\zeta_o)\ge0$. At a slow transition the boundary terms cancel. The central term vanishes. The term at an outer cutoff is nonnegative. Taking its limit for finite-energy trial fields rules out a negative squared frequency, including when the terminal density vanishes.

## Two reference laws

For the following two sharp examples set $J=1.10$ and $\Gamma_{\rm in}=3.8$. As in [the model checker](mechanism/CERTIFICATE.md), the dimensionless material variables are $\rho_{\rm rest}/\rho_0$, $\epsilon_{\rm physical}/(\rho_0 c_{\rm light}^2)$ and $p_{\rm physical}/(\rho_0 c_{\rm light}^2)$ with $\rho_0=10^{15}$ g cm$^{-3}$. Impose equality of $(\epsilon+p)/\rho$ at the interface by taking $\rho_{\rm in}=\rho_{\rm out}(J+x_t)/(1+x_t)$. Match $p=K\rho^{3.8}$ and $\epsilon=a\rho+p/2.8$ on the new high-density branch. Use that phase only to the highest density checked. A causal extension beyond it can always be chosen.

| Mantle | $x_t$ | $\rho_{\rm out}/\rho_0$ approximately | $A_c$ interval | Mass at lower endpoint | Mass at upper endpoint |
|---|---:|---:|---:|---:|---:|
| H4 | 0.0095 | 0.144967 | [0.221,0.225] | [1.3930,1.3955] | [1.4158,1.4183] |
| SLy | 0.038 | 0.429473 | [0.310,0.314] | [1.3914,1.3941] | [1.4050,1.4077] |

Masses are in solar units and rounded outwards. Continuity gives a $1.4\,M_\odot$ star in each case. The [optional check](mechanism/jump_mass.py) uses the regular integration and all the profile comparisons of [models.cpp](mechanism/profile/models.cpp) with a maximum logarithmic density step of $1/256$ and the usual initial factor $0.995$. It covers the whole central interval in four closed cells per law. At the interface, $X$ and the mean density remain continuous, while the mean minus local density increases by $\Delta=\epsilon_{\rm in}-\epsilon_{\rm out}$. For the zero-frequency ratio $Y$ of [the radial criterion](mechanism/CERTIFICATE.md), with $H_i=\epsilon_{\rm in}+p_t$ and $H_o=\epsilon_{\rm out}+p_t$, transfer the upper comparison by
$$
 Y_{\rm out}=\frac{H_oY_{\rm in}+\Delta/g}{H_i}.
$$
This is the [rapid-conversion condition](#interface-term). Slow conversion omits the nonnegative second term. The scalar upper comparison therefore covers both prescriptions. The flux and displacement stay positive in the interior. The rapid-conversion term in the radial quadratic form is nonnegative by the interface factorization, and the zero-density surface uses the same limit as the continuous model. This excludes a negative squared radial frequency in both cases.

For **physical coverage only**, extend each fixed phase to a second, higher central pressure. At $A_c=0.36$ for H4 the enclosed mass is $[2.0755,2.0782]$, and at $A_c=0.56$ for SLy it is $[2.0203,2.0234]$. The two high-mass checks use initial factor $0.99995$ and retain the horizon, causality and both radial comparisons. They omit the profile-sign requirement and make no one-percent claim for these additional stars. They show support above $2\,M_\odot$, without determining the maximum mass or proving stability along the entire intervening sequence.


    python3 theory/mechanism/verify_unified.py --section mantles
