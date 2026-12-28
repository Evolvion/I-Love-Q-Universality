# Can the quadrupole carry independent information?

## A local result in the GR fluid system

**Claim.** Take a regular stellar model in the conventions of [the response calculation](PROOF.md). Require a strictly decreasing pressure on the annulus used below, regular outward continuation to a transverse surface $p(R)=0$, with nonzero surface pressure derivative, and differentiable dependence of that continuation on the data. A finite, positive surface density suffices for transversality. Piecewise smooth outer layers at fixed pressure thresholds are allowed if all crossings are transverse and the matching is as in that calculation. Assume that the EOS near the centre is analytic with a regular central series. In units of the central energy density, write it as
$$
 \epsilon(p)=1+k(p-p_0)+h(p-p_0)^2+O((p-p_0)^3).
$$
For $p_0>0,\ k>1,\ h\ge0$, there are five smooth perturbations of the EOS supported **strictly inside the core** such that the derivative of
$$
   (\text{five amplitudes})\ \longmapsto\ (M,R,\Lambda,\bar I,\bar Q)
$$
is invertible at the original star. The same holds for $h<0$ whenever the coefficient in (3) below is nonzero. The perturbations can leave the central pressure, central density and entire low-pressure EOS unchanged. If causality is imposed, strict slack on the support keeps it under small perturbations.

For example, consider $\epsilon=\epsilon_s+k p$ with fixed $k>1$ and sufficiently small positive central pressure. The regular solution reaches a transverse finite-density surface. For such a reference star there is an interval of different $\bar Q$ at **exactly fixed** $M,R,\Lambda,\bar I$. No exact function of those four inputs can describe the entire class, even locally. The proof gives no useful lower bound on the width of the interval.

## 1. Centre coordinates and input

Write $x=4\pi\epsilon_c r^2$, $s_0=p_0+1/3$, $D=2x\,d/dx$. Here $\epsilon_c$ in $x$ is the unscaled central density and $p_0=p_c/\epsilon_c$. In the following equations $p,\epsilon$ are measured in units of $\epsilon_c$. Use $z=m_{\rm physical}/r$ and the variables $U,\eta,B$ of the response calculation. Let
$$
 y=(m,\pi,v,e,L)
 =\left( \frac{z/x-1/3}{s_0},\frac{p-p_0}{s_0},
 \frac{U}{x s_0},\frac{\eta}{x},\frac{B}{x}\right).
$$
The control $u$ adds $s_0u(p)$ to the dimensionless density. Set
$$
 \delta=(\epsilon-1)/s_0=k\pi+h s_0\pi^2+\cdots+u,\quad S=1+m+\pi,
 \quad f=1-2x(1/3+s_0m),\quad g=xs_0S/f,
$$
$$
 a_*=[1+p_0+s_0(\delta+\pi)]/f,\quad
 Y=(1+\delta+\pi-2m-2v)/S-2g,\quad b_*=2a_*/3,\quad n_*=xe^2/6.
$$
The projected system becomes $Dy=F(x,y,u)$ with
$$
\begin{aligned}
 Dm&=\delta-3m, & D\pi&=-x a_* S,\\
 Dv&=-2S/f-v(Y+2), & De&=-xe^2-5e+a_*(4+xe),\\
 DL&=(2v/S-4-2xe+2xa_*)L
 +(1+g-xvs_0g)(b_*+n_*)-v(b_*-n_*)/(2S).
\end{aligned} \tag{1}
$$
The centre has $y(0)=(0,0,-1/2,4(1+p_0)/5,(1+p_0)/6)$. All denominators expanded in the checker have unit constant term.

## 2. A finite exact determinant

On the unperturbed solution put $J=F_y,\ G=F_u$ and
$$
 G_0=G,\qquad G_{j+1}=D G_j-JG_j .
 \tag{2}
$$
The determinant of the five columns is
$$
 \det[G_0,G_1,G_2,G_3,G_4]
 = x^4\,\frac{128s_0^2}{1575}
 \left[P_0(p_0)+kP_1(p_0)+k^2P_2(p_0)+hP_3(p_0)\right]+O(x^5).
 \tag{3}
$$

The coefficients of $P_i$ in ascending powers of $p_0$ are

| $i$ | 1 | $p_0$ | $p_0^2$ | $p_0^3$ | $p_0^4$ | $p_0^5$ |
|---|---:|---:|---:|---:|---:|---:|
|0|28810|187245|398175|300105|40365|0|
|1|7414|58083|140525|135657|45801|0|
|2|840|8980|28000|34170|14310|0|
|3|1050|11375|44800|80150|66150|20475|

For the short five-column calculation, retaining the solution of (1) through $x^2$ suffices. For $j=4,3,2$ in descending order replace $G_j$ by $G_j-8G_{j-1}+15G_{j-2}$. These three columns start at order $x$. Consequently any discarded term of order $x^3$ affects the determinant only at order five or higher. The coefficient of order three cancels.

The distributed `python3 -B rank.py` implements the longer [seven-column elimination](BARYONS.md#2-analytic-rank-test) including this minor. It retains jets through $x^4$, uses shifts $3,5,2,7,4,9$ and extracts powers $0,0,1,1,2,2,3$ from the columns.

There is one subtlety. A cubic EOS term in $\pi$ can enter $J$ at order $x^2$ through differentiation. It cannot change this determinant. Freezing the unperturbed density as a function of $x$ during linearization changes $J$ by a matrix $Gv^T$ for a row of feedback coefficients $v^T$. By induction in (2), this adds only linear combinations of earlier columns to each $G_j$, with coefficient one on $G_j$ itself. The determinant is unchanged. For the frozen linearization, density and state values through order $x^2$ suffice. The checker verifies the coefficient with both frozen density and the feedback of the quadratic truncation.

## 3. From rank to distinct stars

Fix an output radius $r_*$ just beyond a small positive core annulus. Let $\Phi(r_*,r)$ be the invertible propagator of the homogeneous linearized system in log radius. The successive log-radius derivatives of $\Phi(r_*,r)G(r)$ are $\Phi(r_*,r)G_j(r)$. Equation (3) is nonzero at all sufficiently small positive radii under the stated conditions. The transported input therefore spans five dimensions in any open interval about such a point. Otherwise a nonzero constant covector annihilating the span would annihilate all five derivatives of orders zero through four.

Choose five points giving independent transported columns. Replace the five point inputs by disjoint smooth bumps of unit integral in log radius and sufficiently small width. The five integrated response columns remain independent by continuity. Since $p$ is strictly decreasing with nonzero derivative there, these inputs can be written as fixed smooth functions of **pressure** using the unperturbed inverse. At zero amplitude the linearization introduces just the desired inputs. The change of their argument with amplitude contributes only at second order. The perturbations vanish near the centre, so no change of the singular initial condition is required.

At $r_*$ the scaled state is invertibly related to $(z,p,U,\eta,B)$. The outward flow takes this fixed-radius section to the zero-pressure section with coordinates $(R,z_R,U_R,\eta_R,B_R)$. The flow can be reversed at each regular interface and at the transverse surface, so its section map is a local diffeomorphism. Finally, $M=Rz_R$, $\partial_\eta\bar I>0$ and $\partial_B\bar Q>0$ at fixed remaining inputs. The tidal fraction has derivative proportional to
$f_R v_K+2c(1-c)h_K>0$ with respect to $U_R$. The observable coordinate change is triangular up to a permutation and invertible.

Apply the inverse function theorem to the five bump amplitudes. Fixing the first four observables leaves the claimed open interval in the fifth. Any strict stability criterion that is open under these perturbations persists if the base model has a margin. No such margin is assumed to follow from rank itself.

**Interpretation.** Exact independence and very accurate approximate relations can coexist. This determinant proves independence. It does not estimate observational precision, singular values in experimental units, or how often large deviations occur in nature.
