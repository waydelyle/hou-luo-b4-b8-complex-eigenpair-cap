# Whole-Line Rigorous Computer-Assisted Proofs of the 1D Hou-Luo Backward Self-Similar Blow-Up Hierarchy B3 to B8 and a Complex-Conjugate Unstable Eigenpair at B8

Wayde Lyle (Independent, Isle of Man), 2026-12-29.

All numerical enclosures below come directly from the seven certified JSON artifacts in `certificates/` and are rounded strictly outward.

**How to read this document.** Sections 1 and 2 state the setting, prior-art context, and main theorems. Sections 3 to 7 present the analytical fixed-point and contraction arguments. Section 8 records the verified Radii-Polynomial inequalities in exact rational arithmetic and FLINT ball arithmetic (`flint.arb`, `flint.acb`), together with the proofs of $C^\infty(\mathbb R)$ regularity and algebraic simplicity. Section 9 presents the conditional non-compactness obstruction and numerical diagnostics for 2D half-plane Incompressible Porous Media (IPM), where no existence CAP is claimed. Sections 10 and 11 state the exact scope, non-claims, and verification caveats.

---

## 1. Setting and Prior-Art Context

### 1.1 Equation and self-similar profiles

On the real line $\mathbb R$, with vorticity $\omega$ odd and density $\theta$ even in $x$, and Hilbert transform $Hf(x)=\frac{1}{\pi}\,\mathrm{p.v.}\!\int_{\mathbb R}\frac{f(y)}{x-y}\,dy$, the 1D Hou-Luo model reads

$$\omega_t+u\,\omega_x=\theta_x,\qquad \theta_t+u\,\theta_x=0,\qquad u_x=H\omega,\quad u(0,t)=0. \tag{1.1}$$

Set $\tau=T-t$, $X=x/\tau^{c}$, $\omega=\tau^{-1}W(X)$, $\theta=\tau^{c-2}\Theta(X)$, and $u=\tau^{c-1}U(X)$. A **backward self-similar blow-up profile** is a triple $(W,\Theta,c)$ satisfying

$$W+(cX+U)W_X=\Theta_X,\qquad (cX+U)\Theta_X=(c-2)\Theta,\qquad U_X=HW,\quad U(0)=0, \tag{1.2}$$

normalized by $\Theta(X)=X^2+O(X^4)$ as $X\to 0$. Any smooth nonzero profile yields an exact smooth finite-time blow-up solution of (1.1) for $t<T$ with $\sup|\omega(\cdot,t)|=\tau^{-1}\sup|W|\to\infty$.

### 1.2 Linearization

Introducing logarithmic blow-up time $\sigma=-\log\tau$ at fixed scaling exponent $c$, perturbations $(f,\Phi)$ around $(W,\Theta)$ obey $\partial_\sigma(f,\Phi)=\mathcal L_W(f,\Phi)$, where

$$\mathcal L_W(f,\Phi)=\big(-f-(cX+U)f_X-U_fW_X+\Phi_X,\ (c-2)\Phi-(cX+U)\Phi_X-U_f\Theta_X\big),\quad (U_f)_X=Hf,\ U_f(0)=0. \tag{1.3}$$

### 1.3 Relation to prior work

This work builds on and connects to several lines of research on self-similar blow-up, unstable singularities, and computer-assisted spectral analysis:

- **1D Hou-Luo stable and unstable blow-up profiles:** Chen, Hou, and Huang (Ann. PDE, 2022, [arXiv:2106.05422](https://arxiv.org/abs/2106.05422)) established the first rigorous computer-assisted proof (CAP) of the stable ground-state smooth self-similar blow-up profile (`B0`) of (1.1).
- Huang, Qin, Wang, and Wei ([arXiv:2308.01528](https://arxiv.org/abs/2308.01528)) gave an analytic proof of exact self-similar finite-time blowup of the Hou-Luo model with smooth profiles.
- Huang and Li (`arXiv:2611.37084`) gave a purely analytic proof of asymptotically self-similar finite-time blow-up of the generalized Constantin-Lax-Majda (gCLM) and 1D Hou-Luo models from compactly supported smooth data via finite-codimension stability analysis. Chen, Huang, and Li (`arXiv:2604.01868`) investigated singular (unbounded) two-stage self-similar blow-up profiles for 1D Hou-Luo and 2D Boussinesq numerically, while Xu (`arXiv:2607.19762`) analyzed the spectral picture of self-similar collapse in the Constantin-Lax-Majda equation.
- The author's [numerical study](https://github.com/waydelyle/hou-luo-unstable-blowup-hierarchy) ([doi:10.5281/zenodo.25756826](https://doi.org/10.5281/zenodo.25756826)) identified the B1 to B8 hierarchy and the B8 complex pair numerically. This work rigorously certifies B3 through B8 and the pair around the true B8 profile.
- **Companion unstable Hou-Luo CAP repositories:** Our earlier companion studies (`https://github.com/waydelyle/hou-luo-b1-rigorous-cap` and `https://github.com/waydelyle/hou-luo-unstable-hierarchy-cap`, Zenodo DOI `10.5281/zenodo.25765631`) rigorously certified the first three unstable profiles `B1`, `B2`, and `B3` together with real unstable eigenpairs using piecewise-affine hat projections. Because hat-projection dimensions grow roughly as $155{,}238$ by `B8`, higher branches `B4` to `B8` and complex-conjugate unstable eigenpairs remained open until the physical-coordinate cubic Legendre panel and second-primitive adjoint formulation developed here.
- **Computer-assisted spectral proofs for self-similar profiles in other PDEs:** Rigorous CAPs of self-similar singular profiles and unstable eigenvalues of their linearizations have been established in other fluid and dispersive PDEs, notably Dahne and Figueras (`arXiv:2410.05480`, radial self-similar singular profiles for NLS and complex Ginzburg-Landau), Dahne and Sverak (`arXiv:2609.08985`, computer-assisted proof of an unstable eigenvalue around a forward self-similar complex Ginzburg-Landau profile yielding non-uniqueness after blow-up), Hou, Wang, and Yang (`arXiv:2509.25116`, computer-assisted non-uniqueness of Leray-Hopf solutions to unforced 3D Navier-Stokes), and Cadiot, Ionescu, Jia, and Palasek (`arXiv:2611.27984`, computer-assisted correction of a linearly unstable forward self-similar axi-symmetric swirl-free Navier-Stokes profile). Accordingly, the novelty of Theorem 2 is strictly scoped to **smooth backward (blow-up) 1D Hou-Luo self-similar profiles**, providing the first rigorous computer-assisted certification of a complex-conjugate unstable eigenpair around a true certified smooth backward Hou-Luo blow-up profile (`W*_8`).
- **Numerical unstable singularity hierarchies and 2D IPM:** Wang et al. (`arXiv:2509.14185`) and Wang, Leger, Lai, and Buckmaster (`arXiv:2511.22819`) numerically discovered and refined unstable self-similar singularities in 1D CCF, 2D Incompressible Porous Media (IPM), and 2D Boussinesq / 3D Euler, explicitly noting that rigorous CAP validation remains open. Section 9 explains why the direct finite-rank projection strategy encounters a structural non-compactness obstruction for 2D half-plane IPM.

### 1.4 Variables and weighted spaces

For $X=e^s>0$, write $'=d/ds$, $\beta=\frac{1}{4}$, $k=\frac{2}{\pi}$, and

$$\omega_0(X)=\frac{X}{(1+4X^2)^{5/8}},\quad K(r)=-\frac{e^r}{\pi}\log\left|\frac{1+e^r}{1-e^r}\right|,\quad D=K+k,\quad (K*h)(s)=\int_{\mathbb R}K(r)h(s+r)\,dr,\quad \ell(h)=\frac{4}{\pi}\int_{\mathbb R}h\,ds.$$

Let $\mathbf X$ be the Banach space of measurable functions $h$ with $\|h\|=\operatorname{ess\,sup}_{\mathbb R}|h|/\omega_0<\infty$, and let $\mathbf X_{\mathbb C}$ be its complexification. For profiles we use the equivalent weighted norm $\|h\|_\alpha=\operatorname{ess\,sup}|h|/(\omega_0\alpha)$ with the piecewise-constant step weight $\alpha=0.07+\sum\eta_l 1_{I_l}\le 1$:

| Branches | Layer increments $\eta_l$ on intervals $I_l$ in $s=\log X$ |
|---|---|
| B3 to B7 | 0.09 on [-1.25, 2], 0.13 on [-1, -0.25], 0.23 on [-0.8, -0.4375], 0.48 on [-0.71875, -0.528125] |
| B8 | 0.05 on [-1.25, 1], 0.08 on [-1, -0.25], 0.15 on [-0.75, -0.43], 0.65 on [-0.65, -0.475] |

Since $0.07\le\alpha\le 1$, $\|h\|\le\|h\|_\alpha\le\|h\|/0.07$. For $W\in\mathbf X$, define

$$c=-2+\ell(W),\quad a=c-2,\quad V=c+K*W=\tfrac{a}{2}+Z,\quad Z=D*W,\quad P=\exp\Big(s+\int_{-\infty}^s\big(\tfrac{a}{V}-2\big)\Big),\quad Q=\frac{aP}{V}. \tag{1.4}$$

With $\Theta=XP$ and $U=X(V-c)$, system (1.2) on $X>0$ reduces to the single nonlocal ODE $W+VW'=Q$.

### 1.5 Spectral class and symmetry modes

Let $\mathcal E$ denote the space of pairs $(f,\Phi)$ with $f$ odd, $f|_{X>0}\in\mathbf X_{\mathbb C}$, $\Phi$ even with $\Phi/(XP^*)$ bounded near $0$, and both components locally absolutely continuous on $(0,\infty)$. An eigenvalue $\mu$ is **algebraically simple in $\mathcal E$** if its eigenspace in $\mathcal E$ is one-dimensional and $(\mathcal L_{W^*}-\mu)(f_2,\Phi_2)=(f,\Phi)$ has no solution in $\mathcal E$.

With $U_f(0)=0$, the normalized operator has spatial translation eigenvalue $c/2-1$. The unnormalized translation mode has value $c$. Checking separation from $c$ as well is a conservative extra test. Spatial translation has opposite parity. The remaining comparison values are $0$ (spatial dilation), $c-2$ (density shift) and $1$ (time translation). The unstable index $\operatorname{ind}(B)$ counts eigenvalues of $\mathcal L_{W^*}$ in $\mathcal E$ with $\operatorname{Re}\mu>0$, excluding these five symmetry values, counted with algebraic multiplicity.

---

## 2. Main Results

> **Theorem 1 (Backward self-similar blow-up profiles B3 to B8).** For $j=3,\dots,8$, let $\bar W_j$ be the explicit nonnegative piecewise polynomial stored in `certificates/panels/bj_panels.json.gz`. There exists a smooth solution $(W_j^*,\Theta_j^*,c_j)$ of (1.2) on all of $\mathbb R$ with $\|W_j^*-\bar W_j\|_\alpha\le r_0$, and $W_j^*$ is the unique zero of $W-G(W)$ (Section 4) inside the closed $\|\cdot\|_\alpha$ ball of certified uniqueness radius $r_*$ about $\bar W_j$:
>
> | Branch | Outward enclosure of $c_j$ | $r_0\le$ | Certified uniqueness radius $r_*$ | $\inf V\ge$ |
> |---|---|---:|---:|---:|
> | B3 | `[2.210916421908815563966598146394, 2.210916421908815563966598147413]` | `1.7187e-28` | `4.7169e-9` | `0.059120` |
> | B4 | `[2.166680593355177773503481161095, 2.166680593355177773503481161800]` | `1.1891e-28` | `7.1197e-10` | `0.042691` |
> | B5 | `[2.137726784278592424500937445939, 2.137726784278592424500937447457]` | `2.5595e-28` | `6.9104e-11` | `0.032801` |
> | B6 | `[2.117310210613045143812573853609, 2.117310210613045143812573858434]` | `8.1404e-28` | `6.9160e-12` | `0.026283` |
> | B7 | `[2.102145569057539603092745305274, 2.102145569057539603092745322794]` | `2.9563e-27` | `8.1104e-13` | `0.021719` |
> | B8 | `[2.090440447569840228881208624459, 2.090440447569840228881208665205]` | `6.8755e-27` | `1.7653e-13` | `0.018385` |
>
> For every $j=3,\dots,8$, $W_j^*>0$ on $(0,\infty)$, and the odd extension of $W_j^*$ together with the even function $\Theta_j^*=X^2+O(X^4)$ belong to $C^\infty(\mathbb R)$. The six intervals for $c_j$ are pairwise disjoint with $c_8<c_7<c_6<c_5<c_4<c_3$ and adjacent gaps exceeding $0.011705$, certifying six distinct solutions.

The numerical centers each show one maximum of $W$ and one trough of $V$ on the positive half-line. The weighted sup-norm balls do not certify these counts of extrema.

The lower and upper endpoints of $c_j$ agree to 27, 28, 27, 27, 26, and 26 significant digits for B3 through B8, respectively.

> **Theorem 2 (Complex-conjugate unstable eigenpair around true $W_8^*$).** Let $W_8^*$ be the true certified B8 profile of Theorem 1. The linearized operator $\mathcal L_{W_8^*}$ has a complex-conjugate pair of eigenvalues $\lambda_8$ and $\overline{\lambda_8}$ satisfying the outward enclosures
> $$\operatorname{Re}\lambda_8\in[0.5871924599921775,\ 0.5871924599921808],\qquad \operatorname{Im}\lambda_8\in[0.0222821035804152,\ 0.0222821035804184].$$
> In particular, $0<\operatorname{Re}\lambda_8<1$ and $\operatorname{Im}\lambda_8>0.02228210358>0$. The corresponding eigenfunctions $(f,\Phi)$ and $(\bar f,\bar\Phi)$ are nontrivial, with $f$ odd, $\Phi$ even, $\Phi(X)=X^2+O(X^4)$, and $(f,\Phi)\in C^\infty(\mathbb R;\mathbb C)^2$. Both $\lambda_8$ and $\overline{\lambda_8}$ are algebraically simple in $\mathcal E$. Across the full eigenvalue rectangle and full $c_8$ interval, the distances from all five real symmetry values satisfy:
>
> | Symmetry value | $0$ | $c_8/2-1$ | $c_8-2$ | $1$ | $c_8$ |
> |---|---:|---:|---:|---:|---:|
> | Lower bound on $|\lambda_8 - \mu_{\mathrm{sym}}|$ | `> 0.587615` | `> 0.542430` | `> 0.497251` | `> 0.413408` | `> 1.503413` |
>
> Consequently, $\operatorname{ind}(B_8)\ge 2$.

At full 30-digit certificate precision, the outward endpoints are `[0.587192459992177593352339481195, 0.587192459992180767603971469160]` for $\operatorname{Re}\lambda_8$ and `[0.022282103580415215419549665834, 0.022282103580418389671181653799]` for $\operatorname{Im}\lambda_8$. When rounded outward to 16 decimal places, the certified lower bound on $\operatorname{Re}\lambda_8$ is strictly `0.5871924599921775`.

> **Proposition 3 (2D half-plane IPM, conditional non-compactness obstruction).** Let $(H,U,\lambda)$ be a smooth self-similar profile of the 2D Incompressible Porous Media (IPM) equation on the upper half-plane, with $V=(1+\lambda)y+U$, and suppose there exists an interior point $y_0$ where $\lambda H V_2\neq 0$. Let $\mathcal B$ be a Banach space on which the linearized fixed-point operator $T_0$ of (9.2) is bounded, and assume that near $y_0$ the norm of $\mathcal B$ is equivalent to $L^2$ on functions supported in a neighborhood of $y_0$ and that restriction to that neighborhood is bounded into $L^2$. Then $T_0$ is not compact on $\mathcal B$, and $\inf_\Pi\|(I-\Pi)T_0\|>0$ over all bounded finite-rank projections $\Pi$.

Proposition 3 is a conditional methodological obstruction. No 2D IPM self-similar profile is proved to exist in this work.

---

## 3. Kernel Estimates

Let $x_*\operatorname{artanh}x_*=1$. Integrating absolute values on the unit ball of $\mathbf X_{\mathbb C}$ yields

$$|\ell(h)|\le L=\frac{\Gamma(\beta/2)}{\sqrt\pi\,\Gamma((1+\beta)/2)},\quad |D*h|\le\min(C_D X,\kappa),\quad |K*h|\le K_\beta 2^{-1-\beta}X^{-\beta},\quad |\ell(h)+K*h|\le\hat a, \tag{3.1}$$

where $C_D=k/x_*$, $K_\beta=\cot(\pi\beta/2)/(1-\beta)$, $\kappa=\frac{L}{2}+\sup\omega_0\int D^-$, and $\hat a=L+2\sup\omega_0\int(K+2k)^-$. Translates of $K$ satisfy explicit $L^1$ moduli of continuity, both unweighted and weighted by $e^r$.

**Lemma 1 (Fourier/Mellin multiplier).** The operator $Mh=D*h'$ extends to a bounded linear map on $L^2(\mathbb R,ds)$ with operator norm at most $1$.

*Proof.* The Mellin transform of $K$ continues analytically to $\cot(\pi z/2)/(1+z)$. Subtracting the residue pole at $z=0$ (the constant $k$) and differentiating produces on the critical line $z=i\xi$ the symbol modulus $|\xi|\coth(\pi|\xi|/2)/\sqrt{1+\xi^2}$. Since $\sinh(\pi|\xi|/2)\ge|\xi|$ for all $\xi\in\mathbb R$, this modulus is bounded above by $1$. $\square$

---

## 4. Fixed-Point Formulation

**Profiles.** On the open domain $\{a>0,\ \inf V>0,\ 1/c>\beta\}$, let $G(W)$ denote the unique solution of $VG'+G=Q$ bounded as $s\to-\infty$. Because the integrand in (1.4) is $-2Z/V=O(X)$, one has $Q=O(X)$ and $G=O(X)$ as $X\to 0$. As $X\to+\infty$, $P=O(X^{-2/c})$ with $1/c>\beta$, so $G\in\mathbf X$. Any fixed point $W=G(W)$ satisfies (1.2) on $(0,\infty)$ and is strictly positive because $Q>0$.

**Eigenpairs.** For $f\in\mathbf X_{\mathbb C}$, set $\mu=\ell(f)$ and $u=K*f$, and define $z$ and $\mathcal G(f;W)$ as the solutions bounded as $s\to-\infty$ of

$$Vz'+\mu z=-\frac{au}{V},\qquad V\mathcal G'+(1+\mu)\mathcal G=(a-\mu)\frac{P}{V}z-\frac{2Q-W}{V}u. \tag{4.1}$$

**Lemma 2.** Let $W^*=G(W^*)$ and $\operatorname{Re}\mu>0$. If $f=\mathcal G(f;W^*)$ and $\mu=\ell(f)\neq 0$, then $f\neq 0$ and $\Phi=XP^*z$ satisfies $\mathcal L_{W^*}(f,\Phi)=\mu(f,\Phi)$.

*Proof.* The condition $\ell(f)\neq 0$ forces $f\neq 0$. At the fixed point $W^{*\prime}=(Q^*-W^*)/V^*$. Combining this identity with $P^{*\prime}=Q^*-P^*$ in (4.1) gives $V^*f'+(1+\mu)f=Q^*z+P^*z'-W^{*\prime}u$, which is the first component of $\mathcal L_{W^*}(f,\Phi)=\mu(f,\Phi)$. Multiplying the first equation of (4.1) by $XP^*$ yields the second component. $\square$

Because $f\mapsto\mathcal G(f;W^*)$ involves no complex conjugation, its Frechet derivative is complex linear.

---

## 5. Contraction Framework

Let $\Gamma$ be either $G$ or $\mathcal G(\cdot;W^*)$, and let $T$ be the Frechet derivative at the numerical center. On each cell of an adapted logarithmic mesh, the projection $\Pi$ projects $h/X$ orthogonally in physical measure $dX$ onto the Legendre polynomials $P_0,P_1,P_2$ and multiplies back by $X$; it retains the limiting slope on the left ray and vanishes on the right ray. Writing $\Pi=E\,\mathsf p$ and $M=\mathsf pTE$, let $B$ be an exact binary matrix computed in floating point as an approximate inverse of $I-M$.

**Lemma 3 (Exact finite inverse defect absorption).** If $\delta=\max_i\delta_i<1$, where $\delta_i$ is the $\ell^1$ norm of row $i$ of $I-B(I-M)$, then $B_*=(I-M)^{-1}$ exists. For any response with row bounds $b_i$ under $B$, replacing $B$ by $B_*$ adds at most $\delta_i(\max b)/(1-\delta)$ in row $i$. Defining $A=I+EB_*\mathsf pT$,

$$I-A(I-T)=A(I-\Pi)T. \tag{5.1}$$

*Proof.* With $\Delta=I-B(I-M)$, Neumann expansion gives $B_*=(I-\Delta)^{-1}B$ and $B_*-B=\Delta(I-\Delta)^{-1}B$. Identity (5.1) follows by expanding $A(I-T)$ and using $\mathsf p\,TE\,\mathsf pT=M\mathsf pT$. $\square$

Identity (5.1) absorbs the finite-dimensional defect directly into $Z_1$, which is why $Z_0=0$ in all seven certificates.

**Theorem 4 (Radii-Polynomial criterion).** Suppose $\|A(\bar f-\Gamma(\bar f))\|\le Y_0$, $\|I-A(I-D\Gamma(\bar f))\|\le Z_1$, and $\|A(D\Gamma(f)-D\Gamma(\bar f))\|\le Z_2\|f-\bar f\|$ for all $f$ in the closed ball of radius $r_*$ about $\bar f$. Define $p(r)=Y_0+(Z_1-1)r+Z_2r^2$. If $0<r_0\le r_*$, $p(r_0)<0$, and $Z_1+Z_2r_*<1$, then $f-\Gamma(f)$ has a unique zero $f^*$ in the closed ball of certified uniqueness radius $r_*$, this zero satisfies $\|f^*-\bar f\|\le r_0$, and $I-D\Gamma(f^*)$ is invertible.

*Proof.* The Newton-like operator $N=I-A(I-\Gamma)$ is a strict contraction on the closed $r_*$-ball and maps the closed $r_0$-ball into itself. Since $\|I-A(I-D\Gamma(\bar f))\|<1$, $A$ is surjective; because $A-I$ has finite rank, $A$ is bijective, so fixed points of $N$ coincide with zeros of $f-\Gamma(f)$. Evaluating the contraction estimate at $f^*$ yields invertibility of $I-D\Gamma(f^*)$. $\square$

---

## 6. Operator Bounds for the Profile Hierarchy

**Triangular variational form.** For a perturbation direction $h$, let $\nu=\ell(h)$, $v=\frac{\nu}{2}+D*h$, $m=D\log P[h]$, and $d=DG[h]-Gm$. Then

$$m'=\frac{\nu}{V}-\frac{av}{V^2},\qquad d'=-\frac{d}{V}+\Big(\frac{Q}{a}-G\Big)\frac{\nu}{V}+\frac{(1+a)G-2Q}{V^2}v. \tag{6.1}$$

All coefficients are enclosed cell by cell in Arb, and positive-damping comparison propagates majorants across the entire real line.

**Projection error for rough inputs.** On each mesh cell, $F=DG[h]/X$ splits into a smooth part with a bounded second derivative and a rough part whose first derivative is controlled by a coefficient times the oscillation of $D*h$. Constant curvature lies in $\operatorname{ran}\Pi$ and is annihilated by $I-\Pi$. Legendre energy inequalities and exact Peano kernels yield explicit mean-square bounds (constants $\sqrt{(8/15)/120}$ and $\sqrt{(2/3)/12}$) and pointwise bounds (constants $\sqrt{8/315}$ and $\sqrt{12/35}$).

**Second-primitive adjoint smoothing.** Let $\rho=(I-\Pi)Th$ restricted to the mesh. On each cell, $\rho=Xr$ with $r\perp 1,t,t^2$ in $dX$, which implies $\ell(\rho)=0$ and ensures that both primitives

$$q_1(s)=\int_{-\infty}^s\rho,\qquad q_2(s)=e^{-s}\int_{-\infty}^s e^{s'}q_1(s')\,ds' \tag{6.2}$$

vanish identically at every mesh knot and satisfy $q_1=q_2'+q_2$. Writing a row of $B\,\mathsf pT$ in the dual form $h\mapsto\gamma\nu+\int J\,(D*h)\,ds$ with continuous kernel $J$, Lemma 1 yields

$$\Big|\int J\,(D*\rho)\Big|\le\min\Big(\|J\|_2\|q_1\|_2,\ \|J-L_J\|_2\|q_1\|_2+\|L_J-L_J'\|_2\|q_2\|_2+|J_{\mathrm{left}}|C_D X_{\mathrm{left}}\|\rho\|\Big), \tag{6.3}$$

where $L_J$ is the piecewise chord of $J$ extended by a unit ramp on the left. On a cell of half-width $l$, the squared norms gain factors of $l^2$ via $\|q_1\|_2^2\le 2l^3 X_{\mathrm{left}}^2\operatorname{RMS}(r)^2/12$ and $\|q_2\|_2^2\le \frac{l^2}{6}\|q_1\|_2^2$ (up to elementary cell factors). Consequently, the large inverse norm $\|A\|$ (up to $1.59\times 10^6$ at `B8`) never multiplies the raw projection error directly, reducing `B8` from $\sim 1.55\times 10^5$ hat coordinates to dimension $4{,}609$.

**Exterior rays and curvature.** On $X\le 10^{-7}$ and beyond the rightmost mesh knot, explicit comparison constants hold throughout the ball of radius $10^{-6}$. The second Frechet derivative $D^2G$ is bounded by three positive-damping transport majorants on that ball, yielding $Z_2$. The residual $\|\bar W-G(\bar W)\|$ uses a direct Arb enclosure of $K*\bar W$ via exact logarithmic moments in the near window, a convergent geometric moment series with proved remainder in the far field, and a proved Chebyshev tail.

---

## 7. Operator Bounds for the B8 Complex-Conjugate Eigenpair

Certifying the complex eigenpair around the true profile $W_8^*$ introduces three modifications relative to Section 6:

1. **Complex damping.** Positive-damping comparison uses $\operatorname{Re}\mu$ and $1+\operatorname{Re}\mu$, while $|\mu|$ appears only in source coefficients.
2. **Third-primitive spatial localization.** The unlocalized global form of (6.3) yields $Z_1\approx 3.75>1$, which fails to contract. Using the third primitive $q_3(s)=e^{-2s}\int_{-\infty}^s e^{2s'}q_2(s')\,ds'$ (which also vanishes at every mesh knot and obeys $q_j=q_{j+1}'+j q_{j+1}$), for any target interval separated by logarithmic distance $g>0$ from a source cell, $Mq_j$ equals convolution of $q_{j+1}$ with $D''-jD'$. Setting $\vartheta=e^{-2g}$, the cross-block operator norm is bounded by
$$j=1:\ \frac{k\vartheta}{1-\vartheta};\qquad j=2:\ \frac{k\vartheta^2}{1-\vartheta}\ \text{(source left)},\quad \frac{4}{3}\frac{k\vartheta}{1-\vartheta}\ \text{(source right)}. \tag{7.1}$$
Partitioning the target line into 45 groups and pairing local norms lowers $Z_1$ strictly below $0.4932$.
3. **Propagation of true-profile uncertainty $W_8^*\in B(\bar W_8, r_p)$.** The eigenvalue equation is solved around the true profile $W_8^*$, not the numerical center $\bar W_8$. For every real $W$ with $\|W-\bar W_8\|\le r_p=6.8755\times 10^{-27}$, whole-line transport bounds (both rays included) establish
$$\|\mathcal G(\bar f;W)-\mathcal G(\bar f;\bar W_8)\|\le 285{,}509\,r_p,\qquad \|D_f\mathcal G(\bar f;W)-D_f\mathcal G(\bar f;\bar W_8)\|\le 6{,}281{,}602\,r_p. \tag{7.2}$$
Composing with the upper bound $\|A\|\le 110{,}645$ yields upper bounds $C_W\le 3.15902\times 10^{10}$ and $C_{Wf}\le 6.95028\times 10^{11}$, entering the Radii-Polynomial bounds as
$$Y_0=\|A\|\,\|\bar f-\mathcal G(\bar f;\bar W_8)\|+C_W r_p,\qquad Z_1\text{ includes }C_{Wf}r_p. \tag{7.3}$$

Because Theorem 1 certifies $\|W_8^*-\bar W_8\|\le \|W_8^*-\bar W_8\|_\alpha\le 6.875460312892766\times 10^{-27}<r_p$, the true profile $W_8^*$ lies strictly inside this perturbation ball. The eigenvalue rectangle is $\ell(\bar f)$ widened outwardly by $Lr_0$ in both real and imaginary coordinates.

---

## 8. Verified Radii-Polynomial Inequalities, Regularity, and Simplicity

| Quantity | B3 | B4 | B5 | B6 | B7 | B8 | B8 complex pair |
|---|---:|---:|---:|---:|---:|---:|---:|
| Projection dimension | 3355 | 3355 | 3355 | 3556 | 4198 | 4609 | 2989 (complex) |
| $Y_0\le$ | `1.3177e-28` | `9.0297e-29` | `1.8558e-28` | `5.2547e-28` | `1.7103e-27` | `3.7654e-27` | `2.1720e-16` |
| $Z_0$ | `0` | `0` | `0` | `0` | `0` | `0` | `0` |
| Finite inverse defect (`Z1_finite`) | `8.045e-8` | `7.540e-7` | `2.127e-5` | `8.042e-4` | `4.344e-3` | `2.850e-2` | `3.554e-7` |
| Smooth projection part (a) | `2.281e-2` | `3.036e-2` | `6.275e-2` | `1.449e-1` | `1.938e-1` | `1.748e-1` | `3.331e-1` |
| Rough projection part (b) | `1.859e-2` | `2.013e-2` | `3.022e-2` | `4.637e-2` | `7.769e-2` | `1.098e-1` | `1.406e-1` |
| Two exterior rays | `2.180e-4` | `2.543e-4` | `7.096e-4` | `1.082e-3` | `1.094e-3` | `2.485e-3` | `1.957e-2` |
| Profile uncertainty (`Z1_profile_perturbation`) | - | - | - | - | - | - | `4.779e-15` |
| $Z_1\le$ | `0.04160935` | `0.05073738` | `0.09369094` | `0.19311550` | `0.27682882` | `0.31544151` | `0.49313182` |
| $Z_2\le$ | `1.01591e+8` | `6.66637e+8` | `6.55750e+9` | `5.83342e+10` | `4.45829e+11` | `1.93884e+12` | `8.81320e+9` |
| $r_0$ | `1.7187e-28` | `1.1891e-28` | `2.5595e-28` | `8.1404e-28` | `2.9563e-27` | `6.8755e-27` | `5.3564e-16` |
| Certified uniqueness radius $r_*$ | `4.7169e-9` | `7.1197e-10` | `6.9104e-11` | `6.9160e-12` | `8.1104e-13` | `1.7653e-13` | `5.0000e-13` |
| $p(r_0)\le$ | `-3.294e-29` | `-2.257e-29` | `-4.639e-29` | `-1.313e-28` | `-4.275e-28` | `-9.413e-28` | `-5.429e-17` |
| $p(r_*)\le$ | `-2.260e-9` | `-3.379e-10` | `-3.131e-11` | `-2.790e-12` | `-2.932e-13` | `-6.042e-14` | `-2.510e-13` |
| $Z_1+Z_2r_*\le$ | `0.520805` | `0.525369` | `0.546846` | `0.596558` | `0.638415` | `0.657721` | `0.497539` |
| $4Y_0Z_2\le$ | `5.355e-20` | `2.408e-19` | `4.868e-18` | `1.227e-16` | `3.050e-15` | `2.921e-14` | `7.657e-6` |
| $(1-Z_1)^2\ge$ | `0.918512` | `0.901099` | `0.821396` | `0.651062` | `0.522976` | `0.468620` | `0.256915` |

Notes: (a) Stored in certificate field `Z1_truncation_tail`: projection error with bounded second derivative (profiles) or frozen-field polynomial remainder (eigenpair). (b) Stored in `Z1_nonlocal_hilbert`: rough projection remainder. Both incorporate the identity term and composition with $A$. All bounds $Z_1$, $Z_2$, and $\|A\|$ are rigorous upper bounds, verified on balls of radius $10^{-6}$ (profiles) and $10^{-12}$ (eigenpair), strictly containing the certified uniqueness balls of radius $r_*$.

**Proof of existence, positivity, and local uniqueness in Theorems 1 and 2.** Apply Theorem 4 using the exact rational inequalities checked by `verification/verify_chebyshev_cap.py`. For the complex eigenpair, (7.2)-(7.3) ensure the hypotheses hold for $\Gamma=\mathcal G(\cdot;W_8^*)$ at the true profile $W_8^*$. Lemma 2 converts the fixed point into an eigenpair of $\mathcal L_{W_8^*}$, and complex conjugation yields $\overline{\lambda_8}$ because $W_8^*$ is real. $\square$

### 8.1 $C^\infty(\mathbb R)$ smoothness

*Profiles.* By (1.2), $W^*$ and its odd extension are locally Lipschitz. Suppose $W^*\in C^{j,\gamma}_{\mathrm{loc}}$ for some $0<\gamma<1$. Localizing the Hilbert transform and using the algebraic decay of $W^*$ shows $V=c+\int_0^1 HW^*(\varsigma X)\,d\varsigma\in C^{j,\gamma}_{\mathrm{loc}}$, and hence $\Psi=\Theta/X^2=\exp\int_0^1(\frac{a}{V}-2)(\varsigma X)\frac{d\varsigma}{\varsigma}\in C^{j,\gamma}_{\mathrm{loc}}$. Setting $n(X)=\int_0^1(\frac{1}{V}-\frac{2}{a})(\varsigma X)\frac{d\varsigma}{\varsigma}$, the integral representation

$$\frac{W^*(X)}{X}=\int_0^1\varsigma^{2/a}e^{n(\varsigma X)-n(X)}\Big(\frac{a\Psi}{V^2}\Big)(\varsigma X)\,d\varsigma$$

is even and in $C^{j,\gamma}_{\mathrm{loc}}$, so the ODE gives $W^*\in C^{j+1,\gamma}_{\mathrm{loc}}$. Induction establishes $C^\infty(\mathbb R)$ smoothness.

*Eigenfunctions.* The identical bootstrap applies with integration kernels $\varsigma^{2\mu/a-1}$ for $z$ and $\varsigma^{2(1+\mu)/a}$ for $f/X$, both integrable because $\operatorname{Re}\mu>0$. Moreover $z(0)=1$, so $\Phi=X^2\Psi z=X^2+O(X^4)$. $\square$

### 8.2 Algebraic simplicity in $\mathcal E$

Let $\mu=\lambda_8$ and consider $(\mathcal L_{W_8^*}-\mu)(h,\Phi_2)=\epsilon(f,\Phi)$ with $\epsilon\in\{0,1\}$ and $(h,\Phi_2)\in\mathcal E$. Put $z_2=\Phi_2/(XP^*)$.

1. *Origin trace.* The general solution of the triangular ODE system equals the bounded particular solution plus $b(z_h,(1-\frac{\mu}{a})W^*z_h)+b'(0,e_h)$, where the two homogeneous $h$-components behave like $X^{1-2\operatorname{Re}\mu/a}$ and $X^{-2(1+\operatorname{Re}\mu)/a}$ near $X=0$ (with nonzero prefactors since $\mu\neq a$). The exponents differ by $1+2/a$ and both lie strictly below $1$, so $h=O(X)$ forces $b=b'=0$ (oscillation cannot cancel distinct power-law orders).
2. *Reduction.* Let $\mathsf L_\mu h$ denote the second component of (4.1) with $\mu$ frozen and $u=K*h$. Then $D_f\mathcal G(f;W_8^*)h=\mathsf L_\mu h+\ell(h)g_1$, where $g_1=(\partial_\mu\mathsf L_\mu)f$. By Step 1, an eigenvector satisfies $h=\mathsf L_\mu h$, whereas a generalized (Jordan) vector satisfies $h=\mathsf L_\mu h+g_1$.
3. *One-dimensional eigenspace.* For any eigenvector $h$, the linear combination $h-\frac{\ell(h)}{\mu}f$ has $\ell$-moment $0$ and belongs to $\ker(I-D_f\mathcal G(f;W_8^*))=\{0\}$, so $h$ is a scalar multiple of $f$.
4. *Absence of Jordan chains.* For a Jordan vector $h$, the combination $h+\frac{1-\ell(h)}{\mu}f$ has $\ell$-moment $1$ and lies in the same trivial kernel, a contradiction.

Triviality of the kernel follows directly from Theorem 4 at $f^*$. Complex conjugation proves algebraic simplicity of $\overline{\lambda_8}$. Since the distance bounds in Theorem 2 exclude all five symmetry values across the entire eigenvalue rectangle and $c_8$ interval, both $\lambda_8$ and $\overline{\lambda_8}$ contribute to $\operatorname{ind}(B_8)$, establishing $\operatorname{ind}(B_8)\ge 2$. $\square$

---

## 9. 2D Half-Plane IPM: Conditional Non-Compactness Obstruction and Diagnostics

**Setting.** For the 2D Incompressible Porous Media (IPM) equation $\rho_t+u\cdot\nabla\rho=0$, $u=-\nabla\pi-(0,\rho)$, $\nabla\cdot u=0$ on the upper half-plane $\{x_2>0\}$ with no-flow boundary condition $u_2=0$ at $x_2=0$, self-similar blow-up profiles $\rho=(1-t)^\lambda H(y)$ with $y=x/(1-t)^{1+\lambda}$ satisfy

$$V\cdot\nabla H=\lambda H,\qquad V=(1+\lambda)y+U. \tag{9.1}$$

At fixed $\lambda$, the standard linearized fixed-point operator is

$$T_0 h=(V\cdot\nabla-\lambda)^{-1}\big(-u[h]\cdot\nabla H\big), \tag{9.2}$$

where $u[h]$ is the order-zero Darcy velocity operator. Varying $\lambda$ through a bounded linear functional adds only a finite-rank perturbation and does not alter compactness.

**Proof of Proposition 3.** Near an interior point $y_0$, $u[\cdot]$ is a pseudodifferential operator of order zero with principal symbol $(\xi_1\xi_2,-\xi_1^2)/|\xi|^2$ up to a smoothing boundary term. Using (9.1), at any covector $\xi\perp V$, **the source-operator symbol restricted to the characteristic set** $\{V\cdot\xi=0\}$ of $h\mapsto -u[h]\cdot\nabla H$ is

$$m_0=\lambda\,\frac{H\,V_2}{|V|^2}. \tag{9.3}$$

Since $V(y_0)\neq 0$, in a sufficiently small flow box around $y_0$ there exists a smooth real phase $S$ with $V\cdot\nabla S=0$ and $\nabla S\neq 0$. Choose $\chi,\psi\in C_c^\infty$ supported in the box with $\int m_0\chi\bar\psi\neq 0$, and form the high-frequency wave packet $h_n=\chi e^{inS}$. Then $h_n\to 0$ weakly in $\mathcal B$, and $-u[h_n]\cdot\nabla H=m_0 h_n+O(1/n)$ in $L^2$ on the box. If $T_0$ were compact on $\mathcal B$, then $T_0 h_n\to 0$ strongly in $L^2$ on the box. Testing $(V\cdot\nabla-\lambda)T_0 h_n=-u[h_n]\cdot\nabla H$ against $\psi e^{inS}$ and using $V\cdot\nabla S=0$ gives

$$\big\langle T_0 h_n,\ e^{inS}\big(-V\cdot\nabla\psi-(\nabla\cdot V+\lambda)\psi\big)\big\rangle=\int m_0\chi\bar\psi+O(1/n).$$

The left-hand side converges to $0$ as $n\to\infty$, contradicting $\int m_0\chi\bar\psi\neq 0$. If $\inf_\Pi\|(I-\Pi)T_0\|=0$ over bounded finite-rank projections $\Pi$, then $T_0$ would be a norm limit of finite-rank operators and hence compact. $\square$

Reversing the gravity sign convention flips the sign of $m_0$ without changing the conclusion. Proposition 3 shows that refining a finite-rank projection alone cannot drive $\|(I-\Pi)T_0\|$ arbitrarily small, so the direct scheme of Sections 5-6 does not transfer immediately to 2D half-plane IPM. It does not imply $Z_1\ge 1$ nor exclude alternative preconditioners.

**Conjectural preconditioner (Claim 6.2, unproved).** Absorbing $m_0$ into the transport operator, $\widetilde T=(V\cdot\nabla-\lambda-m_0)^{-1}(-u[\cdot]\cdot\nabla H-m_0)$, cancels the order-zero source-operator symbol on the characteristic set $\{V\cdot\xi=0\}$ and is expected to gain one order of smoothing in the interior. Global localization, wall/corner/origin/infinity control, and explicit constants remain completely open.

**Numerical interior-window diagnostic (floating point, consistent with Proposition 3 and Claim 6.2).** On an exact half-plane Darcy strain background with vertical characteristics in the interior window $1<y<2$ ($256$ reference cells, Fourier and vertical cutoffs $J=4,\dots,64$):

| Projected operator | $J=4$ | $J=64$ | Observed behavior |
|---|---:|---:|---|
| Original $T_0$ | `0.013767` | `0.013730` | Stagnates near infinite-frequency limit `0.013726` |
| Absorbed $\widetilde T$ | `0.0027065` | `0.00024765` | Drops `10.93x`, final algebraic rate `0.91` |
| Reversed sign of $m_0$ (control) | `0.027264` | `0.027237` | Stagnates |

This diagnostic uses a manufactured interior flow and is not evidence for any global IPM solution or global compactness.

---

## 10. Scope and Non-Claims

- **Linear spectral theorem only:** Theorem 2 establishes a complex-conjugate unstable eigenpair of the fixed-$c$ linearization $\mathcal L_{W_8^*}$. No nonlinear bifurcation, nonlinear instability, or parameter-continuation theorem is claimed.
- **Lower bound on unstable index:** $\operatorname{ind}(B_8)\ge 2$ is a lower bound; no exact unstable count, upper bound, or spectral dominance claim is made for $\lambda_8$, and no new index claims are made for `B3` to `B7`.
- **Spectral class:** Algebraic simplicity is proved inside $\mathcal E$ (specified parity and weighted growth), without claiming a spectral gap.
- **Local uniqueness:** The certified uniqueness radii $r_*$ are local uniqueness radii around the explicit numerical centers $\bar W_j$ and $\bar f_8$; completeness of the branch list is not claimed.
- **Slow algebraic decay:** The smooth whole-line solutions obey $W=O(X^{-1/c})$ and $\Theta=O(X^{1-2/c})$ as $X\to\infty$ and therefore do not have finite energy or compact support.
- **1D model scope:** Theorems 1 and 2 concern the 1D Hou-Luo model (1.1), not 3D incompressible Euler or 2D Boussinesq.
- **2D IPM null result:** No 2D IPM computer-assisted proof is claimed. Proposition 3 is conditional on existence of a smooth half-plane profile, and Claim 6.2 is unproved.

---

## 11. Verification Architecture and Explicit Caveats

The analytical estimates in Sections 3 to 8 are supplemented by `cap/derivation.md` and `cap/hopf/derivation_hopf.md`. The release supports three levels of verification.

1. The seven JSON certificates in `certificates/` give the profile and eigenpair bounds. The public verifier `verification/verify_chebyshev_cap.py` checks exact rational and 80-digit ball inequalities, domain invariants, separation, center witnesses and the B8 link. The original production verifier identified by the certificates is preserved in `cap/frozen/`.
2. The center summaries and compressed polynomials in `certificates/panels/` support independent 420-bit moment and residual checks in `verification/verify_raw_residuals.py`. The default 20 stratified points per target (seed `20261229`) give displayed maxima (three significant digits) of vorticity `<= 1.53e-39`, density `<= 1.76e-35`, and eigenfunction `<= 7.72e-36`. These sampled residuals are point diagnostics. They do not bound $Y_0$ globally.
3. The production directory `cap/` includes 25 hashed sources, seven high-precision seeds, intermediate bounds, manifests and receipts. Run `cap/replay_bounds.sh` to verify the available hashes, recover the exact `panels.json` and `pair.json` files from gzip archives, and reassemble all seven certificates from the stored row estimates. This checks agreement of the recorded inverse digests. To recompute the global operator bounds from the seeds, run `cd cap && ./prove_all.sh`. This regenerates the approximate inverses (`inv.npy`, about 787 MiB total, excluded from Git) and checks the matrix defects. Small BLAS variations in the complex inverse can change hashes. Full comparison requires identical certified enclosures and a successful audit.

The separate numerical scripts and reference results in `diagnostics/` reproduce Section 9 and the IPM data in `figures/make_figures.py`. These experiments do not enter either Hou-Luo proof.

### Authoritative Certificate SHA-256 Digests

| Certificate | File | SHA-256 |
|---|---|---|
| B3 profile | `certificates/b3_cap.json` | `dcf48483fd21451bc4aafd13a6bd2ea7dfc080e3c0b6e7ed862d2003bee1921a` |
| B4 profile | `certificates/b4_cap.json` | `c5e7a71a6c5792c2aea6c72e52a4443ffb324708c4664ab655970524c75c6a0b` |
| B5 profile | `certificates/b5_cap.json` | `322c8cb19b436a13d6d38743e7fe6629d54831c2e971d4a9d59e568ef4fb9e60` |
| B6 profile | `certificates/b6_cap.json` | `8852c1086cd4e860a85d13ad027f6f9189f9e516a5c9cb05834a9ae6d324ea07` |
| B7 profile | `certificates/b7_cap.json` | `3b4436de0c4ec3b1a2cf43da855a410b1f3d004e293decd400f6de213b9038a5` |
| B8 profile | `certificates/b8_cap.json` | `943726b1a013c895dffb55456bdc9a839de2f95200c298d71722e25c28877345` |
| B8 complex eigenpair | `certificates/b8_complex_eigen_cap.json` | `05ddec6770af70511ba0ee550e4930bd83abcbff8fe20bb85589ec22d16ca117` |

The trusted computing base consists of FLINT ball arithmetic via `python-flint`, Python, and the hand-verified analytical derivations above.
