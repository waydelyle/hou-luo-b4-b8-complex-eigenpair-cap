# B8 complex-conjugate unstable eigenpair on the whole line

## Statement and inputs

The real B8 solution W* certified in ../derivation.md has a non-real unstable conjugate pair with the enclosures in b8_hopf_eigen_cap.json. Each eigenvalue is algebraically simple in the class E defined below. This is a linear result. It does not assert a Hopf bifurcation, an exact count of unstable eigenvalues or nonlinear instability.

Use the profile theorem, kernel estimates and continuous velocity approximation proof of ../derivation.md, with its B8 data b8/{center,panels,sharp}.json and b8_cap.json. The profile radius is rounded up to 6.8755e-27. The layer heights sum to 0.93 over the 0.07 floor, so the profile norm bounds our ordinary weighted sup norm, including the rays. No conversion to L2_w is used. The frozen verifier independently checks scalar inequalities, metadata and separation. The functional estimates are generated separately here.

Set s=log X for X>0, beta=1/4, omega=X/(1+4X^2)^(5/8). Use the complex essential supremum of |h|/omega over all real s. Primes are s derivatives unless specified. Define

    k=2/pi, K(r)=-exp(r) log|(1+exp(r))/(1-exp(r))|/pi, D=K+k,
    K*h(s)=integral K(r)h(s+r)dr, ell h=2k integral h ds,
    c=-2+ell W, a=c-2, V=c+K*W=a/2+Z, Z=D*W,
    P=X exp integral_{-infty}^s (-2Z/V), C=P/V, Q=aC,
    V Gp'+Gp=Q, H=(2Q-W)/V.

For unit h let nu=ell h, v=K*h, eta=D*h=v+nu/2. Use |nu|<=lh, |eta|<=min(cd X,kap), |v|<=min(kap,kbeta 2^(-1-beta) X^(-beta)), |nu+v|<=ah. Here kap=lh/2+sup(omega) integral D^-, kbeta=cot(pi beta/2)/(1-beta), cd=integral |D| exp(r)dr. These real kernel estimates follow by absolute integration so hold for complex input. For example -K=k-D and D<=k. The translation estimates moduli(H) bound the L1 difference of two shifted kernels at separation <=H in unweighted and exponential units. The latter bound is multiplied by the larger X. These are imported from ../constants.py.

## Fixed point and center

Take mu=ell f, u=K*f. Solve with bounded left behavior

    V z'+mu z=-a u/V,
    V G'+(1+mu)G=(a-mu) C z-H u.

For V b'+lambda b=j the bounded solution integrates j/V from minus infinity with the factor exp(-lambda integral 1/V). Its modulus kernel uses Re lambda. In omega units the damping coefficient in the undivided equation increases by V (log omega)' >= -beta V. In particular z-1 has source -(mu Z+a D*f)/V and is O(X) at zero. We solve f-G=0. At W* the identity W*'=(Q-W*)/V makes this the physical eigenproblem. All evaluations away from W* retain the algebraic H.

center.py takes only the velocity and parameter proposal from ../seeds/b8_eigen_highprec.json. The 4448 cells are the exact profile grid in 1/12800 log units from -100 to 416. On a cell [A,B] in log coordinates write x=X/exp(A)=1+l+l t with l=(exp(B-A)-1)/2, -1<=t<=1. Fit the proposed velocity at the degree-38 physical Lobatto nodes. Integrate for z and f locally by formal series using the profile polynomials, with a linear correction to common dyadic endpoint values. The far-left seed is linear with z=1 through s=-48, up to the common endpoint correction. From 192 onward the proposed velocity is zero. On the last cell both functions ramp to zero and vanish thereafter. At s<=-100, f=f0 X and z=1. These define the continuous mathematical center. The coefficient balls in pair.json contain it. Integration accuracy of the proposal is never assumed.

The true center moment uses the linear left integral and exact polynomial exponential moments. To check u, apply ../precise.py separately to both components, with no additive c. Replace its positive mass by

    M=|fbar(-100)|+sum (B-A) sup_cell |fbar|.

In bound_tail pass 2kM-2 as the dummy mass parameter. In physical variables the measure is -log|(X+Y)/(X-Y)| dY/(pi X). At the 127 target Lobatto nodes integrate near logs by parts, using the removable endpoint limit. At log gap >=.075 sum the two geometric expansions through index 640. The omitted kernel costs k exp(-.15*641) M/(1-exp(-.15)), the left linear piece at most k log(2)|fbar(-100)|. The approximation tail for x u uses the separated log series with ellipse parameter >=3.2 and the adjacent polynomial primitive jumps at both ends. For (t-1)^j log|t-1| the absolute tail past n=126 is 2^(1-j)(2j-1)!(n-j)!/(n+j)!, also valid at -1. This follows by multiplying the log series and telescoping. Include both exterior continuations. We deliberately use the elementary 2M=252 upper bound on the DCT-I interpolation norm. If E bounds the node error including omissions and T the approximation tail then 252*1.14 E+253 T bounds the velocity error everywhere since 1<=x<=1.14. The component bounds sum to less than 2.33e-35. This calculation uses real Arb matrices for the two real integrals and complex Acb polynomials for the ODEs.

On each cell compute polynomial residual numerators

    V (V zbar'+mu zbar)+a u,
    V^2 (V fbar'+(1+mu)fbar) - (a-mu) P V zbar + (2a P-Wbar V)u.

First insert the approximants and then bound every product perturbation using |delta V|<=ve, |delta P|<=pe |Pfit| with pe=expm1(sharp.p_error), and |delta u|<=ue. Divide the first bound by inf V, the second by (inf V)^2 inf omega. This is a continuous bound, including cell limits. At the far right V>2 and P/omega decreases. The sources there cost at most kbeta ||fbar|| X^(-beta) times 1 and 2a P(416)/omega(416) respectively. On the left insert the linear center and the bounds in the next section. If rz,rf denote global residual bounds, then

    ze=rz/Re mu,   fe=(rf+sup |(a-mu)C/omega| ze)/(1+Re mu-beta c).

Here V<=c because the center profile is nonnegative. The actual bounded z and G are within ze and fe omega of the continuous center, respectively. In particular fe<2.97e-31.

## Linearization and origin bounds

At the center let y=D_f z[h], F=D_f G[h]. Then

    V y'+mu y=-a v/V-nu z,
    V F'+(1+mu)F=(a-mu) C y-nu(C z+G)-H v.

Set T=(1-mu/a)Gp, d=F-Ty. Since V T'+T=(a-mu)C exactly,

    V d'+(1+mu)d=((T-C)z-G)nu+(a T-2Q+Wbar)v/V.

Here Gp is the actual profile Volterra solution within sharp.F omega of Wbar. Using Wbar in place of Gp without this charge would invalidate the identity.

origin.py checks the following bounds through L=exp(-39), with a separate polynomial check for |Wbar/X-w0|<=50X, w0 the actual left slope. Write C0=2/a, H0=(4-w0)C0,

    g0=(2+(2-w0)mu/a)/(1+mu+a/2),
    b0=((2-w0)/a-g0)/(1+mu+a/2).

We have |V-a/2|<=9X and V>.044. Integrate 18X/.044 for log(P/X). Division by V gives |C/X-C0|<=C1 X, |H/X-H0|<=H1 X. The z-1 equation gives |z-1|<=255X. Subtract g0 from G/X and use damping 1+Re mu+V>1, with |u+mu/2|<=cd ||fbar|| X. This gives |G/X-g0|<=30100X. The same coefficients bound the residual of the linear seed at s<=-100 by twice the constant mismatch plus 1e8 exp(-100), and rz by 10000 exp(-100). For y, the nu source is nu(a/(2V)-z) and the remainder is -a eta/V. For F/X subtract b0 nu and use the same comparison. The code verifies

    |y|<=10000 X, |F/X-b0 nu|<=5000000 X,
    |d-b0 nu X|<=5000000 X^2.

For the last inequality use |Gp/X-4/c|<=(a C1+9*4/c)X and d=F-Ty. These bounds also cover the initial errors of both linear propagations. Constants are evaluated in origin.json.

## Finite inverse

Write S h=F, Pi=E Pj. On each of 996 cells from -39 to 72 project F/X orthogonally in dt onto P0,P1,P2 and restore X. Basis vectors are omega(exp(A)) x P_i(t). On the left use X times the limiting slope b0 nu, and on the right use zero. Pj needs a trace only on outputs of S and on the finite range. Constant columns need no matching across cells. The finite dimension is 2989.

With M=Pj S E and an exact dyadic inverse proposal B, finite.py checks row absolute sums delta_i of I-B(I-M) by Acb matrix products. The maximum delta is below one. Therefore B*=(I-M)^(-1) exists. For row bounds b_i on a B response, the correction costs at most delta_i max b/(1-delta) in row i. Set

    A=I+E B* Pj S,      I-A(I-S)=A(I-Pi)S.

Thus Z0=0. The finite component is the correction to the two interior responses. The same correction enters the bound for ||A|| used on the rays and nonlinear terms. Lifting three adjacent row bounds costs their sum times exp(B-A) omega(exp(A))/omega(exp(B)), since X/omega increases. The origin row costs the slope bound times L/omega(L).

For reproducibility the transfer details follow. With t as above let q=1/(x V). Unpropagated sources for y,d are l(b nu+x w v) dt, with

    b_y=-z q,               w_y=-a q^2,
    b_d=((T-C)z-G) q,       w_d=(a T-2Q+Wbar) q^2.

Each endpoint multiplier J solves J_t=l lambda q J with terminal 1, lambda=mu or 1+mu. For output moment i the adjoint equation has terminal zero and the extra source -r_i T or -r_i, r_i=(2i+1)P_i/(2x). Use J(-1) for homogeneous transfer and multiply the sources by J before integration. Backward errors are at most the absolute terminal defect plus twice the sup differential defect. transfers.py encloses the exact coefficients on each projection cell by restricting to all intersected center cells, validates reciprocals by the residual, and charges all discarded powers. cbig(r) is the enclosing square. Variable remainders are integrated by a midpoint polynomial plus twice the sup deviation. The left states propagate as H_y y_left + local_y and H_d d_left + local_d.

For E columns use v=eta-nu/2, not the profile sign. finite.py uses the real log moment table of the adaptive matrix proof with Acb weighting. Concretely, in target units the primitive for source power y^n is the integral from zero to y of r^n log|(x+r)/(x-r)| dr, n=1,2,3. Integration by parts yields the three rows in prim. Evaluate target powers times each log by the recurrence for integral t^j/(t-z), started at the endpoint log difference and iterated by multiplying by z and adding the corresponding monomial integral. Undefined endpoint logs cancel before evaluation. A source gap >=2 uses ten series terms after the step, error <=k exp(-44)/(1-exp(-4)). At gap >=17 the step alone costs <=2k exp(-34)/(1-exp(-34)). Both are below 1e-14. The unscaled source mass is <=1, its height <=exp(.5), and its D response <=4 by the absolute kernel bound. This covers the variable transfer error and the omitted tails. Every column has weighted norm <2, including the linear origin.

## Projection for arbitrary complex rough inputs

Write Y=y and R=F/X-b nu with b=b0 before -3 and zero thereafter. Add |b0| lh to the majorant when changing coordinates. Put p=P/X, q=Q/X, w=Wbar/X, g=G/X. Then

    Y'=B Y+r eta+t0 nu,    R'=D0 R+psi Y-k0 eta+j nu,
    B=-mu/V,  r=-a/V^2,   t0=(a/(2V)-z)/V,
    D0=-1-(1+mu)/V,        psi=(a-mu)p/V^2,
    k0=(2q-w)/V^2,         j=-(p z/V+g)/V+k0/2+D0 b.

projection.py and smooth.py propagate absolute majorants over subcells split at center knots. For damping d>0 and nonnegative source bounded by S, the endpoint is bounded by the incoming bound times exp(-integral d) plus sup(S/d) times the complementary factor. Enclose the exponential and ratio by intervals. The maximum of the incoming and endpoint upper bounds covers all intermediate points by comparison with the constant upper target. Update Y before R. The right ray has 2<V<=c. The ratio P/omega decreases since a/2-1+beta<0. First bound Gp/omega by its incoming and stationary bounds, then Wbar by adding sharp.F. Bound z by its global center enclosure, G/omega by the same incoming and stationary rule, and finally y and F/omega using |v|<=kbeta exp(-beta*72) and |u|<=18 kbeta exp(-beta*72). On the left the analytic slope error suffices.

The cell estimate avoids high derivatives of the velocity and uses no complex order on eta. Freeze eta at the log midpoint. For the frozen part solve four basis problems in t with the incoming Y, incoming R, nu and frozen eta as coordinates. Multiply the displayed rates by l/x. For each scalar forward equation validate a degree-28 polynomial by the absolute initial error plus the sup defect times min(2,1/inf damping). Charge the Y error as a source for R. This procedure applies even if the coefficients themselves have variable pointwise approximation errors.

For a polynomial sum the projection errors of its monomials times absolute coefficients. Orthogonality kills degrees <=2. For each higher monomial subtract its exact P0,P1,P2 moments. The sup is attained at an endpoint, zero, or a stationary point with known absolute value, and the RMS follows from integration of the square. A uniform remainder e costs e in RMS and at most 5e in sup since projection to degrees 0..2 has sup norm <=3 by Cauchy-Schwarz on the reproducing kernel. Multiply by the four input bounds and sum.

For the remaining zero-initial-state problem bound the change in eta by the minimum of twice its pointwise bound, sup omega times the unweighted modulus and the right endpoint X times the exponential modulus, using half cell length. The two triangular comparisons give yr,fr and the bound rough for |R_t| in smooth.py. The projection error is at most min(5fr,sqrt(12/35) rough) pointwise and min(fr,rough/sqrt(18)) in RMS. For the latter use the Legendre derivative energy with eigenvalues n(n+1)>=12 and the mean of 1-t^2 equal to 2/3. For the former apply Cauchy-Schwarz to the Peano kernel (I-P2)_x 1_{x>t}. Its squared integral in t is 3(175y^3-215y^2+57y+15)/560 with y=x^2, maximal at y=1 by factoring the difference as 3(1-y)(175y^2-40y+17)/560. This applies directly to complex derivatives. Lift sup errors by the largest X over the minimum weight on the cell.

## Signed composition

grouped.py transports each exact binary row of B backwards through the same transfers. No conjugation is needed for a complex-linear row. Combining the local coefficients before taking moduli gives

    B Pj S h = gamma nu + integral J(s) eta(s) ds + initial error

row by row. In ds the integrand multiplier is x^2 w with the respective adjoint weights. The initial error costs |M|10000 L+|D0|5000000 L^2 for the two backward multipliers, and the slope contributes b0 L D0 to gamma. Bound the ordinary unit response with |gamma| lh and the integrated pointwise J bound times min(cd X,kap). The exact J is continuous since the underlying sources depend on continuous coefficients and the backward adjoints are continuous even across jumps of moment density. It vanishes at the final endpoint. Polynomial enclosures need not themselves agree.

For either interior projection error rho=X r(t) separately, r is orthogonal to 1,t,t^2. Thus nu=0. Its primitives

    q1=integral_{-infty}^s rho ds=exp(A) l integral_{-1}^t r,
    q2=exp(-s) integral_{-infty}^s exp(v) q1(v)dv=(l/x) integral_{-1}^t q1

both vanish at all knots and q1 is orthogonal to 1,t in dt. For modes n>=m the squared L2 norm of the primitive with weight 1/(1-t^2) is bounded by the original squared norm divided by m(m+1). This follows by integrating the Legendre equation once and using weighted derivative orthogonality. Hence with ds=l dt/x the squared L2 costs on each cell are <=2 l^3 exp(2A) RMS(r)^2/12 and the same times l^2/6, respectively.

On unweighted L2 the whole-line map M h=D*h' has norm <=1. Splitting off the constant step and taking the imaginary-axis limit of the Mellin multiplier cot(pi z/2)/(1+z) gives modulus |xi| coth(pi |xi|/2)/sqrt(1+xi^2), bounded by one since sinh(pi |xi|/2)>=|xi|. This extends by density and commutes with differentiation. The direct bound on the integral is ||J||2 ||q1||2. For the second bound let Lc interpolate J linearly in physical X, extend to the left by a one-unit linear ramp in s and to the right by zero. Use q1=q2'+q2, commute M and integrate by parts. The bound is

    ||J-Lc||2,interior ||q1||2 + ||Lc-Lc'||2,R ||q2||2
      + |Jleft| cd L ||rho||omega.

The last term bounds the added interval with the direct D estimate. Its contribution to the squared slope combination is <=4|Jleft|^2. For the chord error the signed quadratic coefficient is combined first, then the higher coefficients absolutely, since each higher monomial differs from its chord by <=1. Twice the deviation from the midpoint polynomial covers variable errors. The chord derivative uses x/l times the t slope. Use the smaller result row by row, add the initial error scaled by ||rho||omega, perform the finite correction and lift. This is why the full inverse norm does not multiply the interior pointwise projection bound.

### Localizing the multiplier bound

Using the global product of norms in both terms gives Z1 about 3.75, which fails. The required sharpening in locality.py uses the third vanishing moment to avoid applying the largest chord derivative to errors far from the trough. Partition the target interval at the exact projection knots in grouped.py, including the left extension in the first group. On each group bound the L2 norm of M q1 and M q2 separately and pair with the local L2 norm of J-Lc and Lc-Lc', respectively. Sum the pairings, taking the smaller of the global and the summed bound for each term. The origin extension correction still applies.

For q2 define q3=exp(-2s) integral_{-infty}^s exp(2v) q2(v)dv. The integral of X^2 rho in ds vanishes cellwise. Two integrations by parts using the zero endpoint traces give the same cancellation for X^2 q1 and X^2 q2. Hence q3 vanishes at knots, and q_j=q_(j+1)'+j q_(j+1) for j=1,2. In local coordinates x q2=l integral q1 has zero mean in dt, and x^2 q3=l integral x q2. The primitive inequality for modes n>=1 gives the squared q3 bound equal to the previous squared q2 bound times l^2/2. In this computation the q2 bound was already obtained for x q2 with measure l dt, so there is no missing x factor.

For a target group and a disjoint source cell at positive log gap d, integrate by parts in the source variable to replace M q_j with convolution of q_(j+1) against D''-j D'. Young's inequality bounds the restricted map by the L1 norm of that kernel on the corresponding half-ray outside the gap. For t=exp(-2d), the bounds are

    j=1    k t/(1-t) on either side,
    j=2    k t^2/(1-t) on the source-left side, (4/3) k t/(1-t) on the right.

Indeed, after integration the exponential series coefficients divided by k are (2n-j)/(2n-1) on the left and (2n+j)/(2n+1) on the right for n>=1. For j=2 the first left coefficient vanishes. For zero gap just use norm one on q_j. For any subset of source groups use norm one on their union with the square root of summed squared costs. For the remaining groups add the separate cell costs by the triangle inequality. The code tries several such partitions and takes the smallest rigorous upper bound. A floating sort only proposes the order, with no effect on validity.

## Whole-line perturbations

variations.py covers all real profiles within rw=6.8755e-27 in omega norm and all complex inputs within rf=1e-12 of fbar. Its checks give V>.018, V<2.1, a>0, Re mu>.58. All upper bounds for z and its variations are absolute, all for G and its variations are divided by omega. Use rows on the entire center cells, never sampled values, plus one row for each infinite ray.

For profile direction h write delta V=nu+v, delta a=nu. Then

    delta(a/V)=(nu Z-a eta)/V^2,
    m >= |delta log P|,      m'=upper bound on |delta(a/V)|,
    |delta C|<=|C|(m+ah/V),
    |delta H|<=(2(lh |C|+a |delta C|)+omega+|H| ah)/V.

The term omega charges the entire direct variation of W. Integrate from the left, using the smaller of the cancellation bound and lh/V+a ah/V^2. Inflate the center P by exp(rw m) on each cell. At X<=exp(-100), |Z|<=12X and V>.044 give m<=20000X and P/omega<=1.001. For distance t beyond s=416 use V>2, m<=m(416)+2t and (P/omega)(s)<=(P/omega)(416) exp(-.6t) throughout the ball. The term t exp(-.6t) is <=1. There Wbar=0 but the profile variation remains bounded by rw omega. The velocity uses the center convolution enclosure plus rf times the kernel bound, or its direct beta power bound on the right.

Let ZW,GW and YW,FW denote profile variations of z,G and y,F. Put J=(a-mu)C. Differentiating the two pairs of equations shows the sources, before division by V, to be

    ZW   -delta(a/V) u - delta V z'
    GW    delta J z + J ZW - delta H u - delta V G'
    YW   -delta(a/V) v - nu ZW - delta V y'
    FW    delta J y + J YW - nu(delta C z+C ZW+GW) - delta H v - delta V F'.

Here nu,v in the last two rows belong to the eigenfunction direction, independent of the profile direction. Bound the s derivatives from their respective equations with |mu| and |1+mu|. For two arbitrary eigenfunction directions the second-variation sources are bounded by 2 lh sup|y| and |J| sup|z2|+2 lh (|C| sup|y|+omega sup|F/omega|). Take global maxima of source over damping for each variable in triangular order, using Re mu for the z equations and 1+Re mu-2.1 beta for the weighted G equations. The positive lower damping, integrable origin cancellation and exponential right majorants justify differentiation by variation of constants and dominated convergence, uniformly in the weighted norms. Equivalently the frozen complex parameter Volterra maps are holomorphic by locally uniform exponential domination. The logarithmic factors in profile differences are controlled by exponential decay of P/omega.

The results give ||D_W G||<285509, ||D_W D_f G||<6281602 and ||D_f^2 G||<79653. Multiply each by the verified ||A|| bound. Then

    Y0=||A|| fe + C_W rw,
    Z1=Zfinite+Zsmooth+Znonlocal+||A||(left+right)+C_Wf rw,
    Z2=||A|| sup ||D_f^2 G||.

The exported decimals round up. The strict polynomial and contraction tests hold at r0 and the larger r_star within rf. Thus f maps to f-A(f-G) contractively on the closed r0 ball for W*. Since A(I-D_f G) is invertible there, A is onto and, being identity plus finite rank, injective. Consequently the fixed point is a zero, unique in that ball, and I-D_f G there is invertible. The Acb rectangle uses the center moment and lh r0 on both axes, with outward rounding. It has 0<Re mu<1, Im mu>0, and strictly positive distances to 0, c*/2-1, c*-2, 1 and c* with c* ranging in the certified profile interval.

## Return to the physical operator and complex simplicity

Suppress stars on the true profile. Set Phi=XP z and U_f=X K*f, extend f,U_f oddly and Phi evenly. In physical coordinates U_f is the anchored primitive of the Hilbert transform of odd f. At fixed c the linearized operator is

    L(f,Phi)=(-f-V X f_X-U_f W_X+Phi_X, a Phi-V X Phi_X-U_f Q).

Since (XP)'=a XP/V, substitution into L(f,Phi)=mu(f,Phi) gives exactly the two fixed point equations. The moment equals mu and is nonzero. Conjugation yields the other eigenvector since W* is real. No conjugation occurs in D_f G.

For regularity, f=O(X) near zero, z=1+O(X), and the ODE gives f'=O(X). Thus the odd extension is locally Lipschitz, including zero. The local Hilbert transform preserves C^(k,gamma) for 0<gamma<1 by localization, with the distant term smooth by the weighted decay. Hence u=integral_0^1 Hf(tX) dt is even of the same regularity. Change the source point in the Volterra formulas to tX. The powers left after extracting the constant 2/a from 1/V are t^(2mu/a-1) for z and t^(2(1+mu)/a) for f/X. Both have integrable moduli. The remaining exponential is formed from the smooth even primitive of (1/V-2/a)/X. The coefficients C/X and H/X are smooth even functions by the profile theorem. Differentiating scaled arguments only supplies nonnegative powers of t. The formulas preserve local C^(k,gamma) of the even factors z,f/X, and the f equation then gives the same regularity to f_X. Iteration proves smoothness on R and Phi=X^2+O(X^4).

Define E by the parity above, local absolute continuity on (0,infinity), f in the complex omega space and Phi/(XP) bounded at zero. Algebraic simplicity here means a one-dimensional eigenspace and no generalized eigenvector of length two. In fact the trace restriction follows from the other conditions in this problem.

For the complex form of Lemma 10, let (L-mu)(h,Phi2)=epsilon(f,Phi) with epsilon=0 or 1. Put z2=Phi2/(XP) and v=K*h. Direct elimination gives

    V z2'+mu z2=-a v/V-epsilon z,
    V h'+(1+mu)h=(a-mu) C z2-H v-epsilon(C z+f).

For prescribed v the bounded particular z_b exists and the corresponding h_b is O(X) at zero. With z_h=exp(-mu integral_0^s 1/V) and e_h=exp(-(1+mu) integral_0^s 1/V), the general solution has

    z2=z_b+b z_h,    h=h_b+b(1-mu/a)W z_h+b' e_h

for constants b,b'. This follows from the same triangular identity, now with Gp=W. Because 1/V-2/a is integrable at the origin, the last two homogeneous magnitudes are comparable to X^(1-2 Re(mu)/a) and X^(-2(1+Re(mu))/a), with nonzero leading factors since mu differs from a. The latter exponent is strictly smaller. The bound h=O(X) rules out b' first and then b. Oscillating phases cannot cancel different orders. With the weaker left L2 weight X^alpha one instead needs 1-2 Re(mu)/a<=alpha. The exported interval verifies the strict version for alpha=3/4, using the actual c enclosure.

For frozen complex parameter lambda let L_lambda h be the linear bounded solution output of the two Volterra equations using v=K*h. Its first-state trace is ell(h)/lambda. At the eigenvector write g1=(partial_lambda L_lambda)f evaluated at mu. The chain rule gives D_f G h=L_mu h+ell(h)g1. For an eigenvector h, the trace argument implies h=L_mu h and its second component is uniquely determined. Subtract ell(h)f/mu. The difference has zero moment and lies in the kernel of I-D_f G, hence vanishes. For a Jordan vector the two extra sources are precisely the derivative sources -z and -C z-f at frozen input. Thus (I-L_mu)h=g1. Adding (1-ell(h))f/mu gives a vector of moment one in the same forbidden kernel. This contradiction proves algebraic simplicity for both conjugate eigenvalues in E. No spectral isolation assertion in a larger domain is required.
