# Whole-line profile estimate

The proposal arrays in seeds/ supply candidate ordinates only. The frozen verifier checks the final scalar inequalities, flags and one ODE witness. The generator establishes the functional estimates below. See also [Sections 1 and 3-8 of the proof](../paper/unified_theorems_and_proof.md) for the normalization and the comparisons at the origin and infinity.

## Variables and kernel constants

Let X=exp(s), beta=1/4, omega=X/(1+4X^2)^(5/8), k=2/pi. A kernel acts on the input at s+r. Define

```
K(r) = -exp(r) log|(1+exp(r))/(1-exp(r))|/pi
D = K+k                     ell h = 2k int_R h ds
c = -2+ell W                a = c-2
V = c+K*W = a/2+D*W
P = X exp int_{-infty}^s (a/V-2)
Q = a P/V                   V G_s+G = Q
F(W) = W-G(W).
```

Take the bounded-at-origin solution G by variation of constants. The first integrand in P equals -2(D*W)/V. Use the essential supremum norm with denominator omega alpha, alpha given in adaptive/weight.py. The floor is .07 and the maximum is one. For estimates on arbitrary inputs I also use the larger unit ball with denominator omega alone. Each layer is a constant times an indicator. The code takes only layers containing the entire cell when lower bounding alpha.

In constants.py, put x=exp(r). The primitive of K in r is
`Ak=-((1+x)log(1+x)+(1-x)log|1-x|)/pi`.
The kernel decreases on r<0 and increases on r>0. The unique zero of D is at xs atanh(xs)=1. The primitive of xD is
`[x-(x^2-1)log|(1+x)/(1-x)|/2]/pi`,
vanishing at both ends. Consequently int |D| exp(r) dr = CD=k/xs. The beta integral gives
`lh=ell omega=Gamma(beta/2)/(sqrt(pi) Gamma((1+beta)/2))`.
The negative mass of K+2k is epsE from Ak between its two bracketed zeros, giving |delta V|<=ah=lh+2 epsE sup omega on the omega unit ball. Similarly |D*h|<=min(CD X,lh/2+epsD sup omega), where epsD=Ak(xs)+k log(xs)+k is the negative mass of D.

For eta>0, the unique crossing r0 of K(r-eta) and K(r) is in (0,eta). Split there and integrate the absolute difference, first against dr, then against exp(r) dr. This gives moduli() using the two primitives above. They increase with eta. For the unweighted one the derivative is -2K(r0)-k>0. For the weighted one, with B(x)=pi times the second primitive, it is k exp(eta) B(exp(r0-eta))-2 exp(r0) D(r0)>0. On a cell of width H ending at b the resulting oscillation bound is the minimum of the first modulus times sup omega, the second times exp(b), and 2 CD exp(b). A weight layer starting a distance d>0 to the right contributes at most its height times H sup omega |D(d)| by integrating the translated monotone tail. The analogous value bound uses its length in place of H. Superpose the layers and the floor. These bounds apply to arbitrary measurable directions.

## Adaptive Lobatto center

precise.py, tighten.py, center_check.py and sharper.py define an exact center via interpolation, with stored balls enclosing its data. There are 4448 physical X cells from s=-100 to 416. The minimum log spacing is 1/512 near the velocity trough and maximum 1/8. Use t in [-1,1], u=X/Xleft=1+l+l t, l=(exp(H)-1)/2. Interpolate degree 38 at Lobatto nodes, using a shared endpoint for adjacent cells. Below -48 use a linear seed. From 48 on, obtain candidate p and W by local series integration with the candidate velocity. The affine correction in fix() makes the endpoints common even if the raw series differ. On the last cell W ramps linearly in X to zero. W vanishes to the right and extends linearly to X=0 on the left. Rescale p globally to agree with X at s=-100. The velocity polynomial is auxiliary. The exact c comes from integrating W dX/X including the left ray. Check W nonnegative, p positive, the weight bound and positivity of the true V.

For the convolution at 127 Lobatto points per cell use the measure
`-log|(X+Y)/(X-Y)| dY/(pi X)`.
At log gap below .075 integrate both logs against the polynomial exactly by parts. For the log of |t-y| set b=log|1-y| and a0=log|-1-y|. Start v=b-a0 and for powers j=0,1,... update v=y v+int t^j dt over [-1,1]. The moment is (b+(-1)^j a0-v)/(j+1). At coincidence the undefined endpoint log cancels, so use zero in its place. For the rest use the expansions

```
Y<X    -k sum_{i>=1} (Y/X)^(2i)/(2i-1)
Y>X    -k sum_{i>=0} (X/Y)^(2i)/(2i+1).
```

Through order 640 the omitted absolute contribution is bounded by k R^641 int W ds/(1-R), R=exp(-.15). Add W(-100) k log 2 for the omitted linear origin. Positive W justifies the mass bound. Near moments use 615 bits and exponential moments use 880 bits.

The following step extends the velocity check to every point. Bound best degree M=126 approximation to uV. Each log of a separated affine factor with outside root y in t has remaining Chebyshev series bounded by 2 rho^(-M)/((M+1)(rho-1)), rho=|y|+sqrt(y^2-1). For log(X+Y) everywhere and log|X-Y| outside the target plus its two neighbors, rho>=3.2 by the knot checks. To change dY/Xleft to dY/Y use Y/Xleft<=2.5 or Y/Xleft<=2l rho when the former fails. Thus the term with factor 8 and exponent -(M-1) in bound_tail() covers both distant logs before division by pi.

For the three neighboring pieces integrate the remaining log by parts in the same t coordinate. Besides polynomials of degree <=39 this gives polynomial primitive differences times endpoint logs. At the outside knots truncate the log at M-39 and multiply by the uniform primitive bound. At a shared knot t0=+1 or -1 combine the primitive jumps before taking absolute values. For (t-t0)^j log|t-t0| the absolute Chebyshev coefficient for n>j is
`2^(1-j) (2j)! (n-j-1)!/(n+j)!`.
This follows from the log series and multiplication by t-t0, and its telescoping tail past M is
`2^(1-j) (2j-1)! (M-j)!/(M+j)!`.
The same argument includes the linear origin and the zero continuation. After summation, multiplication by l for the local change of variables and division by pi, this gives tailV. We deliberately use the elementary DCT-I bound 2M on the interpolation norm. Each of the M+1 coefficient functionals costs at most twice the input maximum with half weights at the two ends. Since u times the candidate velocity has degree <=39, 1<=u<=1.14, the uniform error is bounded by
`2M*1.14*(node_error+geom_error)+(1+2M)*tailV`.

Bound the accumulated error in log P by integrating the defect of p_s/p=a/V-1. Use the polynomial numerators
`(a-Vhat)p-Vhat p_s` and `Vhat(W+Vhat W_s)-a scale p` and charge the uniform V error separately. sharper.py takes the smaller of an interval power bound and the sum of absolute Chebyshev coefficients after exact monomial conversion. The weighted residual F satisfies a transport comparison with decay at least 1/V-beta and forcing divided by V omega. Take the larger of the incoming bound and the fastest allowed update towards the stationary upper bound. At the left endpoint |log(P/X)|<=2 CD ||W|| X/inf V. Substitution of linear W gives left_error. On the last ray V<=c and V>=c-kbeta ||W|| 2^(-1-beta) X^(-beta), kbeta=cot(pi beta/2)/(1-beta), from the same two kernel series. Then P/omega decreases and the right stationary bound is finite. This treats both exterior rays. For V_s inside the projection range use K*W_s and an in-cell secant of length 1e-14. Its error is bounded by twice the value error divided by that length, plus ||W_s|| times the kernel modulus and the polynomial second derivative times the length.

## Triangularization, finite inverse and adjoint

For a direction h put nu=ell h, z=D*h, v=nu/2+z, f=T h=DG[h], m=delta log P and d=f-Gm. Then

```
m_s = nu/V-a v/V^2
d_s = -d/V+(Q/a-G)nu/V+((1+a)G-2Q)v/V^2.
```

On each cell project f/X orthogonally onto Legendre degrees 0,1,2 in dX and multiply back by X. The range has three modes with physical degree at most three. The left ray uses X lim f/X=-4 nu X/c^2 and the right ray zero. Write Pi=E Pj, with columns omega(Xleft) u P_i(t), and X on the origin ray. Pj is used only after T or on the finite space. The maximum mesh width is <=.5, so ||E|| into the omega norm is <=3 exp(.625)<6. The lift of row bounds sums the three entries times exp(H) omega(left)/omega(right) divided by the lower alpha. This uses monotonicity of X/omega.

Form M=Pj T E. For the proposed binary inverse B let delta_i bound row i of I-B(I-M) in absolute row sum, delta=max delta_i<1. Hence Bstar=(I-M)^(-1) exists. For every bound vector b on the rows of B applied to some forcing, bound the correction in row i by delta_i max b/(1-delta) and lift only once. With A=I+E Bstar Pj T,

```
I-A(I-T) = A(I-Pi)T.
```

This is why Z0=0. The finite uncertainty appears in the corrected responses. A is identity plus finite rank. Invertibility of A(I-T) implies surjectivity, hence injectivity, of A.

On a cell the two endpoint outputs m,d and three moments of f/u are homogeneous transfers plus integrals l int(b nu+u w v)dt. For m the integrands are b=1/(uV), w=-a/(uV)^2. For d use b=(Q/a-G)/(uV), w=((1+a)G-2Q)/(uV)^2, both times H=exp(-int_s^end 1/V). For a moment set r=(2i+1)P_i/(2u). Its multipliers on the two unpropagated sources are Jm=int_t^1 rG dt and Jd satisfying Jd'=l Jd/(uV)-r, Jd(1)=0. Evaluate homogeneous transfers at -1. Validate H and Jd by their terminal and differential defects with backward propagation <=1. Check truncated reciprocals by residual over the positive minimum. Truncation encloses discarded powers by a pointwise error. Integrate midpoint polynomials exactly and add twice the sup of the variable remainder in tail() and integ().

For a source polynomial in y=Y/Xleft of the target, integrate y^n log|(u+y)/(u-y)|, n=1,2,3. The three primitives in matrix.prim() follow by parts, with lower value zero at y=0. Integrate their target logarithms with the same moment recurrence at 670 bits. From log gap 2 use ten geometric terms, with remainder <= k exp(-44)/(1-exp(-4)) in the kernel after the constant part. Past 17 use only the step part with bound 2k exp(-34)/(1-exp(-34)). Both fit the 1e-14 charge. The unscaled source has integral of its absolute value in ds at most one, also for the origin. The bound 4 on the D response follows from the constant k and the integrable negative part times exp(.5). Matrix assembly propagates both initial errors and the endpoint transfers. LAPACK supplies a dyadic proposal. On B8 one floating Newton correction B <- B+(I-B(I-M))B is applied before checking the final dyadic proposal. Arb bounds the left defect including matrix uncertainty.

Back-propagate each signed B row through the transfers before taking absolute values. This yields a scalar times nu, an integral of J z in ds and an origin error. The local coefficients for J are u^2 w times the signed incoming multipliers, with the moment weights restored. J is continuous because the integrated adjoints of the piecewise output density are continuous across cells, and vanishes at the right end. Its absolute value weighted by the z bound above, the nu term and the initial errors give the row action on the omega unit ball. Adding 1/.07 after lifting bounds ||A|| from omega to omega alpha.

## Projection errors on rough inputs

Set g=G/X, q=Q/X, gs=G_s/X, delta=d/X, Z=V-a/2, b=((1+a)g-2q)/V^2 and b0=(q/a-g)/V+b/2. Split m=M nu+mz, delta=D0 nu+dz. Then

```
M_s=Z/V^2                 mz_s=-a z/V^2
D0_s=-(1+1/V)D0+b0        dz_s=-(1+1/V)dz+b z.
```

Advance each equation by interval comparison. For y'=-a1(y-target), a1 positive, the endpoint is a convex combination of the incoming value and a value in the target range, with incoming coefficient exp(-int a1). The hull with the incoming enclosure bounds intermediate values. Subdivide at center and projection knots and additional interior nodes.

Write R=f/X and cb=(2q-g)/V^2. Then

```
f_X = gs m+q nu/(aV)-delta/V-cb v
R_t = (l/u)(f_X-R).
```

Let S denote the s derivative of f_X treating v as constant, differentiating m and delta by the equations above. The needed coefficients follow from gs=(q-g)/V, g_s=gs-g, q_s=q(a/V-2-V_s/V). Take z0 halfway between the infimum and supremum of z on this cell and v0=nu/2+z0. Split off a rough function with t derivative -(l/u) cb (v-v0). The smooth remainder has second derivative

```
(l/u)^2 [ S-2(f_X-R)+(cb_s-cb)(v-v0) ].
```

This follows by differentiating the smooth first derivative with the frozen v0, without differentiating z. Since the projection kills quadratic polynomials in R, subtract any constant curvature. Use the midpoints of the interval coefficients of nu, mz, dz, z times nu, the two initial values and z0 respectively. The residual bound reg in envelope.py uses coefficient radii, variation bounds jumpm and jumpd and half the oscillation for z-z0. The rough derivative bound is l sup|cb| osc(z)/2. All components are handled separately.

For orthogonal projection P2 in dt, the RMS norms of the two residuals are bounded by
`reg sqrt((8/15)/120)` and `rough sqrt((2/3)/12)`.
Indeed the associated Legendre derivative energies with weights (1-t^2)^j on modes n>=3 have eigenvalues (n+j)!/(n-j)!, at least 120 or 12 for j=2 or 1. Bessel's inequality followed by the integral of the weight suffices. For pointwise errors use the Peano kernel
`k_j(x,t)=(I-P2)_x (x-t)_+^(j-1)`,
where degree zero denotes a step. Its squared integral in t is, with y=x^2,

```
j=1    3(175y^3-215y^2+57y+15)/560
j=2    -(315y^4-1428y^3+1350y^2-348y-17)/10080.
```

Both maxima occur at y=1. peano.py checks both expansions and factors the endpoint differences exactly. Cauchy-Schwarz gives the pointwise constants sqrt(12/35) and sqrt(8/315). Multiply by the cell maximum X and divide by the minimum weight for the identity term of A.

## Two primitives and adjoint smoothing

For each projected component supported on the interior, rho=X r(t) where r is orthogonal to 1,t,t^2. Consequently the integrals of rho, X rho, X^2 rho against ds vanish on every cell. In particular nu=0. Define

```
q1(s) = int_{-infty}^s rho ds = Xleft l int_{-1}^t r dt
q2(s) = exp(-s) int_{-infty}^s exp(v) q1(v) dv
      = (l/u) int_{-1}^t q1 dt.
```

The first primitive vanishes at both ends and is orthogonal to 1,t in dt by parts. The second also vanishes at both ends. For a function with modes n>=m the squared integral of its primitive divided by 1-t^2 is at most its squared L2 norm divided by m(m+1). Integrate the Legendre differential equation once and use the orthogonal weighted first derivatives. Applying this for m=3 and 2 and using ds=l dt/u yields cell squared bounds

```
q1      2 l^3 Xleft^2 RMS(r)^2/12
q2      the preceding bound times l^2/6.
```

The translation-invariant map h -> D*h_s has L2 norm at most one. Indeed the Mellin integral of -K against exp(-beta r) is cot(pi beta/2)/(1-beta) by the series above and the tangent partial fraction expansion. For the derivative take the imaginary-axis limit, multiplying by the frequency. Equivalently split off the constant step in K first, leaving an L1 remainder and the derivative of the step. The multiplier modulus is
`|xi| coth(pi |xi|/2)/sqrt(1+xi^2)<=1`
by sinh(pi |xi|/2)>=|xi|, including the limit at zero. The constant addition from D has zero derivative.

It follows immediately that |int J (D*rho) ds|<=||J||2 ||q1||2. For every branch B3 through B8 let L be the continuous piecewise chord of J in physical X. Extend it by zero on the right and linearly in s from zero to Jleft on the one-unit interval before the first knot. Since q1=q2'+q2, integrate by parts after commuting the multiplier with differentiation. A second bound is

```
||J-L||2,interior ||q1||2 + ||L-L'||2,R ||q2||2
+ |Jleft| CD Xleft ||rho||omega.
```

The last term pays for the left extension by the direct z bound. On each cell every monomial of degree >=2 differs from its chord by at most one. Combine the signed quadratic coefficient first, add the absolute higher terms, and add twice the remainder for pointwise interval errors. For L' the chord slope in t is multiplied by u/l. The extra left interval costs at most 4 |Jleft|^2 in the squared derivative combination. Take the smaller of these two bounds row by row, then add the origin error scaled by the actual omega bound of rho. Only after this step apply the finite Neumann correction and lift. This order avoids multiplying the rough projection error by a worst-case inverse norm.

## Rays, second variations and conclusion

The constants and exact numerical margins in margins.py use the entire radius 1e-6 omega ball for the domain and second derivatives. For X<=1e-7, |Z|<=CD (||Wbar||+1e-6) X, a>lo>0, V>vl>0. Here lo is the downward endpoint of cbar-2-2 lh r, hi the upward endpoint of cbar-2+2 lh r, r=1e-6, and vl is the downward endpoint of lo/2-CD (||Wbar||+r) 1e-7. These strict inequalities are checked before using their reciprocals. Integrating -2Z/V bounds log(P/X). Substitute this in q, then use V g_s+(1+V)g=q, then gs=(q-g)/V. The bounds for |q-2|, |g-4/c|, |gs-4/c| divided by X are 2300, 2300, 110000. Substitution in the four split equations bounds |M|, |mz|, |D0+4/c^2|, |dz| divided by X by 9000,130,150000,200. Hence |m|<=26000 X and |d+4 nu X/c^2|<=500000 X^2. For f use V f_s+f=Q(m+nu/a-v/V)-G_s v. Adding 4 nu (1+V)X/c^2 to the forcing cancels the leading term. The remainder is <=300000 X^2 by margins.py. This gives the left projection cost with slack. Initialize split comparisons at s=-36 and the matrix at the first projection knot.

Throughout the ball let aa bound |v|, bb bound |m_s| by both the direct and origin-subtracted formulas. Integrate bb and 2 aa bb/V to bound m and its mixed derivative by mb,m2. Bound the logarithmic variation of Q/V by cc=mb plus a bound for |nu/a-2v/V|. The ball Q/omega is at most the center value times (a/abar)(Vbar/V) exp(1e-6 mb). Positive majorants gg,ff,nn of G,DG,D2G divided by omega have decay 1/V+(log omega)' and sources

```
(Q/omega)/V
gg aa/V^2+(Q/omega) cc/V
2 ff aa/V^2+2 gg aa^2/V^3+(Q/omega)(cc^2+lh^2/a^2+2 aa^2/V^2+m2)/V.
```

These follow by differentiating G_s+G/V=Q/V twice. At the origin use 3, 500 and the upper endpoint of Nleft from margins.py. With x=1e-7, u=lh/2+CD x, q=(2+2300 x)x/omega(x), v=vl, h=26000 x+lh(1/lo+1/v)+2 CD x/v, this is

    Nleft=1000 u/v+6 u^2/v^2+q(h^2+lh^2/lo^2+2 u^2/v^2+2000000 x).

The damping there is at least 1/V. Use m2<=2000000 X. Beyond the last projection node the kernel beta moment and nonnegative center give 2.08<V<2.30 on the ball. Decay exceeds .18. For distance t past the node the bound for Q/omega at the node extends with factor (2.30/2.08) exp(-.55t). Also bb<=2, m2'<=6 and cc<=mb(node)+cc_offset+2t. Use cc_offset=lh/lo+2 ah/2.08 and cc2_offset=lh^2/lo^2+2 ah^2/2.08^2 in the mixed second source. Both are rounded upward. Bound t and t^2 times the exponential by 1 and 2 respectively. Include the incoming values and the stationary bounds for the full ray. The center first variation uses the sharper signed nu and z propagation at the last node. These estimates justify differentiation in the weighted norm by uniform Taylor bounds. The projection vanishes on the open right ray.

Finally use Y0=||A|| ||F||omega from sharp.json, Z2=||A|| sup nn, and multiply the two exterior projection bounds by ||A||. The strict radii polynomial and contraction tests make W-AF(W) a contraction into the closed r0 ball. A is injective as above. The speed enclosure is cbar +/- lh r0. This proves local uniqueness in the ball only.

The zero has a positive continuous representative W=G. Put Theta=XP, U=X(V-c), extend W,U oddly and Theta evenly. Then Theta_X=Q, VX Theta_X=a Theta, W+V W_s=Q. Changing variables gives U=-(1/pi) int W(Y) log|(X+Y)/(X-Y)| dY on the positive ray, hence U_X is the Hilbert transform of odd W. At zero W is locally Lipschitz by the origin bounds and transport. If W is locally Holder C^(k,gamma), localization of the Hilbert transform gives the same for V=c+int_0^1 U_X(tX) dt. For b vanishing at zero, int_0^1 b(tX) dt/t preserves this regularity. Apply this to a/V-2 to get the even factor Psi=Theta/X^2 with Psi(0)=1. For w=W/X, b=1+1/V, b0=b(0), Phi=exp int_0^1 (b(tX)-b0) dt/t, the bounded solution is

```
w(X) = Phi(X)^(-1) int_0^1 t^(b0-1) Phi(tX) a Psi(tX)/V(tX)^2 dt.
```

It is even and locally C^(k,gamma), and the equation for Xw' gives W_X the same regularity. Induction proves smoothness with w(0)=4/c. The beta decay of V-c at infinity gives positive asymptotic constants for P exp(2s/c) and W exp(s/c) by their integrating factors. No stability count follows from profile existence.
