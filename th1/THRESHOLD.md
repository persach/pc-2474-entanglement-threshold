# The critical geometric-mean duration of two aligned axial sources

PC2474-TH1 · Oleg Grudinov, Independent researcher · 29 December 2026 UTC

## Result

Let $D$ be the center separation and $T_i$ the lengths of the closed interval hulls of the supports of the two **effective** profiles, including the spatial averaging below. Let $t=c\sqrt{T_AT_B}/D$. In the vacuum prescribed-source model specified in §1, with ideal local returns and freedom to reduce both amplitudes by a common factor, the set of durations allowing an entangled output from some separable input is exactly
$$
                         (t_*,\infty).
$$
The following finite matrix limit defines the **exact constant implicitly**. Use the finite real matrices in §4 and their largest singular values. There is a unique solution in $1\le r\le6/5$ of
$$
                 \lim_{n\to\infty} F_n(r)=1,\qquad t_*=2r.                 \tag{1}
$$
Equation (13) gives a uniform effective error and §5 gives a terminating two-sided refinement rule. No optimization over functions or continuous parameters is needed to define any $F_n$. The numerical certificates in §§6–8, with rational auxiliary checks in [constants.py](constants.py), give
$$
                  \boxed{2.377464582<t_*<2.377464582202}.              \tag{2}
$$
The upper test uses an actual extended source. The lower test treats independent shapes of either sign, unequal lengths, arbitrary offsets, and the full energy space. The proof uses no symmetry conjecture about maximizers.

At the threshold the largest normalized response is one in the supported energy space. It is also the supremum for physical programs. Equality of the response with one never entangles. If the compact branch difference in the axial stress is square integrable in spacetime in at least one laboratory, even equality of the response with one at this duration is impossible (§5). The strict entanglement result needs no such extra regularity for the exclusion.

### 1. Physical inputs and reduction

Use $c=\hbar=1$ and take $D$ as the length and time unit until units are restored. Take the linear metric with $g=\eta+\kappa h$, signature $-+++$, $\kappa^2=32\pi G$, coupling $\kappa h_{\mu\nu}T^{\mu\nu}/2$, prescribed compact branch differences and incoming Minkowski vacuum. Branches $i,j\in\{0,1\}$ select $T_{\rm common}+iX+jY$. The differences include the controls, with only
$$
 X^{00}=\partial_x^2 q_A,\qquad X^{0x}=X^{x0}=-\partial_t\partial_x q_A,\qquad
 X^{xx}=\partial_t^2q_A
$$
and likewise for $Y$. Conservation follows by commuting derivatives. Each generator is radial at each time about its own fixed center, both axes are the line of centers and the enclosing balls are disjoint. Time dependence need not factor. For a unit vector $\mathbf e$ in local coordinates use
$$
 U_i(t)=\int q_i(t-\mathbf e\cdot\mathbf x,\mathbf x)\,d^3x .
$$
This is independent of $\mathbf e$. Use real zero extensions, compact supports and finite fifth moments. A physical time program of half-length $a$ and radius $b$ has effective length at most $2(a+b)$ in these units. The optimization allows any physical scale compatible with the assumptions. It excludes branch-dependent incoming waves, correlated apparatus records, and extra couplings. It makes no claim about arbitrary arrangements of several centers or about a constitutive model of the apparatus.

Here are the channel inputs, with normalization made explicit so that this note can be checked separately. For $\widehat u(\omega)=\int e^{i\omega t}u(t)\,dt$ put
$$
 m_j(u)=\int_0^\infty \omega^j|\widehat u|^2\,d\omega,\quad E=m_5/\pi,\quad
 K(z)=(1-iz-z^2/3)e^{iz}.
$$
Write $R,R'$ for the responses in the two directions, $\Phi=(R+R')/2$ and $C$ for the cross covariance. The transforms are taken in the separate local time coordinates. A positive $s$ delays the center of A relative to B. The input formulas are
$$
 \Gamma_i=\frac{4G}{15\pi}m_5(U_i),\qquad
 \Phi+iC=\frac{24G}{\pi}\int_0^\infty K(z)
 \operatorname{Re}\!\left(e^{-izs}\overline{\widehat U_A(z)}\widehat U_B(z)\right)\,dz .
                                                                    \tag{3}
$$
Here $G$ incorporates the unit convention. More explicitly if the profiles are $Q_{0i}$ times dimensionless functions, the common factors are $GQ_{0i}^2/D^4$ and $GQ_{0A}Q_{0B}/D^4$, respectively, with dimensionless $z=\omega D$.

For clarity, the retarded and symmetric pairings below are $8\pi G$ times the tensor pairing with trace reversal on one input and respective kernels
$$
 g_R(t,\mathbf x)=\delta(t-|\mathbf x|)/(4\pi|\mathbf x|),\qquad
 g_H(t,\mathbf x)=\int\frac{d^3k}{2|\mathbf k|(2\pi)^3}
 \cos(|\mathbf k|t-\mathbf k\cdot\mathbf x).
$$
The second kernel is the vacuum half anticommutator. Both pairings are taken on conserved differences, with the harmonic-gauge constraints imposed on incoming homogeneous fluctuations and null states removed. For a check, the trace-reversing contraction of the two conserved tensors in frequency space gives $(k_x^2-\omega^2)^2\widetilde q_A^*\widetilde q_B/2$. In the exterior, radial averaging of the Helmholtz kernel multiplies the center kernel by the two radial form factors at $|\mathbf k|=|\omega|$, by the spherical mean identity. The factors are the transforms of $U_i$. Moving the axial derivatives to the separation gives $(\partial_D^2+\omega^2)^2 e^{i\omega D}/D=24 K(\omega D)/D^5$. The advanced kernel is its conjugate. On the cone the contraction is $\omega^4(1-\mu^2)^2/2$ times the form factors. The vacuum measure $d^3k/[2k(2\pi)^3]$ and the single-register coefficient $\kappa^2/8$ give the first formula using $\int d\Omega(1-\mu^2)^2=32\pi/15$. Also
$$
 \frac{45\,\operatorname{Im}K(z)}{z^5}=
 \frac{15}{16}\int_{-1}^1(1-\mu^2)^2\cos(z\mu)\,d\mu =: L(z).
                                                                    \tag{4}
$$
This follows by elementary integration. It gives the covariance in (3) and $|L(z)|<1$ for every $z>0$. By taking the difference of the directed kernels, $C$ and $(R-R')/2$ are, up to convention for the sign of the latter, the real and imaginary parts of the same integral with multiplier $\operatorname{Im}K$ and **unprojected** delayed product. Consequently
$$
                  C^2+((R-R')/2)^2 <4\Gamma_A\Gamma_B                 \tag{5}
$$
for nonzero profiles, by strict contraction and Cauchy–Schwarz. $C$ is the symmetric covariance. Only the other quadrature involves the directed difference.

The retained two-register channel multiplies matrix entries in the branch basis. In the Gaussian prescribed-source convention its exponent between $L_d=iX+jY$ and $L_{d'}$ is
$i B(L_d-L_{d'},L_d+L_{d'})/2-N(L_d-L_{d'},L_d-L_{d'})/2$
up to local phases, where $B$ is the retarded pairing and $N$ the vacuum symmetric pairing. Thus $B(X,Y)=R$, $B(Y,X)=R'$, $N(X,Y)=C$, $N(X,X)=2\Gamma_A$, $N(Y,Y)=2\Gamma_B$. This is the linear source channel of the supplied manuscript, equations (2)–(3). Equivalently it follows by normal ordering the time-ordered exponential with central commutator and taking the vacuum Weyl expectation. Common histories change local phases only. Assume separately controllable retained qubits and factorized final local records.

For ideal returns the exact test on $|++\rangle$ is
$$
       \cosh C-\cos\Phi>2\sinh\Gamma_A\sinh\Gamma_B.                   \tag{6}
$$
Indeed, after local centering the simultaneous-flip blocks of the partial transpose of $4\rho$ have diagonal entries $1\pm ab e^C$ and $1\pm ab e^{-C}$, with the same block sign in both entries, where $a=e^{-\Gamma_A}, b=e^{-\Gamma_B}$. The off-diagonal moduli are $|b e^{-iR'/2}\pm a e^{iR/2}|$. The diagonals are nonnegative by covariance positivity. The determinants are $(1-a^2)(1-b^2)\pm 2ab(\cosh C-\cos\Phi)$. Use the [two-qubit partial transpose theorem](https://arxiv.org/abs/quant-ph/9605038) and compare [Sugiyama, Matsumura and Yamamoto, Eq. (15)](https://arxiv.org/pdf/2308.03093). The output on any pure product is a local diagonal filtering of the output on $|++\rangle$, by entrywise action. Convexity covers all separable inputs and further local dephasing preserves the obstruction.

Zero loss forces a zero effective profile, both mixed terms vanish and there is no entanglement. Otherwise set
$$
       J=\frac{\sqrt{\Phi^2+C^2}}{2\sqrt{\Gamma_A\Gamma_B}}.
$$
For $J\le1$, the left side of (6) is bounded by
$\cosh\sqrt{\Phi^2+C^2}-1\le 2\sinh^2\sqrt{\Gamma_A\Gamma_B}\le 2\sinh\Gamma_A\sinh\Gamma_B$.
Use the cosine bound, the positive series and Cauchy–Schwarz on the series of $\sinh$. Under a common amplitude factor $\sqrt{\lambda}$ all four quantities scale by $\lambda$. The margin in (6) becomes $2\lambda^2\Gamma_A\Gamma_B(J^2-1)+O(\lambda^4)$. Hence $J>1$ is necessary and sufficient on an amplitude ray, with all sufficiently small **positive** $\lambda$ working. At zero amplitude the output is separable. Fixed amplitudes require (6). A factorized return modulus $\eta_i>0$ adds $-\log\eta_i$ to $\Gamma_i$ in (6). No fixed loss tolerance is assumed for the new threshold.

### 2. Energy space and moment bounds

Let $\mathcal H$ be the real space supported on $[-1,1]$ in $H^{5/2}(\mathbb R)$ with squared norm $E$. This is exactly the finite-energy space here. Indeed $|\widehat u|\le\sqrt2\|u\|_2$ controls the frequencies below 1 by $(2/\pi)\|u\|_2^2$ in Plancherel, with the rest bounded by $E$. Compactly supported distributions with finite fifth moment also have locally bounded transforms. Interior smooth tests are dense by inward dilation and then mollification in the whole-line norm.

Use $w=(1-x^2)_+^{5/2}$ and orthonormal polynomials $p_j$ for $w\,dx$ with positive leading coefficients. Write
$$
 \lambda_j=\prod_{k=1}^5(j+k),\qquad e_j=w p_j/\sqrt{\lambda_j}.
$$
These are an orthonormal basis for $\mathcal H$. Here are details of the ingredient from the earlier duration supplement, also related to [Dyda, Kuznetsov and Kwaśnicki, Theorem 3](https://arxiv.org/pdf/1509.08529). For any polynomial $p$, $wp$ has two continuous derivatives after zero extension. Its third derivative is a smooth factor times inverse square root distance near either end. Splitting at distance $1/|\omega|$ and integrating once by parts away from the endpoints gives $\widehat{wp}=O(|\omega|^{-7/2})$. With the Hilbert kernel $\mathrm{pv}(1/(\pi x))$, $|D_x|^5=\partial_x^5\mathcal H_{\rm Hilbert}$. Inside the interval, the Hilbert transform of $(1-x^2)_+^{1/2}$ is $x$, by $y=\cos\theta$ in the integral over $y$ and the tangent half-angle substitution. Polynomial division gives an interior polynomial of degree $j+5$ for $wp$ with the leading coefficient of $p$ of degree $j$. Five derivatives give a triangular map with diagonal $\lambda_j$. Pair first with interior tests, then use density to pair with every supported energy function. Symmetry for weight $w$ diagonalizes the map in $p_j$. Completeness follows because orthogonality in energy would imply all ordinary polynomial moments vanish.

For $u=w\sum a_j p_j$ we have
$$
 E=\sum\lambda_j a_j^2,\quad \int u^2/w=\sum a_j^2,\qquad
 \int |u'|^2/(1-x^2)^{3/2}=\sum (j+1)(j+5)a_j^2 .
$$
For the last identity integrate by parts. The symmetric polynomial map is $p\mapsto-[(1-x^2)p'-5xp]'$. Finite sums and continuity suffice for the unweighted bounds. In particular on indices $j\ge N$,
$$
  \|u\|_2^2\le E/\lambda_N,\qquad
  \|u'\|_2^2\le E/[(N+2)(N+3)(N+4)].                                \tag{7}
$$
We record the sharper full-space bounds and rounded constants used below for $E=1$,
$$
 \|u\|_2^2\le1/158,\qquad \|u'\|_2^2\le1/43,\qquad
 (\|u\|_2,\|u'\|_2,\|u''\|_2)\le (0.080,0.153,0.54)=:(u_0,u_1,u_2).
                                                                    \tag{8}
$$
Indeed, use (7) for odd functions. For even functions separate $e_0$. With $Z=\int w=5\pi/16$ use expectation under $w/Z$, $g_0=w$, $g_2=-w''=5(1-4x^2)\sqrt{1-x^2}$, means $\mu_i$ and variances $v_i$. On the two lengths of the constant and remaining energy components the forms $\int u^2,\int |u'|^2$ are bounded by matrices with diagonals $\mu_i/120,1/b_i$ and off-diagonal $\sqrt{v_i/(120\cdot2520)}$, $b_0=2520,b_2=120$. This follows by subtracting the mean in the mixed term, integrating once by parts for index 2 and applying weighted Cauchy–Schwarz. The means are $(512/693,160/63)/Z$. For $\mathbb E x^{2j}=h_j$, $h_0=1$, $h_{j+1}/h_j=(2j+1)/(2j+8)$, the second moments are $\sum_{j=0}^5(-1)^j{5\choose j}h_j$ and $25(1-9h_1+24h_2-16h_3)$. Subtracting these matrices from $I/158,I/43$ respectively gives positive diagonals and determinants $>1.37\cdot10^{-7},4.06\cdot10^{-6}$ by substitution with $3.1415926<\pi<3.1415927$. Finally $m_4/\pi\le43^{-1/3}<0.29$ and $m_3/\pi\le43^{-2/3}$ by interpolation with $m_5$.

For later use the corresponding Fourier functions at half-length $a$ are
$$
 g_j(a,z)=\sqrt{2(j+3)}\,J_{j+3}(az)/z^3,\qquad
 \widehat{a^2e_j(\cdot/a)}(z)/\sqrt\pi=i^j g_j(a,z).                  \tag{9}
$$
At zero only $g_0=a^3\sqrt6/48$ survives. To verify (9) take $W_j=(1-x^2)_+^{j+5/2}$. The polynomial $(-1)^j W_j^{(j)}/w$ is orthogonal to lower degrees and has leading coefficient $(2j+5)!/(j+5)!$. Its squared weighted norm is $j!$ times that coefficient times $\int W_j$, by integration by parts. Transform $W_j$ by the [Poisson integral for Bessel functions](https://dlmf.nist.gov/10.9), or integrate the exponential series with beta moments, to get $\sqrt\pi\Gamma(j+7/2)(2/z)^{j+3}J_{j+3}(z)$. Normalization gives (9).

### 3. Global reductions and strict crossing

Center the two enclosing intervals at their own origins and put
$$
                 a=rq,\quad b=r/q,\quad r=t/2,\quad x=\log q.
$$
After separately normalizing the energies the pulses are $U=a^2 u(\cdot/a)$ and $V=b^2 v(\cdot/b)$ for arbitrary unit vectors in $\mathcal H$. Write $A=\widehat U/\sqrt\pi$, $B=\widehat V/\sqrt\pi$. The normalized complex bilinear form is
$$
          M=45\int_0^\infty K(z)\operatorname{Re}(e^{-izs}\overline A B)\,dz ,
          \qquad J=|M|.                                             \tag{10}
$$
Projection to a real unit direction $d_\theta=(\cos\theta,\sin\theta)$ gives a real bilinear form between two copies of $\mathcal H$. The supremum over unit inputs of its absolute value is its real operator norm. Taking the maximum over a **single** $\theta$ modulo $\pi$ gives the optimum of $J$. The frequency product inside the real part stays unchanged.

We first restrict $r\le6/5$. For any unit pulses, $|K|\le 1+z^2/3$ and (8) give $|M|\le45r^5/158+15r^3/43<2$, and the bound is below one for $r\le1$. Exchange labs and reverse time in both profiles as needed to take $q\ge1,s\ge0$. This uses the freedom to choose both profiles.

**Unbalanced lengths.** For the constant part of the majorant use the Fourier $L^1$ norm on the long side and the time $L^1$ norm on the short side. Indeed
$\int_0^\infty|\widehat u|\,dz/\pi\le\sqrt{\|u\|_2\|u'\|_2}$
by Cauchy–Schwarz with weight $1+h^2z^2$ and $h=\|u\|_2/\|u'\|_2$. For the quadratic part put both derivatives on the long side. Hence
$$
 |M|\le45r^5 q^{-1}\sqrt{2}\,u_0\sqrt{u_0u_1}
       +15r^3 q^{-2}u_2u_0 <1\qquad(q\ge2).                         \tag{11}
$$
The final inequality holds even at $r=6/5,q=2$. This includes the unbounded aspect ratio limit.

**Delay.** For $f(\sigma)=\int U(y)V(y+\sigma)\,dy$, the directed kernels give $24G(f+f'+f''/3)(s-1)$ and $24G(f-f'+f''/3)(s+1)$ in the conventions of (3). The two responses are supported in $|s-1|\le a+b$ and $|s+1|\le a+b$ by the shifted quadratic differential operator in (3). They are continuous by integrability, so vanish also at the outer endpoints. When either vanishes, $\Phi^2=((R-R')/2)^2$ and (5) gives $J<1$. For $1\le q\le 2$, $a+b\le3$, so $s\ge2$ is excluded at and above unity. The compact rectangle $1\le q\le2,0\le s\le2$ suffices for the threshold, whether or not it captures unrelated maxima far below one.

**Compactness and derivatives.** Let $P_N$ project to $e_0,\ldots,e_{N-1}$. On one tail of unit norm, placing both derivatives on the other factor gives
$$
 |M((1-P_N)u,v)|,\ |M(u,(1-P_N)v)|
 \le L_N(r,q)=\frac{45r^5u_0+15r^3q^2u_2}{\sqrt{\lambda_N}} .          \tag{12}
$$
The same estimates hold with a projection on the other factor or when both are tails. More precisely, subtracting $M(P_Nu,P_Nv)$ by telescoping costs at most $2L_N$. Thus both mixed blocks and the infinite corner are controlled. Finite sections are continuous in lengths and delay by continuity of translations and dilations in Sobolev norm. Uniform convergence gives a continuous compact operator family on our compact parameter set. The largest norm $F(r)$ over this rectangle and directions is continuous and attained, including by real unit vectors when nonzero.

Here are useful uniform bounds on the **forms**, for all fixed unit vectors and all directions. Differentiating twice in $s$ costs at most $45r^3u_1^2+15ru_2^2<8$. For $x=\log q$, the generator on a centered pulse is $\mathcal D u=2u-yu'$ with $y$ the unit interval variable, and $\mathcal D^2u=4u-3yu'+y^2u''$. The two sides have opposite first-derivative signs. Put $d_0=2u_0+u_1$, $d_1=u_1+u_2$, $d_{00}=4u_0+3u_1+u_2$. They bound the $L^2$ norms of $\mathcal D u,(\mathcal D u)',\mathcal D^2u$ respectively. By putting both spectral derivatives on the untouched side or one on each in the mixed term, the second $x$ derivative costs at most
$$
 45r^5(2d_{00}u_0+2d_0^2)+
 15r^3[(q^2+q^{-2})d_{00}u_2+2d_1^2] <160.
$$
These arguments apply directly on smooth tests. The resulting interpolation inequalities pass by density, so no extra differentiability of the maximizers is presumed. For a rectangle with side lengths $\Delta q,\Delta s$, linear interpolation first in $x$ and then in $s$ costs at most $20(\Delta q)^2+(\Delta s)^2$, by the second derivative error bound and $\Delta x\le\Delta q$. Each interpolant is a convex combination. No differentiability of a largest singular value is used.

**Strict crossing.** Fix the shapes and dilate both lengths and $s$ by $h$. The energy normalizations are unchanged and in (10) the new form is obtained by replacing $K(z)$ by $h^5 K(z/h)$. Write $m$ for any fixed projection. At the current scale $r$,
$$
 \left|\frac{dm}{d\log h}-5m\right|
 \le15\left(\frac{r^3}{43}+\frac{r^2}{43^{2/3}}\right)<\frac52
       \qquad(0<r\le6/5).
$$
Indeed $zK'(z)=e^{iz}(z^2-iz^3)/3$ and (8) controls the differentiated integral. Thus at $m\ge1$ this same projection grows strictly with scale and stays above one at every later scale through $6/5$. The scaled delay cannot exit the rectangle there by the delay exclusion. If $F(r_0)\ge1$, the maximizing direction can be signed so $m=F(r_0)$, giving $F(r)>1$ throughout $r_0<r\le6/5$. The witness of §8 and (11) guarantee a value above one before $6/5$. Continuity, the bound at 1 and this strict crossing prove existence and uniqueness of the root. This also excludes earlier branches and equality plateaux.

### 4. A definition by finite matrices with an explicit error

For integers $n\ge4$ use the grids
$$
 q=1+i/n\ (0\le i\le n),\quad s=j/n\ (0\le j\le 2n),\quad
 \theta=\pi l/n\ (0\le l<n).
$$
Put $z=k/n$. At each grid triple use the real $n\times n$ matrix with entries, $0\le u,v<n$,
$$
 \frac{45}{n}\sum_{k=0}^{n^2}{}'
 \operatorname{Re}(e^{-i\theta}K(z))\,
 g_u(rq,z)g_v(r/q,z)
 \cos((v-u)\pi/2-zs).
$$
The prime halves **only** the zero term. Define $F_n(r)$ as the largest singular value found among these finitely many matrices. In particular (1) is independent of the output of the search and of the fast certificate below. With $W_d=((6d-5)^2-1)^3$ and $\rho(R)=45/R^5+15/R^3$,
$$
 \boxed{|F_n(r)-F(r)|\le
 \frac{2[45(6/5)^5u_0+60(6/5)^3u_2]}{\sqrt{\lambda_n}}+
 \frac{25}{n^2}+\frac4{W_n}+\rho(n)\left(1+\frac{240}{W_n}\right).}     \tag{13}
$$
The first term is (12). The two continuous coordinates cost at most $21/n^2$ by interpolation. Rounding the direction modulo $\pi$ costs at most $2(1-\cos(\pi/(2n)))<3/n^2$ by projecting each fixed pair onto its nearest axis. The remaining terms follow from the sampling lemma next. These operator errors do not acquire a factor of $n$.

**Sampling lemma.** For a frequency step $1/d$, $d\ge4$, first sum all samples $k/d$ for $k\ge0$ with trapezoidal weight $1/d$, halving only $k=0$. On our compact rectangle the error in the whole complex number (10) is at most $4/W_d$ for unit arguments. The sampled fifth energy of each is at most $1+240/W_d$. If the sum for (10) stops at $R$ inclusive, an additional bound is
$$
     \rho(R)\sqrt{\Delta_A(R)\Delta_B(R)},\quad
 \Delta_A(R)=1+240/W_d-\frac1d\sum_{k=1}^{dR}(k/d)^5 |A(k/d)|^2,        \tag{14}
$$
with the same convention for $B$. Any nonnegative lower bound on the retained sum suffices. To see the last estimate, apply Cauchy–Schwarz with the fifth energy to the omitted samples.

Here is a proof of the periodic image bounds. Periodize in delay with period $P=2\pi d$. For $|u|>1$ the Abel limit of $\int_0^\infty K(z)\cos(zu)\,dz$ is $8i/[3(1-u^2)^3]$, by integrating the three monomials with a decaying exponential and taking its rate to zero. Similarly the limit with $z^5$ is $-120/u^6$ for $u\ne0$. Against the compact profiles this gives the response and energy autocorrelation outside their central supports of interaction, by dominated convergence at positive distance from the singularities. The profile-dependent response itself is continuous because its spectral integrand is integrable. Each shifted image $jP$ with $j\ne0$ has $|u|\ge |j|(6d-5)$ even after the offsets, since $s+a+b\le5$ and $2\max(a,b)<5$. The image errors are therefore bounded by
$$
 \frac{120}{\pi}\frac{2\sum_{j=1}^\infty j^{-6}}{W_d}
 \ \times\ \begin{cases}
 \|U\|_1\|V\|_1 &\text{for (10)},\\
 \|U\|_1^2 &\text{for the energy of }U .
 \end{cases}
$$
Use $\sum j^{-6}\le6/5$, $\|U\|_1\le\sqrt{2/158}\,a^3$ and its counterpart to obtain $4/W_d,240/W_d$. For finite sections, periodic summation gives exactly the trapezoidal series by integrating the translates for each Fourier coefficient. The image series converges locally uniformly by this decay and the sampled series converges absolutely by (9) or the endpoint estimate in §2. For general energy data one may first use smooth tests. The upper bound on the sampled fifth energy extends the sampling map by continuity into the weighted sequence space, with individual values fixed by $L^1$ convergence. The zero sample is continuous separately. Cauchy–Schwarz then passes the response estimate to the limit. This proves (14) and (13).

### 5. Effectivity, realization and attainability

For rational $r$ each $F_n$ is computable to any absolute error. For example, Taylor series with bounded remainders give rational intervals for the entries, the Frobenius norm bounds the effect of rounding them, and real algebraic root isolation on the rational Gram matrices gives the largest singular values. Use (13) with $n$ increasing and numerical error tending to zero. To refine a bracket with strict opposite signs for $F-1$, test both trisection points concurrently until at least one sign is certified, then retain the corresponding subinterval. At most one test can be exactly at the root. Each round therefore terminates and reduces the width by a factor at most $2/3$. This supplies an arbitrary-precision algorithm even if the root is itself a grid point. Section 7 accelerates a particular lower test.

#### 5.1. Support budgets and physical approximation

The two-interval formulation with budgets is legitimate. A shorter supported pair fits enlarged intervals of any larger product, and the delay can reflect their chosen centers. Conversely a pair in given intervals has actual duration no greater than the budget. At the root a unit pair attaining one has to span both intervals. A smaller actual product would give equality below the first crossing, excluded by §§1–3. Compression of both profiles with their delay is continuous and preserves a strict excess for sufficiently small compression. It follows already that an entangling pair at the infimum is impossible in the free space.

**From effective profiles to programs.** In any pair of intervals approximate each energy profile by an interior smooth function, then take $q_i(t,\mathbf x)=Q_i(t) f_{\epsilon_i}(\mathbf x)$ with that time program and a nonnegative smooth unit radial density of radius $\epsilon_i$ less than the freed gap. The line projections act by time convolution, have Fourier multipliers of modulus at most one tending pointwise to one, and increase support by at most $\epsilon_i$ on either side. Convergence holds in energy by dominated convergence. Supports stay in the given intervals and the balls can be kept disjoint. Both mixed terms converge by (8) and (10). Thus strict excesses persist and the physical supremum at the root is one.

For a target duration $t>t_*$, choose $t'$ with $t_*<t'<\min(t,12/5)$. Then $F(t'/2)>1$. Approximate as just described and use (6) at sufficiently small nonzero amplitudes. To prescribe the exact larger $t$, enlarge the intervals to that product and add arbitrarily small smooth time bumps reaching their two inner endpoints a distance $\epsilon_i$ from each edge. Use densities with full ball support and bumps of one sign near the endpoints, separated from the old temporal support there. Convolution then reaches the desired outer endpoints with no cancellation. These perturbations can be made arbitrarily small in energy. This also gives a sequence of finite programs descending to the threshold. For example choose successive rational budgets from the upper ends of strict brackets and search finite projections to a strict margin at an intermediate rational value. Each member can use smooth time approximations, finite radii and an individually chosen positive common scale. There is no uniform margin asserted along the sequence.

The controls here are prescribed with the displayed conserved stresses. A static common density with a plateau covering the support can dominate $|Q f_{xx}|+2|\dot Q f_x|+|\ddot Q f|$. Increasing it further makes the energy velocity $-\dot Q f_x/(\rho_0+Q f_{xx})$ small. The required stress includes the nonconvective part. All these bounds are finite for each smooth or compact $C^2$ example here. At fixed radius fractions and $Q_0/D^2$, the required density scales as $D^{-3}$, so a finite common mass suffices and the weak-field parameters can be made small by increasing $D$. This is a kinematic realization under the stated assumptions about preparation, degenerate controls and ideal return.

#### 5.2. Regularity of a maximizing pair

In fact neither effective profile of a maximizing pair at the root can be in $H^3(\mathbb R)$. Fix the maximizing projection with value one. Hold the shapes fixed and allow signed $x$ and $s$ locally. At fixed $r$ this is a global maximum in both variables, so both first derivatives vanish. The derivatives exist directly by the lower-order bounds in §3. Hence the derivative with respect to either log half-length separately, holding the delay fixed, is half the strictly positive joint dilation derivative (the delay derivative contributes zero).

Suppose the first profile belonged to $H^3$. Compress it about its center by $e^{-h}$, $h>0$, preserving energy. The difference is $O(h)$ in $H^2$ by the generator on compact supports, and $o(1)$ in $H^3$ by strong continuity. Interpolation gives $o(\sqrt h)$ in energy norm. With the second profile and projection fixed, the functional on the original first interval has norm one and takes value one at the first profile. Its Riesz vector is that profile. Thus the loss under this compression is half the squared energy distance, $o(h)$, contradicting the strictly positive derivative. Exchange the two sides for the other case.

For a compact radial generator with branch stress difference $X^{xx}=q_{tt}$ square integrable in spacetime, the sine formula for the radial Fourier transform gives
$$
 |\omega|^3 |\widehat U(\omega)|
 \le 4\pi\int_0^{b_{\rm lab}} r\,|\widehat{q_{tt}}(\omega,r)|\,dr .
$$
Cauchy–Schwarz in radius and Plancherel in time yield $U\in H^3$. This includes bounded compact stresses and the usual smooth spatial programs. Consequently such programs can only approach the optimal ratio at the root. For a convention admitting generalized generators solely by their finite-energy effective data, the free-space maximum exists. In fact any such effective profile has a distributional lift inside an arbitrarily small positive radius. Split it by a smooth partition into short pieces $f$, choose a smooth unit-integral $\chi$ in a neighboring disjoint short interval for each piece, and put
$$
 q(t,r)=\frac{f'(t-r)\chi(t+r)-f'(t+r)\chi(t-r)}{\pi r}.
$$
Here $r$ in the lift is a radial distance. The separated supports keep this away from $r=0$ and the time windows can be chosen close enough to fit the radius. Differentiating $U(\tau)=2\pi\int_0^\infty r\,dr\int_{\tau-r}^{\tau+r}q(t,r)\,dt$ gives
$$
 \begin{aligned}
 U'(\tau)&=2\pi\int_0^\infty r[q(\tau+r,r)-q(\tau-r,r)]\,dr\\
 &=2\int_0^\infty\sum_{\sigma=\pm1}
 [f'(\tau)\chi(\tau+2\sigma r)-\chi(\tau)f'(\tau+2\sigma r)]\,dr\\
 &= f'(\tau)\int_{\mathbb R}\chi(y)\,dy-\chi(\tau)\int_{\mathbb R} f'(y)\,dy=f'(\tau).
 \end{aligned}
$$
The substitutions $y=\tau\pm2r$ each contribute a Jacobian $1/2$. Compact support gives $U=f$. Sum over the pieces. This lift illustrates the regularity issue only. It is not needed as a material source or for any strict witness. The nonattainment of the **entangling duration** holds under either convention.

### 6. Certified special functions

Both verifiers use an integer backward recurrence at positive rational arguments $z=p/q\le2000$. The following check of that recurrence removes any reliance on an asymptotic error estimate for Bessel functions. Let $L=\lfloor3z/2\rfloor+120$, $c_{L+1}=0$, $c_L=10^{20}$ and
$$
          c_{j-1}=\lfloor 2jq c_j/p\rfloor-c_{j+1},\qquad j=L,\ldots,1 .
$$
Extend with zero above $L$ and with $c_{-j}=(-1)^j c_j$. Set $D_0=\sum c_j$ over both signs. The code checks $D_0>10^{54}$ each time. The trigonometric polynomial $P(\theta)=\sum c_j e^{ij\theta}/D_0$ equals one at zero. The sum of the absolute coefficients of $P'-iz\cos\theta\,P$ is at most $z(L+10^{20})/D_0$. Indeed each positive index through $L$ contributes at most $z/(2D_0)$ by rounding, the next contributes $z c_L/(2D_0)$, the negatives mirror these, and the zero residual is zero. Integrate with the unit-modulus integrating factor on $[-\pi,\pi]$. This proves
$$
 \|P-e^{iz\sin\theta}\|_\infty\le\pi z(L+10^{20})/D_0 <10^{-26}.
$$
Every coefficient approximates $J_j(z)$ to this error, including the zero approximations beyond $L$, by the [Bessel generating function](https://dlmf.nist.gov/10.12). Evaluation at $\pi/2$ gives the same error bound for the complex exponential.

The upper verifier uses signed integer intervals at spacing $10^{-26}$, integer square roots and exact fractions. In the lower verifier each Bessel coefficient is first enclosed by flooring its normalized ratio on a $2^{-96}$ lattice, with the next lattice point as upper bound. The lattice numerator is converted by GMP truncation toward zero with a neighboring binary64 number on either side. An interval $[-2^{-84},2^{-84}]$ covers the recurrence error. Phase sines and cosines in this verifier are computed by MPFR at 100 bits on a single rounded rational argument of modulus at most 2000, converted outward and widened by $2^{-80}$, which covers both the input rounding by Lipschitz continuity and the function rounding. Input integers to that division are exact. All remaining interval arithmetic uses adjacent outward neighbors for elementary binary64 operations and square roots. The pulse coordinates before normalization are exactly representable integers. Multiplications for the rational arguments use checked 64-bit bounds and the recurrence length uses 128-bit intermediates. See [README](README.md) for floating-point assumptions. The printed decimals in both verifiers are diagnostic. Only the interval and rational comparisons decide the tests.

### 7. A sharp global lower certificate

The program [lower.cpp](lower.cpp) checks $r=1188732291/10^9$. Let $v$ be the unit vector proportional to the integers in the array **coeff**, in modes $0,2,\ldots,80$ with all odd coordinates zero. It is the same vector used in §8. It is a reference vector for decomposing **arbitrary** inputs here. Write $D_\perp=0.58$.

**The unrestricted corner.** On $v^\perp$ the two moment bounds on squared norms improve to $1/720$ and $1/60$. Indeed the odd sector already has those bounds. A unit even vector orthogonal to $v$ has constant coordinate squared at most $1-v_0^2<0.012$ by projection. On even indices the diagonal weighted estimates of §2 give $0.012/120+1/2520<1/720$ and $0.012/24+1/120<1/60$. Parity separates the two unweighted forms. Consequently both inputs in $v^\perp$ give a norm at most
$$
                   45r^5/720+15r^3/60<D_\perp .
$$
This bounds the whole remaining corner, infinite modes included.

**Two mixed tests.** At a node and for each real unit direction $d$, decompose both spaces along $v$ and its orthogonal complement. Denote by $m$ the scalar projected entry, and by $\ell_1,\ell_2$ the two projected mixed vectors. For $H>D_\perp$ it suffices to have
$$
          \|\ell_i\|^2<(H-D_\perp)(H-|m|),\qquad i=1,2.                \tag{15}
$$
In fact the absolute form is bounded by the matrix of nonnegative block norms acting on the two pairs of component lengths. Replace both off-diagonals by their maximum. The resulting symmetric matrix has largest eigenvalue below $H$ by the two-by-two determinant test, and its negative eigenvalue, if any, has no greater modulus. This proves the claimed bound on the real operator norm.

Use a sample denominator $d_f$, mode count $N\ge81$, short cutoff $R$ and long cutoff $T$. Denote the sampled central entry through $T$ by the real two-vector $z$ (real and imaginary parts), and its error by $\epsilon$, from (14) plus $4/W_{d_f}$. For each mixed side evaluate (10) through $R$ against the first $N$ basis vectors, keeping the other side at $v$. Project out $v$ in these $N$ coordinates and call the resulting two-column Gram matrix $G_i$, i.e. the Gram matrix of the real and imaginary vectors. For every $d$ the sampled projected vector has squared norm $d^\top G_i d$. The projected finite-part error in **norm**, by duality against any unit combination on the variable side, is at most
$$
 e_i=4/W_{d_f}+\rho(R)\sqrt{(1+240/W_{d_f})\Delta_{\rm fixed}(R)}.
$$
The exact remaining tail is orthogonal to this finite part and bounded by (12) because $v$ is retained. Therefore
$$
 \|\ell_i\|^2\le(17/16)d^\top G_i d+17e_i^2+L_N^2 .
$$
For any $h>0$ use $|m|\le\epsilon+h/2+(z^\top d)^2/(2h)$. The program takes $h=\|z\|$ when safely away from zero and $1/10$ otherwise. With $k=H-D_\perp$ the two interval tests for (15) are positive definiteness of
$$
   [k(H-\epsilon-h/2)-17e_i^2-L_N^2]I_2
                -\frac{k}{2h}zz^\top-\frac{17}{16}G_i,\qquad i=1,2 .   \tag{16}
$$
Both diagonal entries and the determinant are checked strictly. These tests cover every direction in the plane at once.

**Coverage.** With $B=2^{20}$ use node indices $X=B(q-1)$ and $Y=Bs$ and choose the first applicable row.

| Minimum $\max(X,Y)$ | $d_f$ | $N$ | $R$ | $T$ |
|---:|---:|---:|---:|---:|
| 32768 | 4 | 81 | 20 | 32 |
| 4096 | 6 | 81 | 39 | 95 |
| 512 | 8 | 127 | 60 | 205 |
| 144 | 10 | 191 | 82 | 350 |
| 44 | 10 | 310 | 100 | 600 |
| 21 | 13 | 424 | 130 | 851 |
| 0 | 14 | 512 | 155 | 1000 |

Start with 16 by 8 rectangles of widths $w=1/16$ in $q$ and $4w$ in $s$. Require (16) with $H=1-36w^2$ at all four corners. This covers the full cell strictly by §3 since $20w^2+(4w)^2=36w^2$. If a test is inconclusive, halve both widths and treat all four children. An unresolved finest cell aborts the proof. The [run](lower.txt) visited 1,148 rectangles using 1,066 nodes, reached depth 16 and covered area exactly 2. Thus $F(1.188732291)<1$, establishing the strict lower endpoint by §3. Only this endpoint calculation needs the accelerated global certificate.

### 8. A strict finite witness

Use the even unit vector $v=\sum_j V_j e_{2j}/\sqrt{\sum V_j^2}$ with **V** from [witness.py](witness.py). Choose equal simultaneous programs in their respective local coordinates,
$$
 q_i(t,\mathbf x)=Q_0 a^2 v(t/a) f_b(\mathbf x),\quad
 a=1.1887322911,\quad b=10^{-12},\quad
 \xi=GQ_0^2/D^4=10^{-6}.
$$
For instance take $f_b$ proportional to $\exp[-1/(1-|\mathbf x|^2/b^2)]$ inside radius $b$ and zero outside, with unit integral. The time program is compact $C^2$ by §2. The effective duration is at most $2(a+b)=2.377464582202$. The normalized unsmeared pulses have energy one and the smeared losses are bounded by $\gamma=4\xi/15=1/3750000$. Define $p,c_0$ by $\Phi=2\gamma p$, $C=2\gamma c_0$, keeping the **unsmeared** normalization in this comparison. With $E_b=\Gamma/\gamma$ for the common smeared loss $\Gamma$, the response is $J=\sqrt{p^2+c_0^2}/E_b$.

Use step $1/14$ and cutoff 1000. Since $2\pi\cdot14-2a>84$ and $84^2-1>7000$, a common bound for response and energy image errors is $(12/5)40(2a^6/158)/7000^3<10^{-11}$. The sampled residual energy is below $0.001228$ and (14) costs less than $1.843\cdot10^{-11}$. The real spatial form factor $S$ obeys $|S|\le1$ and $1-S^2\le b^2 z^2$ by the cosine bound. The entire smearing error is at most
$$
             b^2(45a^3/43+15a\cdot0.29)<8b^2 ,
$$
by (8). Arithmetic intervals are propagated separately. The [output](witness.json) gives outward comparisons $p>0.94520730473$, $c_0>0.32647075132$ and using the unrounded lower endpoints $p_-,c_-$ gives $p_-^2+c_-^2>1+10^{-10}$. For the actual finite pulse the exact rational check uses $p_+$ as well. The margin in (6) is at least
$$
       2\gamma^2\big[p_-^2+c_-^2-(1-\gamma^2)^{-2}\big]
                         -(2\gamma p_+)^4/24>10^{-23}.
$$
Here $\cosh C\ge1+C^2/2$, $\cos\Phi\le1-\Phi^2/2+\Phi^4/24$ and $\sinh\gamma\le\gamma/(1-\gamma^2)$. This witnesses an entangled $|++\rangle$ output at finite amplitude. Since the infimum cannot itself entangle, the upper endpoint of (2) is strict.

The older bound $t\le2.378$ with both local return moduli at least $0.999996$ concerns a different pulse and remains separate. No such tolerance is inferred for the witness here. See [RELATED](RELATED.md) for the scope of comparison and the [reproduction guide](README.md) for the numerical checks.
