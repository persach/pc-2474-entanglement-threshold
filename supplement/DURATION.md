# A narrower duration bracket for the aligned axial channel

Supplement to PC-2474 · Separate duration estimates for Theorem 2 sources · 29 December 2026

This note uses the model and conventions of [§§1–3A of the manuscript](../submission/PROOF.md). It can be removed without affecting that text. The mathematical input on a weighted fractional Laplacian is classical. We give a short proof of the particular identity needed below.

## Statement

Take the vacuum, two independent registers, factorized local returns, and the two **single-center** axial differences of Theorem 2. At every instant the scalar generators are radial about their respective centers, their stress axes are parallel to the line of centers, and the enclosing balls are disjoint. The effective real profiles $U_i$ of §3 have finite fifth spectral moment and are supported in intervals of lengths $T_i$. No equality of the profiles, lengths or start times is assumed in the obstruction. Denote $t=c\sqrt{T_AT_B}/D$.

* For **$t\le 2.28$** the channel preserves separability for all separable register inputs, for every relative delay.
* There exist finite, smooth spatial profiles and a compact $C^2$ time program producing an entangled output from $|++\rangle$ at **$t\le 2.378$**. It suffices that both factorized local return moduli are at least $0.999996$.

Thus the infimum of entangling durations in this class is in $[2.28,2.378]$. The [threshold theorem](../th1/THRESHOLD.md) determines the infimum implicitly for ideal returns and freely scalable amplitudes and excludes entanglement at equality. The return tolerance above applies to the present pulse only. The support includes smearing. Neither bound is asserted for the many-center translating device of §4, for arbitrary matter or for non-vacuum noise.

## 1. Reduction to two spectral estimates

Use $c=\hbar=1$ throughout the proof. Let $m_j(u)=\int_0^\infty \omega^j|\widehat u(\omega)|^2\,d\omega$ with positive Fourier sign. Equations (2), (6), (11), (16) of the manuscript give
$$
 \Gamma_i={4G\over15\pi}m_5(U_i),\quad
 \Phi+i C={24G\over\pi D^5}\int_0^\infty e^{iz}(1-iz-z^2/3)
 \operatorname{Re}(e^{-i\omega s}\widehat U_A^*\widehat U_B)\,d\omega,
 \qquad z=\omega D .
$$
Here $\Phi$ is the mean of the two retarded phases, $C$ is the cross covariance and $s$ is the delay. In particular $C$ is **not** half of the difference of the phases at that delay. For an axial stress the contraction with the two physical polarizations is $\tfrac12\omega^4(1-\mu^2)^2|\widetilde q|^2$. The measure $d^3k/(2k(2\pi)^3)$, the factor $\kappa^2/8$ in the single-register vacuum exponent, and $\int(1-\mu^2)^2d\Omega=32\pi/15$ give the stated coefficient. The imaginary part of the transfer polynomial follows also from
$$
 \operatorname{Im}[24e^{iz}(1-iz-z^2/3)]
 ={z^5\over2}\int_{-1}^1(1-\mu^2)^2\cos(z\mu)\,d\mu .
$$

We prove for real $u$ supported on $[-1,1]$ that
$$
 158 m_0(u)\le m_5(u),\qquad 43m_2(u)\le m_5(u). \tag{S1}
$$
Sharper constants are possible. The point of this particular pair is that the proof uses only a constant mode and a bound on its orthogonal complement.

## 2. A weighted polynomial computation

Let $w=(1-x^2)_+^{5/2}$ and let $p_n$ be the degree $n$ real orthonormal polynomials in $L^2([-1,1],w\,dx)$, with positive leading coefficients. Use the energy inner product with Fourier multiplier $|\omega|^5$ and measure $d\omega/(2\pi)$ on the whole line. Its squared norm is $E(u)=m_5(u)/\pi$ for real $u$. On functions supported in $[-1,1]$ this norm is equivalent to the $H^{5/2}(\mathbb R)$ norm. Indeed $|\widehat u|\le\sqrt 2\|u\|_2$ bounds the contribution from $|\omega|<\epsilon$ to $\|u\|_2^2$ by $2\epsilon\|u\|_2^2/\pi$. On the rest use $\epsilon^{-5}E(u)$. Take $\epsilon=1$.

The identity we need in the open interval is
$$
 |D_x|^5(w p_n)=\lambda_n p_n,\qquad
 \lambda_n=(n+1)(n+2)(n+3)(n+4)(n+5). \tag{S2}
$$
This is also the $d=1$, $\alpha=5$ case of [Dyda, Kuznetsov and Kwaśnicki, Theorem 3, Eq. (42)](https://arxiv.org/abs/1509.08529), taking both parities. The following derivation addresses the domain explicitly.

First, $wp$ has finite energy for every polynomial $p$. Its first two derivatives extend continuously by zero. The third is locally a smooth factor times the inverse square root of the distance to the endpoint. Its Fourier transform is $O(|\omega|^{-1/2})$ by splitting at distance $1/|\omega|$ and integrating by parts on the remainder. Thus $\widehat{wp}=O(|\omega|^{-7/2})$. Smooth functions with support strictly inside the interval are dense in the supported energy space. Dilate the support inward by a factor tending to one, then mollify with radius smaller than the new gap. Both operations converge in $H^{5/2}(\mathbb R)$ by Fourier continuity.

For $\mathcal H f(x)=\mathrm{pv}\int f(y)\,dy/[\pi(x-y)]$, the multiplier of $\partial_x^5\mathcal H$ is $|\omega|^5$. Inside the interval $\mathcal H[(1-y^2)_+^{1/2}](x)=x$. For example substituting $y=\cos\theta$ leaves $x$ and a multiple of $\mathrm{pv}\int_0^\pi (x-\cos\theta)^{-1}d\theta$, which vanishes by the tangent half-angle substitution. Polynomial division now shows that $\mathcal H(wp)$ is an interior polynomial of degree $n+5$ with the same leading coefficient as $p$ when $\deg p=n$. After five derivatives it has degree $n$ with multiplier $\lambda_n$ on that coefficient. The identity of this interior polynomial with the energy pairing against an interior test function extends to every supported finite-energy test by the density just proved. Consequently the polynomial map is symmetric for the weight $w$. Triangularity and symmetry give (S2).

It follows that the $w p_n$ are energy orthogonal and complete. Orthogonality to all of them would imply $\int u p_n=0$ for every $n$ and hence $u=0$ by polynomial density in ordinary $L^2$. For a finite sum $u=w\sum a_n p_n$ we have
$$
 E(u)=\sum_n\lambda_n a_n^2,\qquad
 \int_{-1}^1{u^2\over w}=\sum_n a_n^2,\qquad
 \int_{-1}^1{|u'|^2\over(1-x^2)^{3/2}}=\sum_n(n+1)(n+5)a_n^2 .
$$
For the last equality integrate by parts using $(wp)'=(1-x^2)^{3/2}[(1-x^2)p'-5xp]$. The symmetric polynomial map $p\mapsto-[(1-x^2)p'-5xp]'$ has leading multiplier $(n+1)(n+5)$. Finite sums suffice, since ordinary $L^2$ norms of $u,u'$ are continuous in energy.

Write $L_0=\int u^2$ and $L_2=\int |u'|^2$. Because the weights in the denominators are at most one, the preceding diagonal bounds give $L_0/E\le1/720$ and $L_2/E\le1/60$ on the odd subspace. On the even subspace with $a_0=0$ the two upper bounds are $1/2520$ and $1/120$. Parity separates both quadratic forms. To include $a_0$, let $Z=\int w=5\pi/16$ and take expectations under $w\,dx/Z$. For $i=0,2$ put
$$
 g_0=w,\qquad g_2=-w''=5(1-4x^2)\sqrt{1-x^2},\qquad
 \mu_i=\mathbb E g_i,\quad v_i=\mathbb E(g_i^2)-\mu_i^2 .
$$
For $u=a_0 w/\sqrt Z + u_\perp$ even, set $X=\sqrt{120}|a_0|$ and $Y=\sqrt{E(u_\perp)}$. The constant part contributes $\mu_i X^2/120$. For the mixed term, integrate once by parts for $i=2$, subtract the mean from $g_i$ since $\int u_\perp=0$, and apply weighted Cauchy–Schwarz with $\int u_\perp^2/w\le Y^2/2520$. Hence
$$
 L_i\le {\mu_i\over120}X^2+
 2\sqrt{v_i\over120\cdot2520}\,XY+{Y^2\over b_i},
 \qquad b_0=2520,\quad b_2=120.
$$
Here $\mu_0=(512/693)/Z$ and $\mu_2=(160/63)/Z$, obtained by integrating $w^2,(w')^2$. To compute the second moments use $e_j=\mathbb E x^{2j}$, $e_0=1$, $e_{j+1}/e_j=(2j+1)/(2j+8)$. Then
$$
 \mathbb E g_0^2=\sum_{j=0}^5(-1)^j{5\choose j}e_j,\qquad
 \mathbb E g_2^2=25(1-9e_1+24e_2-16e_3).
$$
For $(i,c_i)=(0,158),(2,43)$ both diagonal differences are positive and
$$
 (1/c_i-\mu_i/120)(1/c_i-1/b_i)-{v_i\over120\cdot2520}
 >\begin{cases}1.37\cdot10^{-7}&i=0,\\4.06\cdot10^{-6}&i=2.\end{cases}
$$
Thus $L_i\le (X^2+Y^2)/c_i$ and Plancherel proves (S1). All numerical comparisons in this note can be checked with rational operations in [threshold.py](threshold.py).

## 3. From the moments to the lower bound

For $y=z^2/3$ let $f(y)=(\sqrt{1+y+y^2}-1)/y$ with the continuous value at zero. This is the average, over $0\le r\le1$, of the first derivative of $g(u)=\sqrt{1+u+u^2}$ at $u=ry$. As $g''=3/(4g^3)$ is positive and decreasing, $f$ is increasing and concave on $[0,\infty)$. Its tangent at $16/5$ has value $7/8$ and slope $h=75/2432$. Also $z^2/3\le1+2z^3/27$ for $z\ge0$, by $(z-3)^2(2z+3)\ge0$. Consequently
$$
 |1-iz-z^2/3|\le 1+A z^2+B z^5,\qquad
 A={7/8-11h/5\over3},\qquad B={2h\over81}.
$$
For each interval of half-length $H_i=T_i/2$, translation and scaling in (S1) give $m_j(U_i)\le H_i^{5-j}m_5(U_i)/c_j$ for $j=0,2$. Apply Cauchy–Schwarz separately to powers $0,2,5$ in the spectral formula. With $r=\sqrt{H_AH_B}/D=t/2$ this gives
$$
 \sqrt{\Phi^2+C^2}\le90\sqrt{\Gamma_A\Gamma_B}
 (r^5/158+A r^3/43+B). \tag{S3}
$$
At $r=57/50$ the coefficient is less than $1.999590$, hence less than 2 throughout the claimed region. Zero pulses are included without division. The two-qubit criterion (12b) gives separability because
$$
 \cosh C-\cos\Phi\le\cosh\sqrt{C^2+\Phi^2}-1
 \le 2\sinh^2\sqrt{\Gamma_A\Gamma_B}\le 2\sinh\Gamma_A\sinh\Gamma_B.
$$
The final step is Cauchy–Schwarz on the positive series. As in §3A, every pure product input amounts to local diagonal filtering of the output for $|++\rangle$ because the channel acts entrywise. Convexity and local dephasing cover separable inputs and imperfect, factorized returns.

## 4. A pulse using the cross covariance

Measure length in units $D$ and time in $D/c$. With $\xi=GQ_0^2/D^4=10^{-3}$ in natural units, take simultaneous identical $q_i=Q_0 P(t_{\rm lab}/H) f_b(\mathbf x)$, with
$$
 P(x)=w(x)(1-a x^2),\quad a=3/20,\quad H=1188999/10^6,\quad b=10^{-6}.
$$
Here $f_b$ is any smooth nonnegative unit radial density supported in the ball of radius $b$. Each effective duration is at most $2(H+b)=2.378$. The pulse and its first two derivatives vanish at the endpoints. The positive baseline construction of §3 applies since these derivatives are bounded. The radius and the baseline mass can be kept at fixed dimensionless profile and fixed mass respectively as the physical distance increases, allowing weak potentials. These are prescribed controls.

Write $F(\nu)=\widehat P(\nu)/\pi$ and let $S$ be the spatial form factor. By (S2) only the constant polynomial and $x^2-1/8$ contribute, giving
$$
 m_5(P)=\pi^2 d,\qquad
 d={5\over16}\left[120(1-a/8)^2+2520a^2(3/80-1/64)\right]
 =36.49453125 .
$$
In particular $\Gamma\le4\pi\xi d/(15H^4)<0.01529750$ since $|S|\le1$. With $\nu=H\omega$, $z=\nu/H$, the complex response is
$$
 \Phi+i C=24\pi H\xi\int_0^\infty (1-iz-z^2/3)e^{iz}F(\nu)^2 |S(z)|^2\,d\nu .
$$
The square is real because $P$ is even. To certify this integral take $R=52$ and $N=512$. First put $|S|^2=1$ on $[0,R]$ and replace $e^{iz}F^2$ by
$$
 \sum_{n=0}^N{(i\nu)^n\over n!} M_n,\qquad
 M_n=\iint (1/H+x-y)^n P(x)P(y)\,dx\,dy/\pi^2 .
$$
Each moment is a rational binomial sum from $p_j=\int x^j P(x)\,dx/\pi$. Odd $p_j$ vanish and $p_{2j}=5(e_j-a e_{j+1})/16$. Multiply by the quadratic and integrate every monomial exactly. For clarity, before the common prefactor the term is
$$
 {i^n M_n R^{n+1}\over n!}
 \left({1\over n+1}-{iR\over H(n+2)}-{R^2\over3H^2(n+3)}\right).
$$

The following absolute errors are given **before** multiplication by $24\pi H\xi$.

1. The Taylor remainder is at most $p_0^2 (3R)^{N+1}(R+R^3/(9H^2))/(N+1)!$. Indeed $|1/H+x-y|\le3$ and the real-argument exponential has derivatives of modulus one.
2. The finite size correction is at most $p_0^2(b/H)^2[R^3/3+R^5/(15H^2)]$. For the radial density $S$ is real with $|S|\le1$ and $1-S^2\le2(1-S)\le b^2 z^2$ by the cosine bound. Also $|F|\le p_0$.
3. The entire tail with smearing is at most $d[R^{-5}+1/(3H^2R^3)]$ since $\int_0^\infty\nu^5 F^2\,d\nu=d$ and $|1-iz-z^2/3|\le1+z^2/3$.

With the prefactor restored these three errors are below $6.21\cdot10^{-43}$, $1.072\cdot10^{-7}$ and $5.495\cdot10^{-6}$ respectively. Rational evaluation gives
$$
 0.02894933<\Phi<0.02896055,\qquad
 0.00995070<C<0.00996192 .
$$
Using the computed rational bounds (subscripts $-,+$) and $\sinh y\le y/(1-y^2)$ for $0\le y<1$ gives
$$
 \cosh C-\cos\Phi-2\sinh^2\Gamma
 \ \ge\ {C_-^2+\Phi_-^2\over2}-{\Phi_+^4\over24}
       -2\left({\Gamma_+\over 1-\Gamma_+^2}\right)^2
 \ > 2.64\cdot10^{-7}.
$$
This certifies entanglement by (12b). The covariance term is essential for this certificate. The inequality is a margin in the partial transpose criterion, not the numerical value of a negativity or of the Pauli witness in §4.

For imperfect factorized local returns, absorb their phases into local rotations. Equation (3) then replaces each $\Gamma_i$ by $\Gamma_i-\log\eta_i$, with $C$ and $\Phi$ unchanged. If $\eta_i\ge1-\delta$, $\delta=4\cdot10^{-6}$, an upper bound for both exponents is $\Gamma_++\delta/(1-\delta)$. The same rational lower estimate with this replacement still exceeds $1.98\cdot10^{-8}$. This is a sufficient return tolerance, not a sharp one. In particular it uses a much stronger return assumption than the separate long-duration example in §4.

## 5. A variational characterization for scalable amplitudes

For any fixed pair of admissible programs with nonzero self losses and perfect returns, consider all common rescalings $q_i\mapsto\sqrt{\lambda}\,q_i$, $\lambda>0$, allowing arbitrarily small amplitudes. Somewhere on this ray a product input can be entangled **if and only if**
$$
 \Phi^2+C^2>4\Gamma_A\Gamma_B .
$$
Necessity follows from the separability bound in §3. For sufficiency, all four quantities scale by $\lambda$. The left side of (12b) minus its right side equals $\lambda^2[(\Phi^2+C^2)/2-2\Gamma_A\Gamma_B]+O(\lambda^4)$ as $\lambda\downarrow0$. Thus $|++\rangle$ suffices for all sufficiently small positive amplitudes. Scaling preserves conservation and support. This characterization concerns a variable coupling amplitude with ideal returns. At a given fixed amplitude (12b) is still required. The [threshold theorem](../th1/THRESHOLD.md) uses this criterion to optimize $\sqrt{\Phi^2+C^2}/(2\sqrt{\Gamma_A\Gamma_B})$ over admissible profiles and delays at fixed duration bound and locate where its supremum first exceeds one.

## Reproduction and scope of the calculation

Run `python3 -I -B threshold.py` in this directory using Python 3.10 or later with assertions active. The proof uses the displayed rational constants and the elementary Machin enclosure $3.1415926<\pi<3.1415927$. [threshold.json](threshold.json) records decimal diagnostics from the run. The code checks the finite inequalities. It relies on the analytic reduction and on the channel formulas in the manuscript. This note claims no priority for the polynomial identity, the two-qubit criterion or the earlier physical model.
