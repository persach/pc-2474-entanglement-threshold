"""Independent supplement for PC-2474, Eq. (12). Python >= 3.10, no dependencies.
All assertions use integer or rational arithmetic. Decimal columns are diagnostics.
Run with python -I threshold.py, without -O. No file input is needed.
"""
from fractions import Fraction as Q
from math import comb, factorial, lcm
import json

if not __debug__:
    raise RuntimeError("Enable assertions (no -O).")


def atan_part(d, n):
    return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(n))


# Machin identity, alternating even/odd partial sums for arctan.
lo, hi = Q(31415926, 10**7), Q(31415927, 10**7)
assert lo < 16*atan_part(5, 10) - 4*atan_part(239, 5)
assert hi > 16*atan_part(5, 11) - 4*atan_part(239, 4)


def bound():
    # Normalized moments of w=(1-x^2)^(5/2), E_j=mean(x^{2j}).
    e = [Q(1)]
    for j in range(5):
        e.append(e[-1] * Q(2*j+1, 2*j+8))
    # mean(w^2), mean((-w'')^2)
    nu0 = sum((-1)**j * comb(5, j)*e[j] for j in range(6))
    nu2 = 25 * (1-9*e[1]+24*e[2]-16*e[3])
    tests = []
    for c, integral, nu, tail, odd in [
        (158, Q(512, 693), nu0, 2520, 720),
        (43, Q(160, 63), nu2, 120, 60)]:
        mhi = integral * 16/(5*lo)
        mlo = integral * 16/(5*hi)
        varhi = nu - mlo**2
        a, b = Q(1, c)-mhi/120, Q(1, c)-Q(1, tail)
        det = a*b-varhi/(120*2520)
        assert odd > c and min(a, b, varhi, det) > 0
        assert det > (Q(137, 10**9) if c == 158 else Q(406, 10**8))
        tests.append(dict(c=c, mu_hi=mhi, variance_hi=varhi, determinant_lo=det))
    # Tangent to (sqrt(1+y+y*y)-1)/y at y=16/5.
    slope = Q(75, 2432)
    alpha, beta = (Q(7, 8)-slope*Q(11, 5))/3, slope*Q(2,81)
    t = Q(57, 25)
    r = t/2
    k = 90 * (r**5/158 + alpha*r**3/43 + beta)
    assert 0 < k < Q(1999590, 10**6) < 2
    return dict(spectral=tests, alpha=alpha, beta=beta, t=t, coefficient=k)


def witness():
    # In units D=c=hbar=1. P(x)=w(x)*(1-a*x^2).
    H, b, a, xi = Q(1188999, 10**6), Q(1, 10**6), Q(3, 20), Q(1, 1000)
    assert 2*(H+b) == Q(1189, 500)
    # m5(P)=pi^2*d from n=0,2. Integral weight normalization int w = 5pi/16.
    d = Q(5, 16)*(120*(1-a/8)**2 + 2520*a*a*(Q(3,80)-Q(1,64)))
    gamma = 4*hi*xi*d/(15*H**4)
    R, N = 52, 512
    # Rational moments p[j]=integral of x^j P(x)/pi.
    moments = [Q(5, 16)]
    for j in range(N//2+1):
        moments.append(moments[-1]*Q(2*j+1, 2*j+8))
    p = [(moments[j//2] - a*moments[j//2+1]) if j%2 == 0 else Q(0)
         for j in range(N+1)]
    assert 0 < p[0] < Q(5,16)
    # Use common denominators to keep binomial transforms integral.
    den = lcm(*(x.denominator for x in p))
    ip = [int(x*den) for x in p]
    # v[j]/den^2 integrates (x-y)^j with weights P(x)P(y)/pi^2.
    v = [sum(comb(j,k)*ip[k]*ip[j-k] for k in range(0,j+1,2))
         if j%2 == 0 else 0 for j in range(N+1)]
    # mu[n] integrates (1/H+x-y)^n with these weights.
    ss, qq = H.denominator, H.numerator
    sp = [ss**j for j in range(N+1)]
    qp = [qq**j for j in range(N+1)]
    re, im = Q(0), Q(0)
    for n in range(N+1):
        num = sum(comb(n,k)*sp[n-k]*qp[k]*v[k] for k in range(0,n+1,2))
        mu = Q(num, den**2 * qp[n])
        qn = (-1)**(n//2)*mu*Q(R**(n+1), factorial(n))
        # i^n times 1 - i*z - z^2/3.
        c0 = qn*(Q(1,n+1) - Q(R**2, 3*(n+3))/H**2)
        c1 = qn*Q(R,n+2)/H
        if n%2 == 0:
            re += c0
            im -= c1
        else:
            re += c1
            im += c0
    assert min(re, im) > 0
    # Bounds are on the COMPLEX number, hence apply to both components.
    pref = 24*hi*H*xi
    rem = Q((3*R)**(N+1), factorial(N+1))
    trunc = pref*p[0]**2*rem*(R + R**3/(9*H**2))
    spatial = pref*p[0]**2*(b/H)**2*(Q(R**3,3) + R**5/(15*H**2))
    tail = pref*d*(Q(1,R**5) + 1/(3*H**2*R**3))
    err = trunc+spatial+tail
    phi_min = 24*lo*H*xi*re-err
    phi_max = pref*re+err
    cmin = 24*lo*H*xi*im-err
    cmax = pref*im+err
    assert 0 < phi_min < phi_max < 1 and 0 < cmin < cmax < 1
    assert 0 < gamma < 1
    ppt = (phi_min**2+cmin**2)/2 - phi_max**4/24 - 2*(gamma/(1-gamma**2))**2
    assert d == Q(3649453125, 10**8)
    assert trunc < Q(621, 10**45) and spatial < Q(1072, 10**10)
    assert tail < Q(5495, 10**9)
    assert Q(2894933, 10**8) < phi_min < phi_max < Q(2896055, 10**8)
    assert Q(995070, 10**8) < cmin < cmax < Q(996192, 10**8)
    assert gamma < Q(1529750, 10**8)
    assert ppt > Q(264, 10**9)
    lost = Q(4, 10**6)
    effective = gamma + lost/(1-lost)
    assert 0 < effective < 1
    with_records = ((phi_min**2+cmin**2)/2 - phi_max**4/24
                    - 2*(effective/(1-effective**2))**2)
    assert with_records > Q(198, 10**10)
    return dict(H=H, b=b, t=2*(H+b), xi=xi, d=d, gamma_max=gamma, R=R, N=N,
                taylor_error=trunc, finite_size_error=spatial, tail=tail,
                phi_min=phi_min, phi_max=phi_max, C_min=cmin, C_max=cmax, ppt_min=ppt,
                return_min=1-lost, ppt_min_with_local_records=with_records)


if __name__ == "__main__":
    print(json.dumps(dict(obstruction=bound(), pulse=witness()), default=float, indent=2))
