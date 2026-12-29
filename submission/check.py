"""PC-2474 local reproducibility checks. Python >= 3.10, standard library.
Run without optimization. JSON fractions are exact, decimals are diagnostic.
"""
from fractions import Fraction as F
from math import comb, factorial, sqrt, cos, sin, pi, fsum
from cmath import exp
import json


def axial_expansion():
    # Apply (d_D^2 - u^2)^2 to exp(uD)/D. Keys are powers of u and 1/D.
    p = {(0, 1): 1}
    for _ in range(2):
        r = {}
        for (i, j), c in p.items():
            for a, b, d in [(i+1, j+1, -2*j), (i, j+2, j*(j+1))]:
                r[a, b] = r.get((a, b), 0) + c*d
        p = r
    assert p == {(0, 5): 24, (1, 4): -24, (2, 3): 8}
    coeff = [sum(F(c, factorial(n-i)) for (i, _), c in p.items() if n >= i)
             for n in range(10)]
    assert coeff[:6] == [24, 0, -4, 0, 1, F(8, 15)]
    return dict(exp_uD_removed=sorted([i, j, c] for (i, j), c in p.items()),
                taylor_uD=coeff)


def off_shell():
    # Test the polarized identity on a basis of all 6 independent components.
    # x = (rho, jx, jy, Sxx, Syy, Sxy), k points along z.
    def tensor(x, v):
        r, a, b, c, d, e = x
        return [[r,a,b,v*r], [a,c,e,v*a], [b,e,d,v*b],
                [v*r,v*a,v*b,v*v*r]]
    def tr(t):
        return sum(eta[i]*t[i][i] for i in range(4))
    eta = [-1, 1, 1, 1]
    count = 0
    for v in [F(-5, 2), F(-1), F(0), F(2, 3), F(1), F(8, 5)]:
        for i in range(6):
            for j in range(6):
                x,y = [[F(int(n == m)) for n in range(6)] for m in (i,j)]
                t,u = tensor(x,v),tensor(y,v)
                cov = sum(eta[a]*eta[b]*t[a][b]*u[a][b] for a in range(4)
                          for b in range(4)) - tr(t)*tr(u)/2
                tt = (x[3]-x[4])*(y[3]-y[4])/2 + 2*x[5]*y[5]
                h = 1-v*v
                con = (h*x[0]*y[0]/2 - 2*(x[1]*y[1]+x[2]*y[2]) +
                       (x[0]*(y[3]+y[4])+y[0]*(x[3]+x[4]))/2)
                assert cov == tt+h*con
                count += 1
    return dict(polarized_pairs=count, max_residual=0)


def hold(D, a, b):
    return sum(F(1, D+i*a+j*b) for i in (-1, 1) for j in (-1, 1))


def rate(D, a=1, b=2):
    return hold(D,a,a)+hold(D,b,b)-2*hold(D,a,b)


def gate():
    # Integer lengths in L, times in L/c, beta = Gm^2/(hbar c).
    a0, a1, b, D, tau, T = 1, 2, F(1,4), 20, 1000, 100000
    dm, dp, area = D-2*a1, D+2*a1, a1*a1-a0*a0
    h = rate(D)
    beta = F(157,50)/(T*h)
    # Quintic switch s'=30x^2(1-x)^2, |s''|<=15, |s'''|<=60.
    v, acc, jerk = F(15,8*tau), F(15,tau**2), F(60,tau**3)
    p, q = 1-v, 1+v
    h0, h1, h2 = a1*v, v*v+a1*acc, 3*v*acc+a1*jerk
    b1 = h1/p**2+h0*acc/p**3
    b2 = h2/p**3+(3*h1*acc+h0*jerk)/p**4+3*h0*acc**2/p**5
    noise = F(32,15)*beta*tau*q*b1*b2
    err2 = 32*beta*v*a1*area/dm**3
    low = beta*h*(T-2*b-3*dp)-err2
    high = beta*h*(T+2*tau+2*b+2*dp)+err2
    # pi in (3.14, 22/7). Two product apparatus overlaps of modulus >= 9/10.
    eps = max(F(22,7)-low, high-F(157,50))
    witness = 2*F(9,10)*(1-noise)*(1-eps**2/8)
    assert 0 < eps < F(7,100) and noise < F(1,10**6) and witness > F(179,100)
    # Printed finite-cycle certificate, §4.4. All comparisons are rational.
    assert beta == F(808282629, 1851687500) and beta*h*T == F(157, 50)
    assert T > 2*b + dp and v <= F("0.001875")
    assert F("3.13768") < low < high < F("3.20437")
    assert 0 <= noise < F("6.517e-9") and witness > F("1.799")
    exact = dict(D=D, a0=a0, a1=a1, radius=b, ramp=tau, hold=T, beta=beta,
                 static_rate_over_beta=h, v_bound=v, B1=b1, B2=b2,
                 phase_lower=low, phase_upper=high, phase_error_from_pi=eps,
                 gamma_upper=noise, witness_lower=witness)
    return dict(exact=exact, decimal={k:float(v) for k,v in exact.items()},
                qian_scaled={str(d):rate(d)*d**5/9 for d in (20,100,1000)})


def fast_gate():
    # Bound for all pulses of effective geometric-mean duration <= 2D.
    pl = F(157,50)
    universal = 90*(32/((2*pl)*(3*pl/2)**4) + F(8,3)/(2*pl)**3)
    assert universal < F(191,100)
    # P(t)=(1-(t/H)^2)^3, |t|<=H, aligned centers D=1.
    H, b, strength = F(31,25), F(1,100000), F(1,1000)
    x = 1/H
    total = F(0)
    # Expand integral of P(Hu) P(H(u-x)) over x-1 <= u <= 1.
    # Combine C - x C' + x^2 C''/3. Boundary contributions vanish.
    for j in range(4):
        for k in range(4):
            for n in range(2*k+1):
                m, r = 2*j+n+1, 2*k-n
                a = (-1)**(j+k)*comb(3,j)*comb(3,k)*comb(2*k,n)
                total += F(a,m)*(-x)**r*(1-r+F(r*(r-1),3))*(1-(x-1)**m)
    point = 24*H*strength*total
    blur = 96*b*strength*(1+6/H+10/H**2)
    lo, hi = point-blur, point+blur
    gamma = 4*384*strength/(15*pl*H**4)
    gap = lo/2-hi**3/48-gamma/(1-gamma**2)
    assert 2*(H+b)<F(5,2) and 0<lo<hi<1 and 0<gamma<1 and gap>0
    # Equation (12a) at t=2 and the distinct compact pulse in §3A.
    assert universal < F("1.901")
    assert 2*(H+b) == F("2.48002")
    assert F("0.028499") < lo < hi < F("0.028524")
    assert gamma < F("0.013794") and gap > F("0.000452")
    exact = dict(two_crossing_bound=universal, H=H, radius=b, strength=strength,
                 duration_upper=2*(H+b), point_phase=point, blur=blur,
                 phase_lower=lo, phase_upper=hi, gamma_upper=gamma,
                 sine_minus_sinh_lower=gap)
    return dict(exact=exact, decimal={k:float(v) for k,v in exact.items()})


def spline(n, t, j=0):
    """Derivative j of the n-fold centered unit box convolution, exactly."""
    x = F(t)+F(n,2)
    if x <= 0 or x >= n:
        return F(0)
    k = n-1-j
    return sum((-1)**i * comb(n,i)*(x-i)**k for i in range(int(x)+1))/factorial(k)


def time_signal(s, D=7):
    return F(24, D**5)*(spline(24,s-D)+D*spline(24,s-D,1)
                         +F(D**2,3)*spline(24,s-D,2))


def condition():
    # Effective pulse density p12(t/H)/H. Derivatives of p48 give all norms.
    D = 7
    ans = []
    for H in (1,2,4,8,16,32,64):
        z = F(D,H)
        r2 = spline(48,0) - z*z*spline(48,0,2)/3 + z**4*spline(48,0,4)/9
        cross = sum(c*z**j*spline(48,-2*z,j)
                    for j,c in enumerate([1,2,F(5,3),F(2,3),F(1,9)]))
        j2 = 2*(r2-cross)
        assert j2 > 0 and r2 > 0
        ratio = r2/j2
        ans.append(dict(H=H, squared_ratio=ratio, ratio=sqrt(ratio),
                        normalized=sqrt(ratio)/H**5))
    assert 31 < ans[-1]['ratio']/ans[-2]['ratio'] < 33
    return ans


def kernel(w,d):
    z = w*d
    return 24*exp(1j*z)*(1-1j*z-z*z/3)/d**5


def counterexample():
    # Two equal radial profiles on the same axis. Transfer functions only.
    w, d, e = 0.8, 5, 6
    a, b = kernel(w,d), kernel(w,e)
    x, y = 2j*b.imag, -2j*a.imag
    jump = (a-a.conjugate())*x+(b-b.conjugate())*y
    directed = a*x+b*y
    assert abs(jump) < 1e-14 and abs(directed) > 1e-6
    return dict(w=w, distances=[d,e], abs_jump=abs(jump),
                directed=[directed.real,directed.imag],
                leading_iw5=F(16,15)*24*(F(1,d**5)-F(1,e**5)))


def positive_rule(n=96):
    # Positive Gauss-Legendre roots. Combine the two hemispheres.
    for i in range(1,n//2+1):
        x = cos(pi*(i-0.25)/(n+0.5))
        for _ in range(10):
            a,b = 1.,x
            for j in range(2,n+1):
                a,b = b,((2*j-1)*x*b-(j-1)*a)/j
            deriv = n*(a-x*b)/(1-x*x)
            if abs(b/deriv) < 2e-16:
                break
            x -= b/deriv
        yield x,2/((1-x*x)*deriv**2)


def oblique(w, D, u, c):
    # Axial derivatives of the radial outgoing kernel at D*n + u*e_x.
    r = sqrt(D*D+2*D*u*c+u*u)
    t = ((D*c+u)/r)**2
    f = [exp(1j*w*r)*sum(comb(j,k)*(1j*w)**(j-k)*(-1)**k*factorial(k)/r**(k+1)
                         for k in range(j+1)) for j in range(5)]
    d2 = t*f[2]+(1-t)*f[1]/r
    d4 = (t*t*f[4]+6*t*(1-t)*f[3]/r+
          3*(1-t)*(1-5*t)*(f[2]/r**2-f[1]/r**3))
    return d4+2*w*w*d2+w**4*f[0]


def angular_test():
    # Project the two directed responses at unequal displacements.
    D,u = 4.,0.6
    rows = []
    for w in [1.3,2.1]:
        z = w*D
        assert abs(oblique(w,D,u,1)-kernel(w,D+u)) < 1e-12
        h = [-1j*exp(1j*z)/z, -exp(1j*z)*(1+1j/z)/z]
        for j in range(1,7):
            h.append((2*j+1)*h[-1]/z-h[-2])
        moments = [0j]*8
        for x,v in positive_rule():
            for c in [x,-x]:
                value = v*oblique(w,D,u,c)
                a,b = 1.,c
                for j in range(8):
                    moments[j] += a*value
                    a,b = b,((2*j+3)*c*b-(j+1)*a)/(j+2)
        for j,r in enumerate(moments):
            jump = r-r.conjugate()
            err = abs(jump-2*h[j].real/h[j]*r)
            assert err < 1e-11 and abs(r)>1e-8
            rows.append(dict(w=w, ell=j, projected=[r.real,r.imag], residual=err))
    return dict(D=D,u=u, rows=rows)


def pulse_check():
    # Independent quadrature for the limiting unsmeared pulse in Theorem 3.
    # x=H*w, p_hat(w)=H*96*j3(x)/x**3. Use a series near the origin.
    def transform(x):
        if x < 1:
            val = term = 96/105
            for i in range(1,14):
                term *= -x*x/(2*i*(2*i+7))
                val += term
            return val
        a,b = sin(x)/x,sin(x)/x**2-cos(x)/x
        for i in [1,2]:
            a,b = b,(2*i+1)*b/x-a
        return 96*b/x**3
    H = 1.24
    rows = []
    for cutoff,dx in [(160,0.02),(400,0.01)]:
        n = round(cutoff/dx)
        data = [(j*dx,transform(j*dx)**2*(0.5 if j in (0,n) else 1))
                for j in range(n+1)]
        m5 = dx*fsum(x**5*p for x,p in data)
        angle = dx*0.001*H/pi*fsum(kernel(x/H,1).real*p for x,p in data)
        target = fast_gate()["decimal"]["point_phase"]
        assert abs(m5-384)<0.1 and abs(angle-target)<1e-8
        rows.append(dict(cutoff=cutoff, dx=dx, moment=m5, point_phase=angle))
    return rows


def scan(N, dw):
    # Synthetic cross log-visibility from the continuum on-shell spectrum.
    # No phase data enter the Chebyshev transform.
    L, D = 19, 7
    angles = [(j+0.5)*pi/N for j in range(N)]
    nodes = [L*cos(t) for t in angles]
    quad = [(x, 2*w*(1-x*x)**2) for x,w in positive_rule()]
    assert abs(sum(v for _,v in quad)-16/15) < 1e-13
    spec = []
    for j in range(1, round(12/dw)+1):
        w = j*dw
        angular = fsum(v*cos(w*D*x) for x,v in quad)
        weight = (dw/pi)*w**5*angular*(sin(w/2)/(w/2))**24
        spec.append((w,weight))
    data = [fsum(v*cos(w*t) for w,v in spec) for t in nodes]
    # H J = -M on [-L,L]. H[sqrt(1-x^2) U_{n-1}]=T_n there.
    coeff = [-2*fsum(v*cos(n*t) for t,v in zip(angles,data))/N
             for n in range(1,N)]
    jump = [fsum(b*sin(n*t) for n,b in enumerate(coeff,1)) for t in angles]
    # Half-integer Fourier basis on [-L,L], avoiding the DC null.
    modes = []
    for n in range(round(8*L/pi)):
        w = (n+0.5)*pi/L
        jhat = (L*pi/N)*sum(sin(t)*v*exp(1j*w*s) for t,v,s in zip(angles,jump,nodes))
        k = kernel(w,D)
        modes.append((w,jhat*k/(2j*k.imag)))
    rows = []
    for s in range(-L+1,L):
        recovered = fsum((r*exp(-1j*w*s)).real for w,r in modes)/L
        direct = time_signal(s)
        rows.append(dict(s=s, direct=direct, recovered=recovered,
                         error=abs(recovered-float(direct))))
    err = max(x["error"] for x in rows)
    peak = max(abs(float(x["direct"])) for x in rows)
    assert err/peak < 1e-4
    return dict(N=N, dw=dw, cutoff=12, modes=len(modes), peak=peak,
                max_abs_error=err, relative_to_peak=err/peak, samples=rows,
                log_ratio_at_cosine_nodes=data)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    result = dict(axial=axial_expansion(), polarization=off_shell(), gate=gate(),
                  duration=fast_gate(), conditioning=condition(), cancellation=counterexample(),
                  angular=angular_test(), pulse=pulse_check(),
                  scans=[scan(256,0.02),scan(384,0.01)])
    print(json.dumps(result, indent=2, default=str, allow_nan=False))
