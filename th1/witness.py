"""Finite witness. Standard Python integers and Fractions, no floating point tests."""
from math import isqrt
from fractions import Fraction as Q
import json

if not __debug__:
    raise RuntimeError("Enable assertions")
S = 10**26


class I:
    # Outward intervals in units of S**(-1)
    def __init__(self, lo, hi=None):
        self.lo, self.hi = lo, lo if hi is None else hi
        assert type(lo) == type(self.hi) == int and self.lo <= self.hi

    def __add__(self, y):
        return I(self.lo+y.lo, self.hi+y.hi)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __mul__(self, y):
        vals = [i*j for i in (self.lo, self.hi) for j in (y.lo, y.hi)]
        return I(min(vals)//S, -(-max(vals)//S))

    def scale(self, a, b=1):
        assert b > 0
        if a < 0:
            return (-self).scale(-a, b)
        return I(self.lo*a//b, -(-self.hi*a//b))

    def low(self):
        return Q(self.lo, S)

    def high(self):
        return Q(self.hi, S)


def root(a, b=1):
    y = isqrt(S*S*a//b)
    return I(y, y+1)


def miller(p, q):
    # x=p/q. Integer recurrence. The normalization and a small residual
    # certify the Fourier polynomial, independently of Miller convergence.
    assert 0 < p <= 2000*q
    L = (3*p)//(2*q)+120
    c = [0]*(L+2)
    c[L] = 10**20
    for j in range(L, 0, -1):
        c[j-1] = (2*j*q*c[j])//p - c[j+1]
    d = c[0] + 2*sum(c[2::2])
    assert d > 10**54
    # Twice the one-sided sum of residuals <= x*(L+c[L])/d.
    # pi times this is < 1/S.
    assert 4*p*(L+c[L])*S < q*d
    return c, d


def val(u, d):
    return I(S*u//d-1, S*u//d+2)


def trig(k, h):
    # evaluate the normalized Laurent polynomial at phase pi/2
    c, d = miller(k, h)
    return (val(c[0]+2*(sum(c[4::4])-sum(c[2::4])), d),
            val(2*(sum(c[1::4])-sum(c[3::4])), d))


# Entries are energy coordinates, with zero odd indices.
V = [10000000000, -1066917041, 144053423, -45229501, 22398879, -11743439,
     6157003, -3117843, 1426688, -488499, -12322, 255237, -347067, 352807,
     -312570, 251363, -184668, 121691, -67452, 24208, 7585, -28626, 40312,
     -44396, 42735, -37125, 29185, -20289, 11525, -3689, -2705, 7389,
     -10311, 11584, -11443, 10197, -8189, 5758, -3218, 827, 1216]
N2 = sum(v*v for v in V)
weights = [root(2*(2*j+3), N2).scale((-1)**j*v) for j,v in enumerate(V)]


def pulse(k, h, a):
    if not k:
        return weights[0].scale(a.numerator**3, 48*a.denominator**3)
    c,d = miller(k*a.numerator, h*a.denominator)
    u = sum((w*val(c[2*j+3], d) for j,w in enumerate(weights)), I(0))
    return u.scale(h**3, k**3)


def verify():
    a = Q(23774645822, 2*10**10)
    b = Q(1,10**12)
    xi = Q(1,10**6)
    h, R = 14, 1000                 # frequency step 1/h
    re, im, energy = I(0), I(0), I(0)
    for k in range(h*R+1):
        g = pulse(k, h, a)
        gg = (g*g).scale(1, h if k else 2*h)
        energy = energy + gg.scale(k**5,h**5)
        co,si = trig(k,h) if k else (I(S),I(0))
        c0,c1 = gg.scale(15*(3*h*h-k*k), h*h),gg.scale(45*k,h)
        re = re + c0*co + c1*si
        im = im + c0*si + -(c1*co)
    # Strictly conservative common bounds. 2*pi*h - 2*a > 84.
    assert a < Q(6,5) and 2*Q(314,100)*h-2*a > 84
    l1sq = 2*a**6/158
    images = Q(12,5)*40*l1sq/7000**3
    assert images < Q(1,10**11)
    residual = 1+images-energy.low()
    assert 0 <= residual < Q(1228,10**6)
    tail = residual*(Q(45,R**5)+Q(15,R**3))
    assert tail < Q(1843,10**14)
    assert 45*a**3/43+15*a*Q(29,100) < 8
    error = images + tail + 8*b*b
    p, c, P = re.low()-error, im.low()-error, re.high()+error
    assert Q(94520730473,10**11) < p <= P < 2 and c > Q(32647075132,10**11)
    assert 2*(a+b) == Q(2377464582202,10**12)
    j2 = p*p+c*c
    gamma = 4*xi/15
    gap = 2*gamma**2*(j2 - 1/(1-gamma**2)**2) - (2*gamma*P)**4/24
    assert j2 > 1+Q(1,10**10) and gap > Q(1,10**23)
    return dict(t_max=str(2*(a+b)), half_width=str(a), radius=str(b),
                strength=str(xi), gamma_max=str(gamma), cutoff=R, step=str(Q(1,h)),
                image_bound=images, sampled_energy_tail_bound=residual,
                response_tail_bound=tail, total_error=error,
                normalized_phase_min=p, normalized_covariance_min=c,
                ratio_squared_min=j2, ppt_margin_min=gap)


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2, default=float))
