"""Rational checks of the common estimates. No external dependencies."""
from fractions import Fraction as Q
from math import comb
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def atan_part(d, n):
    return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(n))


# Machin identity and alternating series
pl, pu = Q(31415926, 10**7), Q(31415927, 10**7)
assert pl < 16*atan_part(5, 10) - 4*atan_part(239, 5)
assert pu > 16*atan_part(5, 11) - 4*atan_part(239, 4)
h = [Q(1)]
for j in range(5):
    h.append(h[-1]*Q(2*j+1, 2*j+8))
nu0 = sum((-1)**j*comb(5, j)*h[j] for j in range(6))
nu2 = 25*(1-9*h[1]+24*h[2]-16*h[3])
det = []
for c, num, nu, b, goal in [(158, Q(512, 693), nu0, 2520, Q(137, 10**9)),
                             (43, Q(160, 63), nu2, 120, Q(406, 10**8))]:
    a = 1/Q(c)-num*16/(5*pl)/120
    d = 1/Q(c)-1/Q(b)
    var = nu-(num*16/(5*pu))**2
    assert min(a, d, var) > 0
    det.append(a*d-var/(120*2520))
    assert det[-1] > goal

r = Q(6,5)
u0, u1, u2 = Q(80,1000), Q(153,1000), Q(54,100)
m4 = Q(29,100)
assert u0**2*158 > 1 and u1**2*43 > 1 and 1 < 43*m4**3 and m4 < u2**2
assert Q(45,158)+Q(15,43) < 1 and 45*r**5/158+15*r**3/43 < 2
assert Q(111,1000)**2 > u0*u1 and Q(1415,1000)**2 > 2
unbalanced = 45*r**5*Q(1415,1000)*u0*Q(111,1000)/2+15*r**3*u2*u0/4
scale = 15*(r**3/43+r**2*m4**2)
s2 = 45*r**3*u1**2+15*r*u2**2
d0, d1, d00 = 2*u0+u1, u1+u2, 4*u0+3*u1+u2
x2 = 45*r**5*(2*d00*u0+2*d0**2)+15*r**3*(Q(17,4)*d00*u2+2*d1**2)
assert unbalanced < 1 and scale < Q(5,2) and s2 < 8 and x2 < 160
assert (2*r)**6*Q(2,158)*40*Q(12,5) < 240
assert r**6*Q(2,158)*40*Q(12,5) < 4 and pu**2/4 < 3
assert Q(12,1000)/120+Q(1,2520)<Q(1,720)
assert Q(12,1000)/24+Q(1,120)<Q(1,60)
t_lo = Q(2377464582,10**9)
t_hi = Q(2377464582202,10**12)
r0 = t_lo/2
corner = 45*r0**5/720+15*r0**3/60
assert corner < Q(58,100)
assert 4*2000*(3120+10**20)*10**26 < 10**54
assert Q(1,10**26) < Q(1,2**84)
assert t_hi-t_lo == Q(202,10**12)
print(json.dumps(dict(determinants_lower=det, aspect_upper=unbalanced,
                      dilation_remainder_upper=scale, delay_second_upper=s2,
                      log_aspect_second_upper=x2, both_perp_upper=corner,
                      t_lower=str(t_lo), t_upper=str(t_hi),
                      width=str(t_hi-t_lo)), indent=2, default=float))
