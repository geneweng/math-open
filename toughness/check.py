"""Check the numerical substitutions in main.tex with exact rational arithmetic.

Run with python3 toughness/check.py. This checks constants, not graph lemmas.
"""
from fractions import Fraction as Q
from math import ceil

if not __debug__:
    raise RuntimeError("Run without -O so that assertions are evaluated.")


def q(decimal):
    """Use the displayed decimal, with no binary floating-point operations."""
    return Q(str(decimal))


f = 2 * 10**33
f0 = 10**9
k = 350 * 10**6
b = 68 * 10**10
gamma = Q(b, f)
b1 = 31 * 10**10
D1 = 2 * 10**24
leaves = 10**38
u = 19500 * leaves
v = 8 * 10**42
T = 3 * 10**45
rho = 196 * 10**42
d = 2 * 10**27
eps = q(.0001)
q_marks = 10**26
K = 10*k
K0 = 10**7
tau = 10**18


def row(name, toughness, degree_bound, p, output, need, expansion, p_max, e_max, K=10**7):
    """Check both requirements of CFS Lemma 4.7 and both rounded table entries."""
    s = ceil(q(4.1) * output)
    g = ceil(q(1.075) * max(1000 * K**3, need, 200 * s * (s + 1)) / p)
    paths = Q(25, 6) * s * (2 + degree_bound + 3 / p)
    expand = q(1.04) * g
    assert Q(1, 4 * K) <= p <= q(.19)
    assert paths <= p_max <= toughness and expand <= e_max <= expansion
    print(f"{name:8s} P = {float(paths):.12g}   E = {float(expand):.12g}")
    return expand


# Table of selections. K is local to the R+ construction.
p = q(.074)
first = row("S0", T, 10**14, p, tau, rho, T, q(1.71e33), q(2.962e45))
p1, p2 = Q(14, 10*k), Q(1, 4*K)
row("R+", v, 10**38, p1, 2000, q(14.01)*f, v, q(3.42e42), q(7.832e42), K)
row("R", 2000, 7, q(.14), 2, q_marks, q(14.01)*f, 1142, q(7.986e26))
row("S0'", tau, 200*f0, q(.16), 50000, 1, rho, q(1.71e17), q(6.988e24))
assert first == q(1.04) * ceil(q(1.075) * rho / p)
assert q(.95)*p > q(.064)
assert q(1.05)*p + Q(2, 10**5) + Q(2, f0) < q(.078)
assert 2*f0 + 1 < q(.064)*2*T
assert f0 + 2*f + b < 4*f and v > 10*f and v > 8*k*(2*f0 + 1)
assert u < v and 10000*T == 3*10**49

# Patch extraction, switch pruning, and propagation along descending lists.
pt = q(2e-10)
assert (10**11+2)*b < D1 and 10**24+2*b < D1
assert pt*f == 4*10**23 and 2*pt*f+1 < 10**24
assert pt + Q(1, 10**11) == q(1.05)*pt
assert q(.99)*b/2 > q(1.05)*b1
assert q(.2)*q(.236)*b1 > 10**10
assert 2*q(2.27e20) + Q(90*f0, 40-2) <= q(4.55e20)
blocked = q(.934)*q(.331)*D1*(1+1/q(.6))*q(4.55e20)/(q(.236)*b1)
assert blocked < q(1.03e34) < leaves
a, ap = q(.13)*b1/f, q(.02)*gamma
assert a*f/4 > 10**10 and a > ap
assert 20/(a*q(.13)) <= 1000/ap
assert 1+ceil(1/ap) < 10**24 and 1000/ap < 2*10**27
assert q(2.28)*q(2.27)*2 < 100 and 69+36+Q(3*120, 99) <= 120-2

# Both parities are bounded using the larger module threshold.
assert (1-2*gamma)/(2*b+1) >= Q(1,4*b)
assert 3*u + 2**36 + 1 <= q(.998)*q(3.01)*u
assert q(3.01)*u < q(2.01)*v
assert 2*v + 2**36 + 4*b < q(.998)*q(2.01)*v
assert q(14.01)*f > 7*(2*f + 4*b)
assert rho > 12*(q(2.01)*v + b) + 2
star_p = Q(1, 6*leaves)
assert star_p*u == 3250 and star_p*q(.96)*u == 3120
assert 8*28*leaves <= u and 1/star_p > 24000
assert 48*(Q(4+40000*f+102*leaves, u)+Q(1, 65)) < q(.992)

# Independent edge thinning and row two. The base 2 is a lower bound for e.
assert eps**2*d/3 > 1002 and q(.1)**2*gamma*d/3 > 2000
assert 4*f < 2**999 and 4 < 2**10 and 2*f < 2**990
nu2 = Q(10, K**3)
r0 = 1000*K**3
assert (1+eps)*d < r0 < f and nu2*r0 == 10**4
assert p1 >= p2 and p1 < Q(1, 20000) and p2**2/8 >= 2*nu2
assert 3+ceil(3/p1) <= 3+12*K
assert Q(f0, 12000) >= 2*nu2*r0 and Q(1, 60000) > 2*nu2
assert p2*(1-eps)*d/1200 > 2*nu2*r0+1
assert 6*f < 2**2500
assert 3999*4*f + 10000*f + 50*k*(1+eps)*d < 10**38
assert 2*Q(1,2000)+Q(2,2000) == q(.002) < Q(1,400)
assert Q(4,10000) < q(.0005)
assert q(1.05)*(p1+p2)*(1+eps)*d + 2*ceil((1+eps)*d/(50*k)) <= q(1.549)*d/k
assert q(.95)*p1*v > 2001 and q(.95)*p1*f > Q(f,8*k)
assert f <= Q(f,8*k)**4

# Seven-sets for the remainder of the cores. The two rounds use different blocks.
nu = q(.00004)
p3 = q(.14)
assert 7*p3 <= 1 and 7-1-2-2 == 2
assert q(.95)**2*p3*p1*(1-eps) > q(.08)/k
rmin = q(.95)*p1*(1-eps)*d
assert rmin > 10**7 and (1+eps)*d <= rmin**4
assert (p3/1200-2*nu)*10**7 > 1
assert 7*(10**28 + q(2.7)**100) < q(2.7)**200
assert Q(2*280,9) > 60 and 7*2000/q(2.7)**30 < nu/8
assert 3+ceil(3/p3) <= 25
assert Q(2,7)**2 >= Q(1,21) and Q(1,14*21*2) > q(.001)
assert Q(1,2352) > 2*nu and 7 < 2**100
c = 2*K**8
zeta = q(.00001)
assert (nu/2-zeta)*K0**4 > 100
assert Q(K0**5,400) >= max(4, 16*24000*8/zeta, 8*K0**4)
assert 4*400/q(.001) <= 10**5*K0**2
assert 13*(4*25 + K0**5*(c+1)*25 + 10**5*K0**2*(c+1)*(1+4*25)) <= K0**8*(c+1) <= k**17
assert q(.98)*q(.95)*q(1.075) > 1

# Six-sets for vertices outside all modules.
assert q(.16)*6 <= 1
assert 1 + 99*(2*f0) + 5 <= 200*f0
assert q(.95)*q(.16) - Q(2, 10**7) > q(.151)
assert q(1.05)*q(.16) + q(.02) + Q(4, 10**7) < q(.19)
assert q(.81)*q(.064) > q(.035)
# At r = 10^7, nu*r/4 = 100. The upper ratios decrease thereafter.
assert (q(.16)/1200 - 2*q(.00004))*10**7 > 1
assert 6*(2*10**28 + Q(27, 10)**100) < Q(27, 10)**200
assert q(.00004)*10**7/4 > 4

# Color probabilities and degree bounds.
common = sum(map(q, [.304, .135, .03, .008, .172, .011, .002]))
assert common + q(.329) == q(.991)
assert common + 4*q(.041) + q(.102) + q(.05625) == q(.98425)
assert q(.995)*q(.98)*q(.03) > q(.02)
assert q(.995)**2*q(.135) > q(.13)
assert q(.995)**2*q(.329) > q(.236) and q(1.005)*q(.329) < q(.331)
assert q(1.005)*q(.304) < q(.934)*q(.995)*q(.329)
assert 1-q(.078)-q(.005) == q(.917)
assert q(.995)*q(.917)*q(.172) > 2*q(.078)
assert q(.90)*q(.995)*q(.002)*f > 2*b
assert q(.98)*q(.995)*q(.011) > Q(2, 200)
assert q(.98)*q(.995)*q(.008) > q(.0076)
assert q(.0076)*f > 1400*25*10**6
assert q(.98)*q(.041) > q(.04)
assert q(.995)**2*q(.304) > q(.3) and q(1.005)*q(.304) < q(.306)
assert q(.995)*q(.999)*q(.05625) > q(.05591)
assert q(1.001)*q(.05625) < q(.05631)
assert q(1.14)*q(.88) > 1 and q(8.4)*q(.12) > 1
for mean, error in [(q(.09), q(.005)), (q(.974)*q(.008), q(.02)), (q(.995)*q(.002), q(.1))]:
    assert (mean*error**2/3 - q(7.2e-7))*f0 > 1

# Tree colors, local lemma and inequality (4.11).
a = [q(.0002), q(.00024)]
while len(a) < 6:
    a.append(a[-1]*q(2.4))
assert 15*sum(a) + q(.05) < Q(1, 3)
assert q(.95)*q(.81)*q(1.2) > q(1.05)*q(.85)
assert q(.95)*q(.81)*a[0] > q(.00015)
assert q(.035)*a[0]/8 > q(4e-8)
assert q(.05)**2*q(.81)*a[0]*f0/3 > 101
assert Q(9, 32)*q(.035)*a[0]*f0/2 > 101
assert 2*3*(91 + 31)*f0**2 < 2**90
assert 15*q(1.05)*q(.85)*(a[0] + a[-1]) < q(.11)
assert q(1.05)*q(.85)*q(.05) < q(.05)
bound = 4*((16 + q(.19)/q(.00015))/49999 + Q(1, 17)
           + (q(.11)/17 + q(.05)/1400)/q(.151))
assert bound < q(.52)
print(f"CFS (4.11) = {float(bound):.12g}")

# Z degrees in H and the replacement for CFS Lemma 8.1.
delta0 = 25*10**6
Delta0 = q(1.025)*delta0
assert q(.9995)*q(.05625)*(1-eps-q(1.549)/k) > q(.05591)
assert q(1.0005)*q(.05625)*(1+eps) < q(.05631)
assert q(.05591)/(12*10**6) > q(4e-9) + Q(1,d)
assert q(.306)+q(.05631)+q(.0005) < q(.363)
assert q(.645)*q(1.549) < 1
assert q(1.29)*k*q(.05591) == q(1.0097346)*delta0
assert q(1.29)*k*q(.05631) == q(1.0169586)*delta0
assert q(1.0097346)*delta0-q(.007)*Delta0 >= delta0
assert q(1.0169586)*delta0+q(.007)*Delta0 <= Delta0
small = q(.645)*k*q(.05631)*499/(q(.08)*d/k-1)
large = q(.645)*k*q(1.1)*gamma*(101+q(.05631)*q(1.01)*k/q(.08))
assert small < q(2e-8) and large < q(2.2e-5)
print(f"Expected internal edges per mark, small sets {float(small):.9g}, all sets {float(large):.9g}")
assert q(4.2)*Delta0*q(3e-8)**6 < q(1e-37)
assert q(4.2)*Delta0*(3*q(2.2e-5)/2)**2 < q(.4)
assert (q(1e-37)+q(.4)**500)/q(.6) + 3*10**27*q(1e-130) < q(1e-35)
assert 2*3*10**27*q(1e-35) < q(.01)
assert q(.9355)*(q(1.06925)-Q(2,100000)) > q(1.00026)
assert q(.00026)*1200000 > 9 and Delta0+1 < 10**9
assert 2*(Delta0+1) <= 3*Delta0
assert q_marks/(2*gamma*f) > 400000*3*Delta0+2
assert q(.08)/(1+eps) > Q(1,25)
print(f"Improvement factor = {float(Q(3*10**49,T)):.5f}. All arithmetic checks passed.")
