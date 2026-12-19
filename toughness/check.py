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
u = 741 * 10**44
v = 254 * 10**44
T = 3 * 10**49
rho = 18_000 * 10**44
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


# Original first row, then the four rows on page two.
old = row("Original", 10**52, q(14.001)*f, q(.0195), 1709*10**13, 2055*u,
          10**52, q(8.18e51), q(8.730462e51))
assert old == q(8.730462e51)
p = q(.068)
first = row("S0", T, 10**14, p, tau, rho, T, q(1.71e33), q(2.96e49))
row("R+", v, q(1.961)*k*f, Q(1, 4*k), 1080, 1700*f, v, q(2.533e46), q(5.322e45), k)
row("R", 1080, 11, q(.19), 2, 40*f, 1700*f, q(1079.61), q(4.708e35))
row("S0'", tau, 200*f0, q(.16), 50000, 1, rho, q(1.71e17), q(6.988e24))
assert first == q(1.04) * ceil(q(1.075) * rho / p)
assert q(.95)*p > q(.064)
assert q(1.05)*p + Q(2, 10**5) + Q(2, f0) < q(.0715)
assert 2*f0 + 1 < q(.064)*2*T
assert f0 + 2*f + b < 4*f and v > 10*f and v > 8*k*(2*f0 + 1)

# Claim 4.2, the two parity classes, and the six-element blocks.
for w in (u, v):
    assert 3*w + 2**36 + 1 <= q(.998)*q(3.01)*w
assert rho > 6*(q(3.01)*(u + v) + 2*b) + 2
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
common = sum(map(q, [.304, .063, .103, .008, .161, .026, .002]))
assert common + q(.329) == q(.996)
assert common + 4*q(.041) + q(.102) + q(.05625) == q(.98925)
assert q(.995)**2*q(.103) > q(.1)
assert q(.995)*q(.98)*q(.063) > q(.06)
assert q(.995)**2*q(.329) > q(.236) and q(1.005)*q(.329) < q(.331)
assert q(1.005)*q(.304) < q(.934)*q(.995)*q(.329)
assert q(.995)*q(.923)*q(.161) > 2*q(.0715)
assert q(.90)*q(.995)*q(.002)*f > 2*b
assert q(.98)*q(.995)*q(.026) > Q(5, 200)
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
print(f"CFS (4.11) = {float(bound):.12g}. All arithmetic checks passed.")
