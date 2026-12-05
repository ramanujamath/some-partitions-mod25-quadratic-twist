"""Verification for 'A quadratic-twist congruence and a mod-25 lift for SOME(n)'.

Checks, with exact integer arithmetic:
  1. the level-2 identities of Lemma 2.1 and the derivative formulas of Lemma 2.2 (q-expansions);
  2. the reduction mod 25 of the differential system (Lemma 3.2 -> (21)-(24));
  3. T^10(P0) = A^3 in (Z/25Z)[A,X,Y] (Lemma 3.3), printing the ten iterates;
  4. Theorem 1.2 coefficientwise, Theorem 1.3, identity (6), Theorem 1.1 and Theorem 1.4.
Usage: python3 verify.py [N]   (N = number of q-coefficients, default 1500)
"""
import sys
from sympy import symbols, Poly, Rational, expand, mod_inverse, diff, S

N = int(sys.argv[1]) if len(sys.argv) > 1 else 1500
M = 25

# ---------- q-series ----------
def sigma(k, n): return sum(d**k for d in range(1, n+1) if n % d == 0)
def mul(a, b):
    c = [0]*N
    for i, x in enumerate(a):
        if x:
            for j in range(N-i): c[i+j] += x*b[j]
    return c
def scale_arg(a, m):
    c = [0]*N
    for i in range(0, (N-1)//m+1): c[m*i] = a[i]
    return c
def theta(a): return [i*x for i, x in enumerate(a)]
def lin(*pairs):
    c = [0]*N
    for coef, a in pairs:
        for i in range(N): c[i] += coef*a[i]
    return c

sig = {k: [0]+[sigma(k, n) for n in range(1, N)] for k in (1, 3, 5, 11)}
E2 = [1]+[-24*sig[1][n] for n in range(1, N)]
E4 = [1]+[240*sig[3][n] for n in range(1, N)]
E6 = [1]+[-504*sig[5][n] for n in range(1, N)]
def eta_prod(m, e):  # (q^m;q^m)_inf^e
    c = [0]*N; c[0] = 1
    for k in range(m, N, m):
        for _ in range(e):
            for i in range(N-1, k-1, -1): c[i] -= c[i-k]
    return c
qp24 = eta_prod(1, 24)
Delta = [0]+qp24[:N-1]
Delta2 = scale_arg(Delta, 2)
A = lin((2, scale_arg(E2, 2)), (-1, E2))
assert A == [1]+[24*sum(d for d in range(1, n+1, 2) if n % d == 0) for n in range(1, N)]
Gq = mul(eta_prod(1, 8), eta_prod(2, 8)); G = [0]+Gq[:N-1]  # q (q;q)^8 (q^2;q^2)^8
A2 = mul(A, A); A3 = mul(A2, A)

# Lemma 2.1
assert lin((5, A2), (-1, E4)) == lin((4, scale_arg(E4, 2)))
assert lin((4, A3), (-3, mul(A, E4))) == E6
assert mul(G, A2) == lin((1, Delta), (64, Delta2))
assert mul(G, lin((5, A2), (-2, E4))) == lin((3, Delta), (-192, Delta2))
# Lemma 2.2 (multiplied out to stay in Z)
assert lin((6, theta(A))) == lin((1, mul(A, E2)), (1, E4), (-2, A2))
assert lin((3, theta(G))) == mul(G, lin((1, A), (2, E2)))
print("Lemma 2.1 and Lemma 2.2: OK to q^%d" % (N-1))

# ---------- the differential system mod 25 ----------
a, x, y = symbols('A X Y')
C = 4*a**3 - 3*a*(1+5*x)
E2s = C + 5*y
dA = (a*E2s + (1+5*x) - 2*a**2)/6
dX = (C*x + y + 5*x*y)/3
dY = (-C**2 - 4*C*y + 5*y**2 + (1+5*x)*(1+6*x))/12
gam = (a + 2*C + 10*y)/3

def red(e):
    """reduce a polynomial with coefficients in Z[1/6] modulo 25, balanced residues"""
    p = Poly(expand(e), a, x, y)
    out = S(0)
    for mon, c in p.terms():
        c = Rational(c); v = (c.p * mod_inverse(c.q, M)) % M
        if v > M//2: v -= M
        if v: out += v*a**mon[0]*x**mon[1]*y**mon[2]
    return expand(out)

# sanity: these formulas agree with the q-series (X=(E4-1)/5, Y=(E2-E6)/5)
X = [(E4[i]-(i == 0))//5 for i in range(N)]; Y = [(E2[i]-E6[i])//5 for i in range(N)]
assert all((E4[i]-(i == 0)) % 5 == 0 and (E2[i]-E6[i]) % 5 == 0 for i in range(N))
def ev(e, n=60):
    p = Poly(expand(e*12*3), a, x, y)  # clear denominators 6,3,12 -> times 36
    tot = [0]*n
    for mon, c in p.terms():
        t = [1]+[0]*(n-1)
        for base, k in ((A, mon[0]), (X, mon[1]), (Y, mon[2])):
            for _ in range(k): t = mul(t[:n]+[0]*(N-n), base)[:n]
        for i in range(n): tot[i] += int(c)*t[i]
    return tot
n0 = 60
assert ev(dA, n0) == [36*v for v in theta(A)[:n0]]
assert ev(dX, n0) == [36*v for v in theta(X)[:n0]]
assert ev(dY, n0) == [36*v for v in theta(Y)[:n0]]
print("Lemma 3.2 (17)-(19): OK to q^%d" % (n0-1))

rA, rX, rY, rG = red(dA), red(dX), red(dY), red(gam)
print("(21) Theta A =", rA); print("(22) Theta X =", rX); print("(23) Theta Y =", rY); print("(24) gamma   =", rG)

def T(P):
    return red(diff(P, a)*rA + diff(P, x)*rX + diff(P, y)*rY + rG*P)

P0 = red(a*(5*a**2 - 2*(1+5*x))/3)
print("P0 =", P0)
P = P0
for j in range(1, 11):
    P = T(P); print("P%d =" % j, P)
assert P == a**3
print("Lemma 3.3: T^10(P0) = A^3 in (Z/25)[A,X,Y]: OK")

# ---------- coefficient checks ----------
Fp = mul(A, lin((1, Delta), (64, Delta2)))
assert Fp == mul(G, A3)
Fm = mul(A, lin((1, Delta), (-64, Delta2)))
def chi5(n): return 0 if n % 5 == 0 else (1 if n % 5 in (1, 4) else -1)
assert all((Fp[n] - chi5(n)*Fm[n]) % 25 == 0 for n in range(N))
assert all((pow(n, 10, 25) - chi5(n)) % 25 == 0 for n in range(25))
print("Theorem 1.2: F+ = F- (x) chi5 mod 25 to q^%d" % (N-1))

p = eta_prod(1, 1); inv = [0]*N; inv[0] = 1
for n in range(1, N): inv[n] = -sum(p[k]*inv[n-k] for k in range(1, n+1) if p[k])
P_ = inv
c = mul(A, scale_arg(P_, 2))
assert all(c[n] % 25 == 0 for n in range(N) if n % 10 in (2, 4))
print("Theorem 1.3: c(10n+2), c(10n+4) = 0 mod 25 for 10n+4 <", N)
g = [0]*N
for m in range(1, N):
    for k in range(1, (N-1)//m+1): g[m*k] += (-1)**(k+1)*k
SOME = mul(P_, g)
H = N//2
assert all(12*SOME[n] == c[2*n] - (12*n+1)*P_[n] for n in range(H))
print("identity (6): OK for n <", H)
assert all(SOME[n] % 25 == 0 for n in range(2, H, 25))
assert all(SOME[n] % 5 == 0 for n in range(H) if n % 5 in (2, 4))
print("Theorem 1.1 (and Andrews-Dastidar mod 5): OK for n <", H)
for r in (27, 52, 77, 127, 227):
    print("SOME(%d) = %d = %d mod 125" % (r, SOME[r], SOME[r] % 125))
