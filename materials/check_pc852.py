#!/usr/bin/env python3
"""Independent exact check of the fixed five-setting witness for PC-852 (singlet, one perfect detector).
Written from the problem statement and the witness data alone, without the producer's code, output or report.
Exact arithmetic only (fractions.Fraction, integers). No optimiser."""
from fractions import Fraction as Fr
from itertools import product
import time, sys
t0 = time.time()
A = (0, 1, 1, 0, 0)
B = (1, 0, 0, 2, 1)
C = ((-1, 1, 1, 1, -1), (1, -1, 0, -1, -1), (-1, 0, -1, -1, 0), (0, 1, 0, -1, 0), (0, 0, 1, -1, 0))
XA = ((-1, 361, -197), (1, 42, 740), (1, -74, -339), (1, 438, -264), (1, 637, 397))
YB = ((1, -199, 872), (-1, 487, -663), (-1, 467, 232), (-1, -147, -140), (1, -471, -434))
ETA = Fr(3261, 5000)

def direction(t):
    s, U, V = t
    u, v = Fr(U, 1000), Fr(V, 1000)
    d = 1 + u*u + v*v
    return (2*u/d, 2*v/d, s*(1 - u*u - v*v)/d)
def dot(p, q): return sum(a*b for a, b in zip(p, q))

def f_det(al, be, A=A, B=B, C=C):
    n, m = len(A), len(B)
    return sum(A[i]*al[i] for i in range(n)) + sum(B[j]*be[j] for j in range(m)) + sum(C[i][j]*al[i]*be[j] for i in range(n) for j in range(m))

def local_min(A=A, B=B, C=C):
    n, m = len(A), len(B)
    # method 1: all binary assignments
    vals = [(f_det(al, be, A, B, C), al, be) for al in product((0, 1), repeat=n) for be in product((0, 1), repeat=m)]
    m1 = min(v[0] for v in vals); sat = [v for v in vals if v[0] == m1]
    # method 2: for each Alice assignment, the best Bob response in closed form
    m2 = min(sum(A[i]*al[i] for i in range(n)) + sum(min(0, B[j] + sum(al[i]*C[i][j] for i in range(n))) for j in range(m)) for al in product((0, 1), repeat=n))
    return m1, m2, len(vals), len(sat), sat

def table(x, y, eta):
    """complete nine-cell table for one setting pair; outcomes '+', '-', 'none' on each side"""
    c = dot(x, y); T = {}
    for a, sa in (('+', 1), ('-', -1)):
        for b, sb in (('+', 1), ('-', -1)):
            T[(a, b)] = eta*(1 - sa*sb*c)/4
        T[(a, 'none')] = (1 - eta)/2
    for b in ('+', '-', 'none'): T[('none', b)] = Fr(0)
    return T

def f_quantum(xs, ys, eta, A=A, B=B, C=C):
    """f from the complete tables, with '+' scored 1 and everything else 0; checks each table and no-signalling"""
    n, m = len(xs), len(ys)
    tabs = {(i, j): table(xs[i], ys[j], eta) for i in range(n) for j in range(m)}
    for T in tabs.values():
        assert len(T) == 9 and sum(T.values()) == 1 and all(p >= 0 for p in T.values())
    PA = []; PB = []
    for i in range(n):
        ms = {sum(p for (a, b), p in tabs[(i, j)].items() if a == '+') for j in range(m)}
        assert len(ms) == 1; PA.append(ms.pop())
    for j in range(m):
        ms = {sum(p for (a, b), p in tabs[(i, j)].items() if b == '+') for i in range(n)}
        assert len(ms) == 1; PB.append(ms.pop())
    return sum(A[i]*PA[i] for i in range(n)) + sum(B[j]*PB[j] for j in range(m)) + sum(C[i][j]*tabs[(i, j)][('+', '+')] for i in range(n) for j in range(m))

out = []
def P(*a):
    s = ' '.join(str(x) for x in a); out.append(s); print(s)

# (1) local bound
m1, m2, cnt, nsat, sat = local_min()
P('LOCAL: binary assignments', cnt, '| minimum of f by enumeration =', m1, '| by closed-form Bob response =', m2, '| saturating assignments:', nsat)
assert m1 == m2
# three-outcome deterministic locals, binned ('+' -> 1, '-' and 'none' -> 0)
bin3 = {'+': 1, '-': 0, 'none': 0}
m3 = min(f_det(tuple(bin3[o] for o in al), tuple(bin3[o] for o in be)) for al in product(bin3, repeat=5) for be in product(bin3, repeat=5))
P('LOCAL: three-outcome deterministic strategies', 3**10, '| minimum of f after binning =', m3)
# (2) directions
xs = [direction(t) for t in XA]; ys = [direction(t) for t in YB]
norms = [dot(v, v) for v in xs + ys]
P('DIRECTIONS: all ten squared norms exactly 1:', all(nv == 1 for nv in norms), '| all coordinates rational:', all(isinstance(c, Fr) for v in xs+ys for c in v))
# (3) quantum value at eta, slope, zero
S = sum(C[i][j]*dot(xs[i], ys[j]) for i in range(5) for j in range(5))
fq = f_quantum(xs, ys, ETA)
f0 = f_quantum(xs, ys, Fr(0)); f1 = f_quantum(xs, ys, Fr(1))
slope = f1 - f0
assert fq == f0 + ETA*slope                       # affine in eta, from the tables
assert f0 == Fr(sum(A), 2) and slope == Fr(sum(B), 2) + Fr(sum(sum(r) for r in C), 4) - S/4   # closed form agrees with the tables
eta0 = -f0/slope
P('QUANTUM: sum_ij C_ij x_i.y_j = S ~', float(S))
P('QUANTUM: f(0) =', f0, '| slope df/d eta ~', float(slope), '| slope negative:', slope < 0)
P('QUANTUM: f at eta = 3261/5000 ~ %.12e' % float(fq), '| strictly negative:', fq < 0)
P('QUANTUM: f(3261/5000) exact = -%d / %d' % (-fq.numerator, fq.denominator) if fq < 0 else 'QUANTUM: f(3261/5000) exact = %d / %d' % (fq.numerator, fq.denominator))
P('ZERO: eta0 = -f(0)/slope ~ %.15f' % float(eta0), '| eta0 < 3261/5000:', eta0 < ETA, '| margin 3261/5000 - eta0 ~ %.6e' % float(ETA - eta0))
P('ZERO: eta0 numerator has', len(str(eta0.numerator)), 'digits, denominator', len(str(eta0.denominator)), 'digits')
P('ZERO: eta0 compared with 0.6520 and 0.6521: eta0 > 163/250:', eta0 > Fr(163, 250), '| eta0 < 6521/10000:', eta0 < Fr(6521, 10000))
for e in (Fr(13, 20), Fr(2, 3), Fr(1)):
    P('  f at eta =', e, '~ %.6e' % float(f_quantum(xs, ys, e)))
# controls
# C1: Clauser-Horne through the same code path: threshold must come out just above 1/sqrt(2)
cA, cB, cC = (1, 0), (1, 0), ((-1, -1), (-1, 1))
cm1, cm2, _, _, _ = local_min(cA, cB, cC)
cx = [direction((1, 0, 0)), direction((1, 1000, 0))]; cy = [direction((-1, -414, 0)), direction((-1, 414, 0))]
c0 = f_quantum(cx, cy, Fr(0), cA, cB, cC); c1 = f_quantum(cx, cy, Fr(1), cA, cB, cC); ceta = -c0/(c1 - c0)
P('CONTROL CH: local minimum', cm1, cm2, '| zero efficiency ~ %.9f' % float(ceta), '(1/sqrt 2 = 0.707106781...) | at or above 1/sqrt2:', ceta*ceta >= Fr(1, 2))
# C2: flipping the sign of the correlation term (a product state stand-in: x.y -> 0) gives no violation at any eta
fprod = Fr(sum(A), 2) + (Fr(sum(B), 2) + Fr(sum(sum(r) for r in C), 4))
P('CONTROL uncorrelated outcomes at eta = 1: f =', fprod, '(must be >= 0)')
# C3: a wrong witness must fail: swapping two Bob directions
ys_sw = [ys[1], ys[0]] + ys[2:]
P('CONTROL swapped Bob directions 1 and 2: f at eta = 3261/5000 ~ %.6f' % float(f_quantum(xs, ys_sw, ETA)), '(expected not negative)')
P('TIME: %.2f s' % (time.time() - t0), '| python', sys.version.split()[0])
open('CHECK-OUTPUT.txt', 'w').write('\n'.join(out) + '\n')
open('ETA0-EXACT.txt', 'w').write('eta0 = %d / %d\nf(3261/5000) = %d / %d\nS = %d / %d\n' % (eta0.numerator, eta0.denominator, fq.numerator, fq.denominator, S.numerator, S.denominator))
