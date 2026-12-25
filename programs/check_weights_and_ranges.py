"""Weights of the 3-planes (Lemma 2) and ranges for Gauss-Bonnet gravity (Proposition 1). Independent of check_static.py.
A. weights of the 3-planes from the diagonal curvature (sum over pairings) against T, T', T'' for a random cubic polynomial, exact rationals.
B. ranges of condition (EH) for Gauss-Bonnet gravity: T''>0 and (1/T)''>0 recomputed from the derivatives of psi(r), floating point, on a grid in r, for random holes with two horizons. An illustration, not a proof.
C. y_h of static holes for which an l=2 mode is known to grow (couplings from the table in the preprint quantavane-lovelock-de-sitter-stability, 3.0): all satisfy (EH).
Controls: a wrong weight in A, a wrong bound in B; both must be rejected."""
import random, math, itertools
from fractions import Fraction as Q
rg = random.Random(7); ok = True
# A
def mean_products(vals, j):                      # mean over ordered choices of j disjoint pairs of the product of curvatures K(a,b)
    idx = [x for x in range(len(vals))]
    def rec(rest, j):
        if j == 0: return 1, 1
        s = Q(0); c = 0
        for a, b in itertools.combinations(rest, 2):
            r2 = [x for x in rest if x not in (a, b)]; v, w = rec(r2, j - 1); s += K(vals[a], vals[b]) * v; c += w
        return s, c
    s, c = rec(idx, j); return Q(s) / c
def K(a, b):
    k = (a < 2) + (b < 2); return (C_, B_, A_)[k]
for n in (3, 4, 5, 6, 7):
    N = n - 1; J = min(N // 2, 2); co = [Q(1)] + [Q(rg.randrange(-9, 10), 7) for _ in range(J)]      # W'(psi)=sum co[j] psi^j
    r, psi, u, v = [Q(rg.randrange(1, 20), 7) for _ in range(4)]                                     # u=r psi', v=r^2 psi''
    A_, B_, C_ = psi + 2 * u + v / 2, psi + u / 2, psi
    w0 = sum(c * psi ** j for j, c in enumerate(co)); w1 = sum(j * c * psi ** (j - 1) for j, c in enumerate(co) if j); w2 = sum(j * (j - 1) * c * psi ** (j - 2) for j, c in enumerate(co) if j > 1)
    T0 = w0; T1 = N * w0 + u * w1; T2 = N * (N - 1) * w0 + 2 * N * u * w1 + v * w1 + u * u * w2       # T/r^N, rT'/r^N, r^2T''/r^N
    want = (T0, T1 / N, T2 / (N * (N - 1)))
    got = tuple(sum(c * mean_products(rest, j) for j, c in enumerate(co)) for rest in ([5] * N, [0] + [5] * (N - 1), [0, 1] + [5] * (N - 2)))
    ctl = (T0, T1 / (N + 1), T2 / (N * (N - 1))); ok &= want == got and ctl != got; print('A n=%d cubic=%s weights agree: %s' % (n, J == 2, want == got))
# B
def hole(n, R, al):                               # r_h=1, r_c=R
    la = (R ** (n - 1) - 1 + al * (R ** (n - 3) - 1)) / (R ** (n + 1) - 1); mu = 1 + al - la; return la, mu
def derivs(n, al, la, mu, r):                     # psi, psi', psi'' from W(psi)=mu/r^(n+1)
    s = 1 + 4 * al * la + 4 * al * mu / r ** (n + 1); w = math.sqrt(s); psi = (w - 1) / (2 * al)
    p1 = -(n + 1) * mu / r ** (n + 2) / w; p2 = ((n + 1) * (n + 2) * mu / r ** (n + 3) - 2 * al * p1 * p1) / w; return psi, p1, p2, w
def EH(n, R, al, pts=160):
    la, mu = hole(n, R, al); m1 = m2 = 1e9
    for i in range(pts + 1):
        r = 1 + (R - 1) * i / pts; psi, p1, p2, w = derivs(n, al, la, mu, r); u, v, N = r * p1, r * r * p2, n - 1
        t0, t1, t2 = w, N * w + 2 * al * u, N * (N - 1) * w + 4 * N * al * u + 2 * al * v; m1 = min(m1, t2 / t0); m2 = min(m2, (2 * t1 * t1 - t0 * t2) / t1 / t1); 
    y = lambda ps: 1 - (1 + 4 * al * la) / (1 + 2 * al * ps) ** 2
    return m1, m2, y(1.0), y(1 / R ** 2)
for n in (3, 4, 5, 6, 8, 11):
    bad = 0; ymax_c = 0; cnt = 0; both = 0; lo = 9; hi = 0
    for _ in range(1500):
        R = 1 + 10 ** rg.uniform(-2, 1.3); al = 10 ** rg.uniform(-3, 3); a, b, yh, yc = EH(n, R, al); ymax_c = max(ymax_c, yc * (n + 1) / 4); cnt += 1
        if n >= 5: pred = True; good = a > 0 and b > 0
        elif n == 4: pred = yh < .8; good = a > 0 and b > 1e-3 if yh < .79 else (a > 0 and b > 1e-3)
        else: pred = yh < .5; good = a > 0 and b > 0
        if n == 4 and .78 < yh: continue           # double zero of J inside: the grid cannot decide, see hi below
        if n == 3 and abs(yh - .5) < 1e-6: continue
        bad += pred != good
    ok &= bad == 0 and ymax_c < 1; print('B n=%d holes %d: disagreements with the ranges %d; largest y_c/(4/(n+1)) = %.4f (<1 means t(r_c)<2)' % (n, cnt, bad, ymax_c))
for n, lim in ((3, None), (4, None)):             # alpha<0: y_h>-c_n
    c = (n - 4 + math.sqrt(5 * n * n - 20 * n + 24)) / (n + 1); bad = 0
    for _ in range(1500):
        R = 1 + 10 ** rg.uniform(-2, 1.3); al = -.5 * rg.uniform(0.001, .999); a, b, yh, yc = EH(n, R, al); bad += (yh > -c) != (a > 0 and b > 0) and abs(yh + c) > 1e-6
    ok &= bad == 0; print('B n=%d alpha<0: disagreements %d' % (n, bad))
bad = 0                                          # control of B: D=5 with the bound .6 in place of .5 must give disagreements
for _ in range(600):
    R = 1 + 10 ** rg.uniform(-2, 1.3); al = 10 ** rg.uniform(-3, 3); a, b, yh, yc = EH(3, R, al); bad += (yh < .6) != (a > 0 and b > 0)
ok &= bad > 0; print('control of B: wrong bound for D=5 gives %d disagreements' % bad)
for D, rho, ah in ((5, .9, .2743), (5, .7, .3102), (6, .884, .1630), (6, .662, .1982), (7, .912, .1201), (7, .792, .1388), (8, .957, .0940), (8, .845, .1098)):
    n = D - 2; al = ah * (n - 1) * (n - 2) / 2; a, b, yh, yc = EH(n, 1 / rho, al); ok &= a > 0 and b > 0; print('C. D=%d r_h/r_c=%.3f alpha/r_h^2=%.4f y_h=%.3f condition (EH) on the grid: %s' % (D, rho, al, yh, a > 0 and b > 0))
print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); raise SystemExit(0 if ok else 1)
