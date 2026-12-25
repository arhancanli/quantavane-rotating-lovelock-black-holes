"""Perturbations of static Lovelock holes that are invariant under U((D-1)/2), D odd: tensor type and rotation.
Exact arithmetic modulo a prime, random holes (random W, mass, radius). The metric is written in coordinates t, r, theta_1.., phi_1.. of the sphere in C^q,
z_1 = sin(theta_1) exp(i phi_1), z_2 = cos(theta_1) sin(theta_2) exp(i phi_2), ...; its curvature is computed at one point from second order jets.
A. squashing: g + eps r^2 c(r) (eta^2 - gamma/n) solves the linearised equations if (r^2 f T' c')' = 2(n+1)/(n-2) r T'' c.
B. rotation: g - 2 eps r^2 w(r) dt eta solves them if r^3 T w' = const.
C. the linearised operator at covectors in the (t,r) plane has only the kernel that comes from changes of coordinates, for random weights p1, p2 of the 3-planes.
D. values: surface gravity and y_h of the two static holes with D=5, r_h=1, r_c=3, alpha=1/4 and 1/2; T'' > 0 for random holes with alpha > 0 in D = 5, 7, 9, 11 (exact rationals).
Controls: one constant changed in A, one power of r changed in B, p1 = 0 in C."""
import random, itertools
from fractions import Fraction as Q
from field_equations_neutral import p, N, inv0, mul, add, sc, inv, d, pw, bgd, lovelock
du = lambda a, b: ((a[0] + b[0]) % p, (a[1] + b[1]) % p)
dn = lambda a: (-a[0] % p, -a[1] % p)
dt = lambda a, b: (a[0] * b[0] % p, (a[0] * b[1] + a[1] * b[0]) % p)
O = (0, 0); HF = inv0(2)
def solve_inverse(g):                                  # inverse of a symmetric matrix of dual numbers
    D = len(g); M = [[g[i][j][0] for j in range(D)] + [int(i == j) for j in range(D)] for i in range(D)]
    for i in range(D):
        k = next(k for k in range(i, D) if M[k][i]); M[i], M[k] = M[k], M[i]; v = inv0(M[i][i]); M[i] = [x * v % p for x in M[i]]
        for j in range(D):
            if j != i and M[j][i]: c = M[j][i]; M[j] = [(x - c * y) % p for x, y in zip(M[j], M[i])]
    a = [r[D:] for r in M]; R = range(D)
    m = [[sum(a[i][k] * g[k][j][1] for k in R) % p for j in R] for i in R]
    return [[(a[i][j], -sum(m[i][k] * a[k][j] for k in R) % p) for j in R] for i in R]
def mixed_riemann(g, g1, g2):                          # g[a][b], g1[a][b][c] = d_c g_ab, g2[a][b][c][e] = d_c d_e g_ab (dual numbers); returns R^{ab}_{ce}, a<b, c<e
    D = len(g); R = range(D); gi = solve_inverse(g); nz = [[x for x in R if gi[a][x] != O] for a in R]
    low = [[[tuple(HF * (g1[e][b][c][s] + g1[e][c][b][s] - g1[b][c][e][s]) % p for s in (0, 1)) for c in R] for b in R] for e in R]      # Gamma_{e,bc}
    def up(a, b, c):
        o = O
        for x in nz[a]: o = du(o, dt(gi[a][x], low[x][b][c]))
        return o
    G = [[[up(a, b, c) for c in R] for b in R] for a in R]
    def rl(a, b, c, e):                                # R_{abce}, sign: R_{abab} > 0 on a sphere
        o = tuple(HF * (g2[a][e][b][c][s] + g2[b][c][a][e][s] - g2[a][c][b][e][s] - g2[b][e][a][c][s]) % p for s in (0, 1))
        for x in R: o = du(o, du(dt(low[x][b][c], G[x][a][e]), dn(dt(low[x][b][e], G[x][a][c]))))
        return o
    L = {}
    for a, b in itertools.combinations(R, 2):
        for c, e in itertools.combinations(R, 2):
            v = rl(a, b, c, e)
            if v != O: L[(a, b, c, e)] = v; L[(b, a, c, e)] = dn(v)
    out = {}
    for a, b in itertools.combinations(R, 2):
        for c, e in itertools.combinations(R, 2):
            o = O
            for x in nz[a]:
                for y in nz[b]:
                    if (x, y, c, e) in L: o = du(o, dt(dt(gi[a][x], gi[b][y]), L[(x, y, c, e)]))
            if o != O: out.setdefault((a, b), {})[(c, e)] = o
    return out
def jet(rnd, q):                                       # |z_k|^2 as functions of theta: value, first, second derivatives at a random point
    t = []
    for _ in range(q - 1):
        x = rnd(); v = inv0(1 + x * x); s, c = 2 * x * v % p, (1 - x * x) * v % p; t.append(((s * s % p, 2 * s * c % p, 2 * (c * c - s * s) % p), (c * c % p, -2 * s * c % p, -2 * (c * c - s * s) % p)))
    return t
def prod(fs, m, nv):                                   # product of one-variable jets fs = {variable: jet}: value, gradient, second derivatives
    def term(orders):
        o = m
        for v, j in fs.items(): o = o * j[orders.get(v, 0)] % p
        return 0 if any(v not in fs for v in orders) else o
    val = term({}); g = [term({i: 1}) for i in range(nv)]; h = [[term({i: 2}) if i == j else term({i: 1, j: 1}) for j in range(nv)] for i in range(nv)]
    return val, g, h
def test(seed, n, deg, kind, bad=0):
    rg = random.Random(seed); rnd = lambda: rg.randrange(2, p - 2); q = (n + 1) // 2; D = n + 2; c, r, ri, f, T = bgd(n, rnd, deg); T1, T2 = d(T), d(d(T)); r2 = mul(r, r)
    if kind == 'A':
        a = [rnd(), rnd()] + [0] * (N - 2); k = (2 * (n + 1) + bad) * inv0(n - 2) % p; Pf = mul(r2, mul(f, T1))
        for j in range(2, N):
            e = add(d(mul(Pf, d(a))), sc(-k, mul(r, mul(T2, a))))[j - 2]; a[j] = -e * inv0(Pf[0] * j * (j - 1)) % p
        per = mul(r2, a)
    else:
        w1 = sc(rnd(), inv(mul(pw(r, 3 + bad), T))); a = [rnd()] + [w1[j] * inv0(j + 1) % p for j in range(N - 1)]; per = sc(-1, mul(r2, a))
    J = lambda s: (s[0], s[1], 2 * s[2] % p)           # value, first, second derivative of a series
    th = jet(rnd, q); nv = 1 + (q - 1)                  # variables: r, theta_1, ...
    z2 = [dict([(i + 1, th[i][1]) for i in range(k)] + ([(k + 1, th[k][0])] if k < q - 1 else [])) for k in range(q)]          # |z_k|^2
    ix = lambda a: a - 1 if 1 <= a <= q else None       # coordinates: 0 t, 1 r, 2..q theta, q+1.. phi
    R = range(D); g = [[[0, 0] for _ in R] for _ in R]; g1 = [[[[0, 0] for _ in R] for _ in R] for _ in R]; g2 = [[[[[0, 0] for _ in R] for _ in R] for _ in R] for _ in R]
    def put(a, b, s, fs, m):                            # adds m eps^s times a product of jets to g_ab
        v, gr, he = prod(fs, m % p, nv)
        for x, y in {(a, b), (b, a)}:
            g[x][y][s] = (g[x][y][s] + v) % p
            for i in range(nv):
                g1[x][y][i + 1][s] = (g1[x][y][i + 1][s] + gr[i]) % p
                for j in range(nv): g2[x][y][i + 1][j + 1][s] = (g2[x][y][i + 1][j + 1][s] + he[i][j]) % p
    put(0, 0, 0, {0: J(f)}, -1); put(1, 1, 0, {0: J(inv(f))}, 1); jr, jp = J(r2), J(per); iv = inv0(n)
    for k in range(q - 1):
        fs = {i + 1: th[i][1] for i in range(k)}; put(2 + k, 2 + k, 0, {0: jr, **fs}, 1)
        if kind == 'A': put(2 + k, 2 + k, 1, {0: jp, **fs}, -iv)
    def two(x, y):                                      # product |z_x|^2 |z_y|^2 as jets in one variable each
        o = {}
        for v in set(z2[x]) | set(z2[y]):
            A, B = z2[x].get(v, (1, 0, 0)), z2[y].get(v, (1, 0, 0)); o[v] = (A[0] * B[0] % p, (A[0] * B[1] + A[1] * B[0]) % p, (A[0] * B[2] + 2 * A[1] * B[1] + A[2] * B[0]) % p)
        return o
    for x in range(q):
        put(q + 1 + x, q + 1 + x, 0, {0: jr, **z2[x]}, 1)
        if kind == 'A':
            put(q + 1 + x, q + 1 + x, 1, {0: jp, **z2[x]}, -iv)
            for y in range(x, q): put(q + 1 + x, q + 1 + y, 1, {0: jp, **two(x, y)}, 1)
        else: put(0, q + 1 + x, 1, {0: jp, **z2[x]}, 1)
    fz = lambda t: tuple(t); g = [[fz(x) for x in y] for y in g]; g1 = [[[fz(x) for x in y] for y in w] for w in g1]; g2 = [[[[fz(x) for x in y] for y in w] for w in u] for u in g2]
    E = lovelock(mixed_riemann(g, g1, g2), D, c); return all(x[0] == 0 for x in E.values()), sum(1 for x in E.values() if x[1])
def disc_symbol(seed, D, bad=0):                       # E'(k), k = first direction, on h with random weights p2 (3-planes containing both disc directions 0, 1) and p1 (exactly one of them)
    rg = random.Random(seed); rnd = lambda: rg.randrange(2, p - 2); p2, p1 = rnd(), 0 if bad else rnd(); idx = list(itertools.combinations_with_replacement(range(1, D), 2)); rows = []
    for (i, j) in idx:
        hh = lambda a, b: int((a, b) in ((i, j), (j, i))); row = []
        for a in range(1, D):                           # transverse components only: triples {0, a, c}
            for b in range(1, D):
                wt = lambda c, e: p2 if 1 in (a, b, c, e) else p1
                row.append((sum(wt(c, c) * hh(c, c) for c in range(1, D) if c != a) if a == b else -wt(a, b) * hh(a, b)) % p)
        rows.append(row)
    M = rows; rk = 0
    for cc in range(len(M[0])):
        k = next((x for x in range(rk, len(M)) if M[x][cc]), None)
        if k is None: continue
        M[rk], M[k] = M[k], M[rk]; v = inv0(M[rk][cc]); M[rk] = [x * v % p for x in M[rk]]
        for x in range(len(M)):
            if x != rk and M[x][cc]: u = M[x][cc]; M[x] = [(s - u * t) % p for s, t in zip(M[x], M[rk])]
        rk += 1
        if rk == len(M): break
    return len(idx) - rk
if __name__ == '__main__':
    ok = True
    for n, deg in ((3, 2), (5, 2), (5, 3)):
        for kind, name in (('A', 'squashing'), ('B', 'rotation')):
            a = [test(s, n, deg, kind) for s in (1, 2)]; b = test(1, n, deg, kind, 1); ok &= all(x == (True, 0) for x in a) and b[0] and b[1] > 0
            print('D=%d degree %d %s: (background ok, nonzero equations)' % (n + 2, deg, name), a, 'control', b)
    s = [disc_symbol(D, D) for D in (5, 6, 7, 9)]; b = disc_symbol(1, 7, 1); ok &= s == [0] * 4 and b > 0; print('C. kernel at disc covectors, transverse part:', s, 'control p1=0:', b)
    for al in (Q(1, 4), Q(1, 2)):                       # D=5: r^4 W(1/r^2) = mu at r = 1, 3
        la = Q(9 - 1, 81 - 1); mu = 1 + al - la; assert mu == 81 * (Q(1, 9) + al / 81 - la); f1 = -2 + 4 * mu / (1 + 2 * al); y = 1 - (1 + 4 * al * la) / (1 + 2 * al) ** 2
        ok &= y > Q(1, 2) and f1 == Q(8, 5) / (1 + 2 * al); print('D. alpha=%s Lambda/6=%s f\'(1)=%s y_h=%s=%.4f' % (al, la, f1, y, y))
    rg = random.Random(3); cnt = 0
    for n in (3, 5, 7, 9):
        for _ in range(400):                            # tau^2 (2-J) = r^2 T''/T >= 0 from T, T', T'' with w^2 = (1+4 alpha lambda)(1+v), v > 0
            v = Q(rg.randrange(1, 10 ** 6), rg.randrange(1, 1000)); u = -Q(n + 1, 2) * v / (1 + v)      # u = r w'/w, since r (w^2)' = -(n+1) A v
            ru = -(n + 1) * u / (1 + v); w2 = ru + u * u - u                                              # r^2 w''/w ;  r v' = -(n+1) v
            t2 = (n - 1) * (n - 2) + 2 * (n - 1) * u + w2; ok &= t2 > 0 and (n - 1) + u > 0; cnt += 1
    print('D. T\'\' > 0 and T\' > 0 at %d random points, alpha > 0, D = 5, 7, 9, 11' % cnt)
    print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); raise SystemExit(0 if ok else 1)
