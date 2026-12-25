"""Static perturbations of static Lovelock black holes: the formulas of Section 3 of the paper, inserted into the full linearised field equations, exact arithmetic modulo a prime.
Y solves the master equation at frequency zero (any k^2, any W); G, zeta, B, A are built from Y (names here: G, ze, be, al); all components must vanish. Controls: one formula changed.
Second part: the principal symbol of the linearised Gauss-Bonnet operator has an additional kernel exactly where one of the three forms of Lemma 3 vanishes."""
import random, itertools
from field_equations_neutral import *
def static(seed, n, deg, bad=0):
    rg = random.Random(seed); rnd = lambda: rg.randrange(2, p - 2); h = inv0(2)
    c, r, ri, f, T = bgd(n, rnd, deg); k2 = rnd(); dl = lambda a: mul(r, d(a))          # dl = r d/dr
    iT = inv(T); tau = mul(dl(T), iT); y = dl(f); dd = add(y, sc(-2, f)); X = add(sc(n * h, dd), con(n)); H = add(con(k2 - n), X); iH = inv(H)
    # rho = r(2T'^2-T T'')/(T T') = 2 tau - (r^2 T''/T)/tau
    th = mul(mul(mul(mul(r, r), d(d(T))), iT), inv(tau)); rho = add(sc(2, tau), sc(-1, th)); q = add(rho, sc(-2, mul(mul(tau, X), iH))); kn = k2 * inv0(n) % p
    if bad == 1: q = add(rho, sc(-3, mul(mul(tau, X), iH)))
    Y = [rnd(), rnd()] + [0] * (N - 2)
    def res(Y): Z0 = mul(f, dl(Y)); return add(dl(Z0), Z0, sc(-1, mul(q, add(Z0, sc(kn, Y)))))
    for j in range(2, N):
        e0 = res(Y)[j - 2]; Y[j] = 1; e1 = res(Y)[j - 2]; Y[j] = -e0 * inv0(e1 - e0) % p
    Z = add(mul(f, dl(Y)), sc(kn, Y)); G = sc(n * h, mul(mul(Z, iH), iT)); ze = add(sc(2, G), sc(-1, mul(Y, iT)))
    be = add(dl(G), sc(-h, mul(inv(f), add(mul(dd, G), sc(kn, ze))))); al = add(sc(-1, be), sc(-1, mul(th, G)))
    if bad == 2: al = add(sc(-1, be), sc(-(n - 2), G))
    s, k = trig(rnd); S0, S1 = rnd(), rnd(); S2 = (-(n - 1) * k * inv0(s) * S1 - k2 * S0) % p; S = th_ = P({(0, 0, 0, 1): S0, (0, 0, 1, 1): S1, (0, 0, 2, 1): S2 * h})
    sn = P({Z4: s, (0, 0, 1, 0): k, (0, 0, 2, 0): -s * h}); r2 = uni(mul(r, r)); fac = lambda a, m: pa(ONE, ps(m, pm(uni(a), S)))
    M = [[pm(uni(sc(-1, f)), fac(al, 2)), {}, {}], [{}, pm(uni(inv(f)), fac(be, 2)), {}], [{}, {}, pm(r2, fac(G, 2))]]
    E = field(M, [(pm(pm(uni(r), sn), fac(G, 1)), n - 1)], c, n + 2)
    return all(x[0] == 0 for x in E.values()), sum(1 for x in E.values() if x[1])
def symbol(seed, D):
    """principal symbol of the linearised Gauss-Bonnet operator at a covector (z1 in the t,r plane, z3 on the sphere); nullity must be D plus the multiplicity of the sector whose form vanishes"""
    rg = random.Random(seed); rnd = lambda: rg.randrange(2, p - 2); n = D - 2; A, B, C, al = [rnd() for _ in range(4)]
    K = lambda i, j: A if {i, j} == {0, 1} else (B if min(i, j) < 2 else C)
    def pw3(t):
        rest = [i for i in range(D) if i not in t]; return (1 + al * 4 * sum(K(i, j) for i, j in itertools.combinations(rest, 2))) % p   # E = G + al*(Gauss-Bonnet tensor), weights of the 3-planes
    p2, p1, p0 = pw3((0, 1, 2)), pw3((0, 2, 3)), pw3((2, 3, 4)); idx = list(itertools.combinations_with_replacement(range(D), 2)); out = []
    for name in ('generic', 'tensor', 'vector', 'scalar'):
        b2 = rnd()    # b2 = 1 fixed in the direction 2; a2 is the inverse metric component in the direction 0
        a2 = {'generic': rnd(), 'tensor': -p0 * b2 * inv0(p1), 'vector': -p1 * b2 * inv0(p2), 'scalar': -(2 * (n - 1) * p1 * p1 - (n - 2) * p0 * p2) * b2 * inv0(n * p1 * p2)}[name] % p
        g = [a2, 1, b2] + [1] * (D - 3); zd = [1, 0, 1] + [0] * (D - 3); gi = [inv0(x) for x in g]; rows = []        # g = inverse metric
        for (i, j) in idx:                          # h_ij = h_ji = 1
            hh = lambda a, b: 1 if (a, b) in ((i, j), (j, i)) else 0
            # delta R_{cd}^{gh}, symbol, up to the factor -1/2 : z_c z^g h_d^h - ... ; delta E^a_b from the 3-plane weights (Lemma 1 of the paper; tested independently by static())
            def dR(c, e, u, v): return (zd[c] * zd[u] * hh(e, v) - zd[e] * zd[u] * hh(c, v) - zd[c] * zd[v] * hh(e, u) + zd[e] * zd[v] * hh(c, u)) * g[u] * g[v] % p
            col = []
            for a in range(D):
                for b in range(D):
                    o = 0
                    if a == b:
                        for c_, e in itertools.combinations([x for x in range(D) if x != a], 2):
                            rest = [x for x in range(D) if x not in (a, c_, e)]
                            o += dR(c_, e, c_, e) * (1 + 4 * al * sum(K(x, y_) for x, y_ in itertools.combinations(rest, 2)))
                    else:
                        for c_ in range(D):
                            if c_ in (a, b): continue
                            rest = [x for x in range(D) if x not in (a, b, c_)]
                            o -= dR(b, c_, a, c_) * (1 + 4 * al * sum(K(x, y_) for x, y_ in itertools.combinations(rest, 2)))
                    col.append(o % p)
            rows.append(col)
        M = [r_[:] for r_ in rows]; rk = 0
        for cc in range(D * D):
            k = next((x for x in range(rk, len(M)) if M[x][cc]), None)
            if k is None: continue
            M[rk], M[k] = M[k], M[rk]; v = inv0(M[rk][cc]); M[rk] = [x * v % p for x in M[rk]]
            for x in range(len(M)):
                if x != rk and M[x][cc]: q = M[x][cc]; M[x] = [(u - q * w) % p for u, w in zip(M[x], M[rk])]
            rk += 1
            if rk == len(M): break
        out.append(len(idx) - rk - D)
    return out, [0, n * (n - 1) // 2 - 1, n - 1, 1]
if __name__ == '__main__':
    ok = True
    for n, deg in ((3, 2), (4, 2), (5, 3)):
        a = [static(s, n, deg) for s in (1, 2)]; b1, b2 = static(1, n, deg, 1), static(1, n, deg, 2); print('D=%d degree %d static: (background ok, nonzero equations)' % (n + 2, deg), a, 'controls', b1, b2); ok &= all(x == (True, 0) for x in a) and b1[1] > 0 and b2[1] > 0
    for D in (5, 6):
        o, e = symbol(D, D); print('symbol D=%d: extra kernel generic, tensor, vector, scalar' % D, o, 'expected', e); ok &= o == e
    print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); raise SystemExit(0 if ok else 1)
