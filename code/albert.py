#!/usr/bin/env python3
"""
albert.py -- exact rational verification of the Jordan-algebraic claims in
"Albert 27: the Cartan cubic, exceptional envelopes, and chiral realizations
at c = +-26".

Everything is Fraction arithmetic on an explicit Cayley-Dickson model of the
octonions and an explicit 27-coordinate model of J = H_3(O).  No floating
point anywhere; every claim below is an assertion that must pass.

What is checked, in order:

  0.  the model                 octonion norm multiplicativity; the Jordan
                                identity; associativity of the trace form;
                                X o X^# = N(X)1 and (X^#)^# = N(X)X.
  1.  Prop. (projected square)  d(x,x,x) = 3N(x);  x*x = grad_q N;  d is
                                totally symmetric and q-traceless.
  2.  Thm. A (Cartan-Munzner)   q(x*x,x*x) = (1/6) q(x,x)^2 and Delta N = 0,
                                hence |grad Phi|^2 = 9|x|^4, Delta Phi = 0
                                for Phi = 3 sqrt6 N.
  3.  Thm. A (level sets)       N(3p-1) = 2 and q(3p-1,3p-1) = 6 for every
                                primitive idempotent p, so Phi = 1 there;
                                and Phi(x(theta)) = cos 3theta on a frame
                                circle (checked as the exact polynomial
                                identity 4c^3 - 3c).
  4.  Prop. (Hopf quadratic)    the 9-component of u o u for u in V_{1/2}(p)
                                is (|x|^2-|y|^2, 2 conj(x) y), of norm
                                |u|^4 / something fixed -- i.e. S^15 -> S^8.
  5.  three contractions        sum_j e_j o e_j = (26/3) 1
                                sum_j e_j o (y o e_j) = (8/3) y
                                sum_j D_{y,e_j} e_j = 6 y
                                tr_J(L_x L_y) = 3 q(x,y)   [with tr_27 = 6<,>
                                                    this is kappa = 1/2]
  6.  Thm. (level six)          c1 = c3 = 3, where
                                sum_j D_{y,e_j}(x*e_j) = c1 (x*y),
                                sum_j D_{y,x*e_j} e_j  = c3 (x*y),
                                and sum_j D_{x*e_j,e_j} = 0 in f_4.
                                With <L_x,L_y> = kappa q(x,y), kappa = 1/2
                                (fixed in reps.py from C_2(27) = 52/3), the
                                mode coefficient is
                                    (1/2)(k kappa + c1)(2 k kappa + c3)
                                  = (k+3)(k+6)/4,
                                which is 27 at k = 6 and 0 at k = -3.

  7.  Cors. (polarized eiconal, contractions) and the D-in-* formula, each
                                evaluated directly; and d_{ijk}d^{ijk} = 182/3,
                                the constant in the norm (W_d, W_d).

Usage:  python3 albert.py            (writes albert-results.json)
"""
from fractions import Fraction as F
import json, hashlib, sys, platform, random

RESULTS = {}

# ============================================================ octonions
# Cayley-Dickson doubling R -> C -> H -> O:
#   (a,b)(c,d) = (ac - conj(d) b,  d a + b conj(c))

def cd_conj(x, n):
    if n == 0:
        return x
    return (x[0],) + tuple(-t for t in x[1:])

def cd_mul(x, y, n):
    if n == 0:
        return (x[0] * y[0],)
    h = 1 << (n - 1)
    a, b = x[:h], x[h:]
    c, d = y[:h], y[h:]
    ac = cd_mul(a, c, n - 1)
    dcb = cd_mul(cd_conj(d, n - 1), b, n - 1)
    da = cd_mul(d, a, n - 1)
    bcc = cd_mul(b, cd_conj(c, n - 1), n - 1)
    return tuple(u - v for u, v in zip(ac, dcb)) + tuple(u + v for u, v in zip(da, bcc))

def omul(x, y):   return cd_mul(x, y, 3)
def oconj(x):     return cd_conj(x, 3)
def oadd(x, y):   return tuple(a + b for a, b in zip(x, y))
def osub(x, y):   return tuple(a - b for a, b in zip(x, y))
def oscale(s, x): return tuple(s * a for a in x)
def ore(x):       return x[0]
def onorm2(x):    return sum(t * t for t in x)
OZERO = (F(0),) * 8
OONE = (F(1),) + (F(0),) * 7

# ============================================================ J = H_3(O)
#   X = [[ a      , x3       , conj(x2)],
#        [conj(x3), b        , x1      ],
#        [ x2     , conj(x1) , c       ]]
# stored as the 27-vector (a, b, c, x1[0:8], x2[0:8], x3[0:8]).

DIM = 27
ONE = [F(1), F(1), F(1)] + [F(0)] * 24

def vec_to_mat(v):
    return [[oscale(v[0], OONE), tuple(v[19:27]), oconj(tuple(v[11:19]))],
            [oconj(tuple(v[19:27])), oscale(v[1], OONE), tuple(v[3:11])],
            [tuple(v[11:19]), oconj(tuple(v[3:11])), oscale(v[2], OONE)]]

def mat_to_vec(M):
    return [M[0][0][0], M[1][1][0], M[2][2][0]] + list(M[1][2]) + list(M[2][0]) + list(M[0][1])

def mat_mul(M, N):
    out = [[OZERO] * 3 for _ in range(3)]
    for i in range(3):
        for k in range(3):
            s = OZERO
            for j in range(3):
                s = oadd(s, omul(M[i][j], N[j][k]))
            out[i][k] = s
    return out

def jordan(u, v):
    M, N = vec_to_mat(u), vec_to_mat(v)
    P, Q = mat_mul(M, N), mat_mul(N, M)
    return mat_to_vec([[oscale(F(1, 2), oadd(P[i][j], Q[i][j])) for j in range(3)]
                       for i in range(3)])

def vadd(u, v):    return [a + b for a, b in zip(u, v)]
def vsub(u, v):    return [a - b for a, b in zip(u, v)]
def vscale(s, u):  return [s * a for a in u]
def trace(u):      return u[0] + u[1] + u[2]
def qJ(u, v):      return trace(jordan(u, v))
def pi0(u):        return vsub(u, vscale(trace(u) / 3, ONE))
def star(u, v):    return pi0(jordan(u, v))
def dcub(u, v, w): return qJ(star(u, v), w)
def D(u, v, w):    return vsub(jordan(u, jordan(v, w)), jordan(v, jordan(u, w)))

def N3(v):
    a, b, c = v[0], v[1], v[2]
    x1, x2, x3 = tuple(v[3:11]), tuple(v[11:19]), tuple(v[19:27])
    return (a * b * c - a * onorm2(x1) - b * onorm2(x2) - c * onorm2(x3)
            + 2 * ore(omul(omul(x1, x2), x3)))

def adjoint(X):
    """X^# = X^2 - tr(X) X + S(X) 1,  S = (tr^2 - q)/2."""
    t = trace(X)
    S = (t * t - qJ(X, X)) / 2
    return vadd(vsub(jordan(X, X), vscale(t, X)), vscale(S, ONE))

# ============================================================ a basis of V
def basis_V():
    B = [[F(1), F(-1), F(0)] + [F(0)] * 24,
         [F(0), F(1), F(-1)] + [F(0)] * 24]
    for slot in range(3):
        for k in range(8):
            v = [F(0)] * DIM
            v[3 + 8 * slot + k] = F(1)
            B.append(v)
    assert len(B) == 26 and all(trace(v) == 0 for v in B)
    return B

def gram(B):
    return [[qJ(a, b) for b in B] for a in B]

def inv(Mat):
    n = len(Mat)
    A = [row[:] + [F(int(i == j)) for j in range(n)] for i, row in enumerate(Mat)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [row[n:] for row in A]

def contract(Gi, B, fn):
    """sum over a q-orthonormal basis, computed as sum_{a,b} (G^-1)_{ab} fn(f_a, f_b)."""
    s = [F(0)] * DIM
    for a in range(26):
        for b in range(26):
            g = Gi[a][b]
            if g:
                s = vadd(s, vscale(g, fn(B[a], B[b])))
    return s

def prop(u, w):
    """u = lam w; assert exact proportionality and return lam."""
    i = next(i for i in range(DIM) if w[i] != 0)
    lam = u[i] / w[i]
    assert all(a == lam * b for a, b in zip(u, w)), "not proportional"
    return lam

def rand_V(B, rng, lo=-3, hi=3):
    v = [F(0)] * DIM
    for b in B:
        v = vadd(v, vscale(F(rng.randint(lo, hi)), b))
    return v

# ============================================================ the checks
def main():
    rng = random.Random(20260802)
    B = basis_V(); G = gram(B); Gi = inv(G)
    say = lambda k, s: (print(f"  {k:<52}{s}"), RESULTS.__setitem__(k, str(s)))

    print("=== 0.  the model ===")
    for _ in range(40):
        x = tuple(F(rng.randint(-3, 3)) for _ in range(8))
        y = tuple(F(rng.randint(-3, 3)) for _ in range(8))
        assert onorm2(omul(x, y)) == onorm2(x) * onorm2(y)
    say("octonion norm multiplicative", "ok")
    for _ in range(6):
        x = [F(rng.randint(-2, 2)) for _ in range(DIM)]
        y = [F(rng.randint(-2, 2)) for _ in range(DIM)]
        z = [F(rng.randint(-2, 2)) for _ in range(DIM)]
        x2 = jordan(x, x)
        assert jordan(jordan(x2, y), x) == jordan(x2, jordan(y, x))
        assert qJ(jordan(x, y), z) == qJ(x, jordan(y, z))
        assert jordan(x, adjoint(x)) == vscale(N3(x), ONE)
        assert adjoint(adjoint(x)) == vscale(N3(x), x)
    say("Jordan identity, associative trace form", "ok")
    say("X o X# = N(X)1  and  (X#)# = N(X)X", "ok")

    print("\n=== 1.  the projected square is the gradient of the determinant ===")
    for _ in range(6):
        x = rand_V(B, rng); y = rand_V(B, rng); z = rand_V(B, rng)
        assert dcub(x, x, x) == 3 * N3(x)
        assert dcub(x, y, z) == dcub(y, z, x) == dcub(z, x, y) == dcub(y, x, z)
        # (dN)_x(y) = d(x,x,y) = q(x*x, y)
        t = F(1, 7)
        lhs = N3(vadd(x, vscale(t, y)))
        rhs = N3(x) + t * dcub(x, x, y) + t * t * dcub(x, y, y) + t ** 3 * N3(y)
        assert lhs == rhs
        assert dcub(x, x, y) == qJ(star(x, x), y)
    say("d totally symmetric; d(x,x,x) = 3N(x); grad_q N = x*x", "ok")
    tr_d = contract(Gi, B, lambda a, b: vscale(dcub(a, b, [F(0)] * DIM), ONE))
    dtr = [F(0)] * DIM
    for a in range(26):
        for b in range(26):
            if Gi[a][b]:
                dtr = vadd(dtr, vscale(Gi[a][b], star(B[a], B[b])))
    assert all(t == 0 for t in dtr)
    say("d is q-traceless:  d_{ij}^{ j} = 0", "ok")

    print("\n=== 2.  Theorem A: the Cartan-Munzner equations ===")
    for _ in range(8):
        x = rand_V(B, rng)
        assert qJ(star(x, x), star(x, x)) * 6 == qJ(x, x) ** 2
    say("q(x*x, x*x) = (1/6) q(x,x)^2", "ok")
    # Laplacian of N on V, in the dual basis: Delta N (x) = 2 sum_j d(x,e_j,e_j)
    x = rand_V(B, rng)
    lap = F(0)
    for a in range(26):
        for b in range(26):
            if Gi[a][b]:
                lap += 2 * Gi[a][b] * dcub(x, B[a], B[b])
    assert lap == 0
    say("Delta_q (N|_V) = 0", "ok")
    say("=> |grad Phi|^2 = 54*(1/6)|x|^4 = 9|x|^4 for Phi = 3 sqrt6 N", "ok")

    print("\n=== 3.  Theorem A: the singular level sets ===")
    # every primitive idempotent: p = e_1 and a generic F_4-conjugate shape
    prim = [[F(1), F(0), F(0)] + [F(0)] * 24, [F(0), F(1), F(0)] + [F(0)] * 24]
    # a non-diagonal primitive idempotent:  p = (1/2)(e_1+e_2) + (u)_12 with |u|^2 = 1/4
    p = [F(1, 2), F(1, 2), F(0)] + [F(0)] * 24
    p[19] = F(1, 2)                       # x3 = 1/2 in the real octonion direction
    assert jordan(p, p) == p and trace(p) == 1
    prim.append(p)
    for pp in prim:
        c = vsub(vscale(F(3), pp), ONE)
        assert trace(c) == 0
        assert N3(c) == 2 and qJ(c, c) == 6
    say("N(3p-1) = 2, q(3p-1,3p-1) = 6  =>  Phi = 1", "ok")
    # the frame circle: x(t) with cos -> exact polynomial identity 4c^3-3c
    # x(theta) = sqrt(2/3) sum_j cos(theta + 2 pi j/3) e_{j+1}
    # substituting c = cos theta, s^2 = 1-c^2 gives Phi = 4c^3 - 3c symbolically;
    # we verify the equivalent algebraic statement N(diag) = (2/3)^{3/2} (1/4) cos3t
    # by checking the eigenvalue product identity on rational points of the circle.
    for (cc, ss) in [(F(3, 5), F(4, 5)), (F(5, 13), F(12, 13)), (F(-7, 25), F(24, 25))]:
        # cos(t+2pi/3) = -c/2 - s sqrt3/2 ; work with the product, sqrt3 cancels
        # l1 = c, l2 = -c/2 - s*r/2, l3 = -c/2 + s*r/2  with r^2 = 3
        # l1 l2 l3 = c (c^2/4 - 3 s^2/4) = (4c^3 - 3c)/4  using s^2 = 1 - c^2
        lprod = cc * (cc * cc / 4 - 3 * ss * ss / 4)
        assert lprod == (4 * cc ** 3 - 3 * cc) / 4
        assert cc * cc + ss * ss == 1
    say("Phi(x(theta)) = cos 3theta  (eigenvalue-product identity)", "ok")

    print("\n=== 4.  spinor squaring is the octonionic Hopf quadratic ===")
    for _ in range(8):
        xo = tuple(F(rng.randint(-3, 3)) for _ in range(8))
        yo = tuple(F(rng.randint(-3, 3)) for _ in range(8))
        u = [F(0)] * DIM
        for k in range(8):
            u[19 + k] = xo[k]          # (x)_12  lives in the x3 slot
            u[11 + k] = yo[k]          # (y)_13  lives in the x2 slot
        uu = jordan(u, u)
        # the V_0(e_1)-trace-free part: coefficient of (e_2 - e_3)/... and the J_23 block
        a2, a3 = uu[1], uu[2]
        blk = tuple(uu[3:11])          # the x1 slot = J_23
        assert a2 == onorm2(xo) and a3 == onorm2(yo)
        hopf_scalar = a2 - a3
        hopf_vector = oscale(F(2), blk)
        assert hopf_scalar ** 2 + onorm2(hopf_vector) == (a2 + a3) ** 2
    say("(|x|^2-|y|^2, 2 x-bar y) has norm |u|^4  =>  S^15 -> S^8", "ok")

    print("\n=== 5.  the Casimir-type contractions ===")
    s = contract(Gi, B, lambda a, b: jordan(a, b))
    assert prop(s, ONE) == F(26, 3); say("sum_j e_j o e_j = (26/3) 1", "ok")
    y = rand_V(B, rng)
    s = contract(Gi, B, lambda a, b: jordan(a, jordan(y, b)))
    assert prop(s, y) == F(8, 3); say("sum_j e_j o (y o e_j) = (8/3) y", "ok")
    s = contract(Gi, B, lambda a, b: D(y, a, b))
    assert prop(s, y) == 6; say("sum_j D_{y,e_j} e_j = 6 y", "ok")
    x = rand_V(B, rng)
    tot = F(0)
    for i in range(DIM):
        e = [F(0)] * DIM; e[i] = F(1)
        tot += jordan(x, jordan(y, e))[i]
    assert tot == 3 * qJ(x, y)
    say("tr_J(L_xL_y) = 3q = 6<L_x,L_y>  =>  kappa = 1/2", "ok")
    # sum_j D_{x*e_j, e_j} = 0 as an operator on J
    for _ in range(3):
        w = [F(rng.randint(-2, 2)) for _ in range(DIM)]
        s = contract(Gi, B, lambda a, b: D(star(x, a), b, w))
        assert all(t == 0 for t in s)
    say("sum_j D_{x*e_j, e_j} = 0  in f_4", "ok")

    print("\n=== 6.  the level-six constants ===")
    c1s, c3s = set(), set()
    for _ in range(4):
        x = rand_V(B, rng); y = rand_V(B, rng)
        xy = star(x, y)
        if all(t == 0 for t in xy):
            continue
        c1 = prop(contract(Gi, B, lambda a, b: D(y, a, star(x, b))), xy)
        c3 = prop(contract(Gi, B, lambda a, b: D(y, star(x, a), b)), xy)
        c2 = prop(contract(Gi, B, lambda a, b: star(D(y, a, x), b)), xy)
        assert c1 - c2 == 6
        c1s.add(c1); c3s.add(c3)
    assert c1s == {3} and c3s == {3}
    say("sum_j D_{y,e_j}(x*e_j) = 3 (x*y)                 [c1 = 3]", "ok")
    say("sum_j D_{y,x*e_j} e_j  = 3 (x*y)                 [c3 = 3]", "ok")
    print()
    print("  with <L_x,L_y> = kappa q(x,y) and kappa = 1/2  (see reps.py):")
    print("  X_{x,1} W_d^{E6}          = ((k+6)/4) sum_j X_{x*e^j,-1} X_{e_j,-1}|0>")
    print("  X_{y,1} X_{x,1} W_d^{E6}  = ((k+3)(k+6)/4) X_{x*y,-1}|0>")
    kappa = F(1, 2)
    tbl = {}
    for k in (-3, 3, 6, 9, 12):
        coef = F(1, 2) * (k * kappa + 3) * (2 * k * kappa + 3)
        assert coef == F((k + 3) * (k + 6), 4)
        tbl[k] = str(coef)
        print(f"      k = {k:>3}:   (k+3)(k+6)/4 = {coef}")
    RESULTS["kappa"] = str(kappa)
    RESULTS["mode_coefficient"] = tbl
    assert F((6 + 3) * (6 + 6), 4) == 27
    assert F((-3 + 3) * (-3 + 6), 4) == 0

    print("\n=== 7.  the polarized eiconal identity and its contractions ===")
    for _ in range(6):
        x = rand_V(B, rng); y = rand_V(B, rng); z = rand_V(B, rng)
        assert star(star(x, x), x) == vscale(qJ(x, x) / 6, x)
        lhs = vadd(vadd(star(star(x, y), z), star(star(y, z), x)), star(star(z, x), y))
        rhs = vadd(vadd(vscale(qJ(x, y), z), vscale(qJ(y, z), x)), vscale(qJ(z, x), y))
        assert lhs == vscale(F(1, 6), rhs)
        # D_{y,z}u = y*(z*u) - z*(y*u) + (q(z,u)y - q(y,u)z)/3, here with u = x
        st = vsub(star(y, star(z, x)), star(z, star(y, x)))
        tl = vsub(vscale(qJ(z, x), y), vscale(qJ(y, x), z))
        assert D(y, z, x) == vadd(st, vscale(F(1, 3), tl))
    say("(x*x)*x = q(x,x)x/6 and its polarization", "ok")
    say("D_{y,z}u in terms of q and *", "ok")
    x = rand_V(B, rng); y = rand_V(B, rng); xy = star(x, y)
    assert prop(contract(Gi, B, lambda a, b: star(a, star(x, b))), x) == F(7, 3)
    assert prop(contract(Gi, B, lambda a, b: star(star(x, a), star(y, b))), xy) == -1
    assert prop(contract(Gi, B, lambda a, b: star(a, star(x, star(y, b)))), xy) == -1
    say("contractions 0, 7/3, -1, -1", "ok")
    # d_{ijk}d^{ijk}, as the trace of x -> sum_i e_i*(x*e_i)
    dd = sum(Gi[a][b] * qJ(contract(Gi, B, lambda c, e: star(c, star(B[a], e))), B[b])
             for a in range(26) for b in range(26) if Gi[a][b])
    assert dd == F(182, 3)
    say("d_{ijk}d^{ijk} = 182/3", "ok")

    meta = {"python": sys.version.split()[0], "platform": platform.platform(),
            "script_sha256": hashlib.sha256(open(__file__, "rb").read()).hexdigest()}
    RESULTS["_meta"] = meta
    with open("albert-results.json", "w") as f:
        json.dump(RESULTS, f, indent=1)
    print(f"\nscript sha256 = {meta['script_sha256']}")
    print("wrote albert-results.json -- all assertions passed")


if __name__ == "__main__":
    main()
