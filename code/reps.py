#!/usr/bin/env python3
"""
reps.py -- exact Weyl-character verification of the representation-theoretic
claims used in "Albert 27: the Cartan cubic, exceptional envelopes, and chiral
realizations at c = +-26".

All arithmetic is exact.  Weights are 4-tuples of integers equal to TWICE the
Bourbaki coordinates, so the half-integer weights of F4 and B4 stay integral.

Method.  For a module M with weight-multiplicity function m and dominant mu,

    [M : V(mu)]  =  sum_{w in W} sgn(w) * m(mu + rho - w rho),

which follows from ch(M) * (Weyl numerator) by extracting the coefficient of
e^{mu+rho}.  Only m and the orbit of rho are needed.  Since rho is regular,
w |-> w(rho) is injective, so the orbit carries the whole group; signs come
from BFS parity (= parity of the length function).

Usage:  python3 reps.py
Output: a decomposition table per module, plus results.json.
"""

from itertools import combinations, combinations_with_replacement, product
from fractions import Fraction
from collections import defaultdict, deque
import json, hashlib, sys, platform


def add(a, b): return tuple(x + y for x, y in zip(a, b))
def sub(a, b): return tuple(x - y for x, y in zip(a, b))
def neg(a):    return tuple(-x for x in a)
def dot(a, b): return sum(x * y for x, y in zip(a, b))     # 4x the true form


class RootSystem:
    def __init__(self, name, simple, dim=4):
        self.name, self.simple, self.dim = name, [tuple(s) for s in simple], dim
        self.n = len(self.simple)
        self.roots = self._closure()
        # Positive = nonnegative coordinates in the SIMPLE-ROOT basis.  A generic
        # linear functional is not enough: it must be one that is positive on
        # every chosen simple root, i.e. it must select this chamber and not a
        # Weyl-conjugate one.  Solving in the simple basis fixes the chamber by
        # construction, so rho comes out as the half-sum for THIS ordering.
        self.pos = [r for r in self.roots if all(c >= 0 for c in self._simple_coords(r))]
        assert 2 * len(self.pos) == len(self.roots), (len(self.pos), len(self.roots))
        s = (0,) * dim
        for r in self.pos:
            s = add(s, r)
        assert all(x % 2 == 0 for x in s), s
        self.rho = tuple(x // 2 for x in s)
        self.shifts = self._rho_orbit()

    def reflect(self, v, r):
        k = Fraction(2 * dot(v, r), dot(r, r))
        out = tuple(Fraction(a) - k * b for a, b in zip(v, r))
        assert all(x.denominator == 1 for x in out), (v, r, out)
        return tuple(int(x) for x in out)

    def _simple_coords(self, v):
        """Coefficients of v in the simple-root basis, as Fractions."""
        if not hasattr(self, "_gram_inv"):
            G = [[Fraction(dot(a, b)) for b in self.simple] for a in self.simple]
            n = len(G)
            M = [G[i][:] + [Fraction(1 if i == j else 0) for j in range(n)]
                 for i in range(n)]
            for c in range(n):
                sel = next(r for r in range(c, n) if M[r][c] != 0)
                M[c], M[sel] = M[sel], M[c]
                iv = M[c][c]
                M[c] = [x / iv for x in M[c]]
                for r in range(n):
                    if r != c and M[r][c] != 0:
                        f = M[r][c]
                        M[r] = [a - f * b for a, b in zip(M[r], M[c])]
            self._gram_inv = [row[n:] for row in M]
        b = [Fraction(dot(v, a)) for a in self.simple]
        return [sum(self._gram_inv[i][j] * b[j] for j in range(len(b)))
                for i in range(len(b))]

    def _closure(self):
        roots = set(self.simple) | {neg(s) for s in self.simple}
        changed = True
        while changed:
            changed = False
            for a in list(roots):
                for s in self.simple:
                    b = self.reflect(a, s)
                    if b not in roots:
                        roots.add(b); changed = True
        return sorted(roots)

    def _rho_orbit(self):
        seen = {self.rho: 1}
        q = deque([self.rho])
        while q:
            v = q.popleft(); sv = seen[v]
            for s in self.simple:
                u = self.reflect(v, s)
                if u not in seen:
                    seen[u] = -sv; q.append(u)
        return [(sub(self.rho, v), sg) for v, sg in seen.items()]

    def order(self): return len(self.shifts)

    def dominant(self, v): return all(dot(v, s) >= 0 for s in self.simple)

    def dim_of(self, lam):
        num = den = 1
        for r in self.pos:
            num *= dot(add(lam, self.rho), r); den *= dot(self.rho, r)
        assert num % den == 0
        return num // den

    def label(self, lam):
        return tuple(2 * dot(lam, s) // dot(s, s) for s in self.simple)

    def fundamental_weights(self):
        A = [[Fraction(2 * x, dot(s, s)) for x in s] for s in self.simple]
        out = []
        for i in range(self.n):
            M = [row[:] + [Fraction(1 if j == i else 0)] for j, row in enumerate(A)]
            nr, nc = len(M), self.dim
            piv, where = 0, [-1] * nc
            for c in range(nc):
                sel = next((r for r in range(piv, nr) if M[r][c] != 0), None)
                if sel is None: continue
                M[piv], M[sel] = M[sel], M[piv]
                where[c] = piv
                iv = M[piv][c]
                M[piv] = [x / iv for x in M[piv]]
                for r in range(nr):
                    if r != piv and M[r][c] != 0:
                        f = M[r][c]
                        M[r] = [a - f * b for a, b in zip(M[r], M[piv])]
                piv += 1
            sol = [Fraction(0)] * nc
            for c in range(nc):
                if where[c] != -1: sol[c] = M[where[c]][nc]
            assert all(x.denominator == 1 for x in sol), (i, sol)
            out.append(tuple(int(x) for x in sol))
        return out

    def decompose(self, wm):
        out = {}
        for mu in sorted((w for w in wm if self.dominant(w)),
                         key=lambda w: (-dot(w, w), w)):
            tot = sum(sg * wm.get(add(mu, sh), 0) for sh, sg in self.shifts)
            if tot: out[mu] = tot
        return out

    def project(self, v):
        """Orthogonal projection of v onto the span of the simple roots.

        For F4 and B4 the simple roots span the ambient space and this is the
        identity.  For E6 they span a 6-dimensional subspace of R^8, and the
        particular solution returned by fundamental_weights() can carry a
        component orthogonal to every root.  That component is invisible to
        dim_of (which only ever pairs against roots) but it inflates
        (lam, lam + 2 rho), so the Casimir must be taken after projecting.
        """
        c = self._simple_coords(v)
        out = [Fraction(0)] * self.dim
        for ci, a in zip(c, self.simple):
            out = [x + ci * y for x, y in zip(out, a)]
        return tuple(out)

    def casimir(self, lam):
        longsq = max(dot(r, r) for r in self.roots)
        p = self.project(lam)
        return Fraction(dot(p, add(p, tuple(2 * x for x in self.rho))), longsq // 2)


def wtmult(ws):
    d = defaultdict(int)
    for w in ws: d[w] += 1
    return dict(d)


def tensor(m1, m2):
    d = defaultdict(int)
    for a, ma in m1.items():
        for b, mb in m2.items(): d[add(a, b)] += ma * mb
    return dict(d)


def sym_power(basis, k):
    d = defaultdict(int); z = (0,) * len(basis[0])
    for combo in combinations_with_replacement(range(len(basis)), k):
        w = z
        for i in combo: w = add(w, basis[i])
        d[w] += 1
    return dict(d)


def alt_power(basis, k):
    d = defaultdict(int); z = (0,) * len(basis[0])
    for combo in combinations(range(len(basis)), k):
        w = z
        for i in combo: w = add(w, basis[i])
        d[w] += 1
    return dict(d)


RESULTS = {}


def report(rs, title, dec, expect=None):
    rows, tot = [], 0
    for lam, mult in sorted(dec.items(), key=lambda kv: rs.dim_of(kv[0])):
        d = rs.dim_of(lam); rows.append((rs.label(lam), mult, d)); tot += mult * d
    print(f"\n=== {title} ===")
    for lab, mult, d in rows:
        print(f"    {str(lab):<14} x{mult:<3} dim {d}")
    print(f"    TOTAL {tot}" + (f"   [expected {expect}]" if expect is not None else ""))
    if expect is not None:
        assert tot == expect, (title, tot, expect)
    RESULTS[title] = {"rows": [[list(l), m, d] for l, m, d in rows], "total": tot}
    return dict(dec)


# ============================================================ F4 (Bourbaki, doubled)
F4 = RootSystem("F4", [(0, 2, -2, 0), (0, 0, 2, -2), (0, 0, 0, 2), (1, -1, -1, -1)])
print(f"F4: {len(F4.roots)} roots, |W| = {F4.order()}, 2*rho = {F4.rho}")
assert len(F4.roots) == 48 and F4.order() == 1152

fw = F4.fundamental_weights()
print("    fundamental weights / dimensions:")
for i, w in enumerate(fw, 1):
    print(f"      omega_{i} = {w}   dim = {F4.dim_of(w)}")

shortsq = min(dot(r, r) for r in F4.roots)
short = [r for r in F4.roots if dot(r, r) == shortsq]
assert len(short) == 24
W26 = short + [(0, 0, 0, 0)] * 2
W52 = list(F4.roots) + [(0, 0, 0, 0)] * 4

report(F4, "F4: the 26", F4.decompose(wtmult(W26)), 26)
report(F4, "F4: the adjoint 52", F4.decompose(wtmult(W52)), 52)
report(F4, "F4: Sym^2(26)", F4.decompose(sym_power(W26, 2)), 351)
report(F4, "F4: Lambda^2(26)", F4.decompose(alt_power(W26, 2)), 325)
d_s3_26 = report(F4, "F4: Sym^3(26)", F4.decompose(sym_power(W26, 3)), 3276)
report(F4, "F4: Sym^2(f4)", F4.decompose(sym_power(W52, 2)), 1378)
report(F4, "F4: Lambda^2(f4)", F4.decompose(alt_power(W52, 2)), 1326)

print("\n[*] Sym^3(f4): 24804 monomials ...")
s3_52 = sym_power(W52, 3)
t52 = tensor(wtmult(W52), wtmult(W52))
g3 = defaultdict(int)
for src in (s3_52, t52, wtmult(W52)):
    for w, m in src.items(): g3[w] += m
g3 = dict(g3)
assert sum(g3.values()) == 27560

d_s3_52 = report(F4, "F4: Sym^3(f4)", F4.decompose(s3_52), 24804)
d_t52 = report(F4, "F4: f4 tensor f4", F4.decompose(t52), 2704)
d_g3 = report(F4, "F4: grade-3 universal affine vacuum module", F4.decompose(g3), 27560)

zero = (0, 0, 0, 0)
print("\n--- grade-3 invariants and the 26 ---")
print(f"    (Sym^3 f4)^F4      = {d_s3_52.get(zero, 0)}")
print(f"    (f4 tensor f4)^F4  = {d_t52.get(zero, 0)}")
print(f"    (f4)^F4            = {F4.decompose(wtmult(W52)).get(zero, 0)}")
print(f"    dim (V^univ_3)^F4  = {d_g3.get(zero, 0)}")
print(f"    [V^univ_3 : V(w4)] = {d_g3.get(fw[3], 0)}")
print(f"    dim (Sym^3 26)^F4  = {d_s3_26.get(zero, 0)}")

c26, cadj = F4.casimir(fw[3]), F4.casimir(fw[0])
print("\n--- Casimir data (long roots normalised to squared length 2) ---")
print(f"    C_2(26) = {c26}   C_2(adjoint) = {cadj}  (2h^vee = 18)")
print(f"    index(26) = dim*C2/dim g = {Fraction(26) * c26 / 52}")
print(f"    Delta_26(k) = C_2/(2(k+9)) = {c26 / 2}/(k+9)")
for k in (-3, 3, 9):
    print(f"      k = {k:>2}  ->  Delta = {Fraction(int(c26), 2 * (k + 9))}")

# ============================================================ B4 = Spin(9)
B4 = RootSystem("B4", [(2, -2, 0, 0), (0, 2, -2, 0), (0, 0, 2, -2), (0, 0, 0, 2)])
print(f"\nB4: {len(B4.roots)} roots, |W| = {B4.order()}")
assert len(B4.roots) == 32 and B4.order() == 384
spin16 = [tuple(s) for s in product((1, -1), repeat=4)]
report(B4, "Spin(9): the spinor 16", B4.decompose(wtmult(spin16)), 16)
report(B4, "Spin(9): Sym^2(16)", B4.decompose(sym_power(spin16, 2)), 136)
report(B4, "Spin(9): Lambda^2(16)", B4.decompose(alt_power(spin16, 2)), 120)
vec9 = [tuple(2 if i == j else 0 for i in range(4)) for j in range(4)]
vec9 += [neg(v) for v in vec9] + [(0, 0, 0, 0)]
report(B4, "Spin(9): the vector 9", B4.decompose(wtmult(vec9)), 9)

# ============================================================ new: f4 tensor 26
d_5226 = report(F4, "F4: f4 tensor 26", F4.decompose(tensor(wtmult(W52), wtmult(W26))), 1352)
print("\n--- the two vanishing statements behind the level-six and level-(-3) results ---")
print(f"    (f4 tensor 26)^F4        = {d_5226.get(zero, 0)}          (needed: 0)")
s2_52 = F4.decompose(sym_power(W52, 2))
print(f"    [Sym^2(f4) : V(w4)=26]   = {s2_52.get(fw[3], 0)}          (needed: 0)")
assert d_5226.get(zero, 0) == 0 and s2_52.get(fw[3], 0) == 0

# ============================================================ Kac-Walton at k = 9
# comarks of F4 in Bourbaki labelling: a^vee = (2,3,2,1), h^vee = 1 + sum = 9.
COMARKS = (2, 3, 2, 1)
print("\n--- level of every constituent of 26 tensor 26 (Kac-Walton input) ---")
t2626 = F4.decompose(tensor(wtmult(W26), wtmult(W26)))
maxlev = 0
for lam, mult in sorted(t2626.items(), key=lambda kv: F4.dim_of(kv[0])):
    lab = F4.label(lam)
    lev = sum(a * b for a, b in zip(lab, COMARKS))
    maxlev = max(maxlev, lev)
    print(f"    {str(lab):<14} dim {F4.dim_of(lam):<5} x{mult}   level {lev}")
print(f"    maximal level occurring = {maxlev};  WZW level k = 9, k + h^vee = 18")
print(f"    every (lam+rho, theta^vee) = level + 8 <= {maxlev + 8} < 18, so lam+rho is")
print( "    interior to the level-18 alcove: no affine reflection contributes.")
assert maxlev == 2
assert t2626.get(fw[3], 0) == 1
print(f"    N^(9) w4_{{w4 w4}} = T^w4_{{w4 w4}} = {t2626.get(fw[3], 0)}")

# ============================================================ E6, and kappa = 1
half = lambda *sg: tuple(sg)          # doubled coordinates: entries are +-1
E6simple = [
    (1, -1, -1, -1, -1, -1, -1, 1),   # alpha_1 = (e1-e2-...-e7+e8)/2, doubled
    (2, 2, 0, 0, 0, 0, 0, 0),         # alpha_2 = e1+e2
    (-2, 2, 0, 0, 0, 0, 0, 0),        # alpha_3 = e2-e1
    (0, -2, 2, 0, 0, 0, 0, 0),        # alpha_4 = e3-e2
    (0, 0, -2, 2, 0, 0, 0, 0),        # alpha_5 = e4-e3
    (0, 0, 0, -2, 2, 0, 0, 0),        # alpha_6 = e5-e4
]
E6 = RootSystem("E6", E6simple, dim=8)
print(f"\nE6: {len(E6.roots)} roots, |W| = {E6.order()}")
assert len(E6.roots) == 72 and E6.order() == 51840
fw6 = E6.fundamental_weights()
print("    fundamental weights / dimensions:")
for i, w in enumerate(fw6, 1):
    print(f"      omega_{i}   dim = {E6.dim_of(w)}")
dims6 = [E6.dim_of(w) for w in fw6]
assert 27 in dims6 and 78 in dims6
i27 = dims6.index(27)
c27, cadj6 = E6.casimir(fw6[i27]), E6.casimir(fw6[dims6.index(78)])
print("\n--- E6 Casimir data (roots normalised to squared length 2) ---")
print(f"    C_2(27) = {c27}      C_2(adjoint) = {cadj6}   (2 h^vee = 24)")
idx27 = Fraction(27) * c27 / 78
print(f"    tr_27(ab) = x <a,b> with x = dim * C_2 / dim g = {idx27}")
assert cadj6 == 24 and c27 == Fraction(52, 3) and idx27 == 6
print(f"    c_e6(6) = 6*78/(6+12) = {Fraction(6 * 78, 18)};  c_e6(-3) = {Fraction(-3 * 78, 9)}")
assert Fraction(6 * 78, 18) == 26 and Fraction(-3 * 78, 9) == -26

# --- the normalisation constant kappa of the invariant form on the 26 --------
# Write <L_x, L_y> = kappa q(x,y).  The e6-Casimir on J splits as
#     C_2^{e6} = C_{f4} + (1/kappa) sum_j L_{e_j} L_{e_j},
# with {e_j} q-orthonormal.  On the line R1 the first term is 0, because
# derivations kill the unit, and sum_j e_j o e_j = (26/3) 1 (albert.py):
kappa = Fraction(26, 3) / c27
print("\n--- the constant kappa ---")
print(f"    on R1 :  C_2(27) = (26/3)/kappa   =>  kappa = {kappa}")
print(f"    on V  :  C_2(27) =? C_2^{{f4}}(26) + (8/3)/kappa = "
      f"{c26} + {Fraction(8, 3) / kappa} = {c26 + Fraction(8, 3) / kappa}")
assert kappa == Fraction(1, 2)
assert c26 + Fraction(8, 3) / kappa == c27       # embedding index of F4 in E6 is 1
print("    consistent, and the agreement is the statement that F4 sits in E6")
print("    with embedding index 1 (as the level-preserving conformal embedding needs).")
print(f"    So <L_x, L_y> = (1/2) q(x,y), and the level-k mode coefficient")
print(f"    (1/2)(k*kappa + 3)(2 k*kappa + 3) = (k+6)(k+3)/4:")
for k in (-3, 3, 6, 9):
    print(f"        k = {k:>3} ->  {Fraction((k + 6) * (k + 3), 4)}")
assert Fraction((6 + 6) * (6 + 3), 4) == 27 and (-3 + 3) == 0

# ============================================================ dimensions in the ladder
def dim_from_roots(simple):
    """|roots| + rank, the roots generated from the simple ones by reflection."""
    roots = set(simple) | {neg(a) for a in simple}
    while True:
        new = {tuple(int(x - Fraction(2 * dot(v, a), dot(a, a)) * y) for x, y in zip(v, a))
               for v in roots for a in simple} - roots
        if not new: return len(roots) + len(simple)
        roots |= new

def unit(n, i, s=1): return tuple(s if j == i else 0 for j in range(n))
def chain(n): return [sub(unit(n, i), unit(n, i + 1)) for i in range(n - 1)]
def D_type(n): return chain(n) + [add(unit(n, n - 2), unit(n, n - 1))]
def B_type(n): return chain(n) + [unit(n, n - 1)]
def C_type(n): return chain(n) + [unit(n, n - 1, 2)]

print("\n--- so(V_A)/Der H_3(A), dimensions from root counts ---")
ladder = {}
for A, dimV, so_, der in (("R", 5, B_type(2), chain(2)), ("C", 8, D_type(4), chain(3)),
                          ("H", 14, D_type(7), C_type(3)), ("O", 26, D_type(13), F4.simple)):
    ds, dd = dim_from_roots(so_), dim_from_roots(der)
    assert ds == dimV * (dimV - 1) // 2
    ladder[A] = [dimV, ds, dd, ds - dd]
    print(f"    {A}: dim V = {dimV:<3} dim so = {ds:<4} dim Der = {dd:<3} quotient = {ds - dd}")
assert [v[3] for v in ladder.values()] == [7, 20, 70, 273]
RESULTS["ladder"] = ladder

RESULTS["E6"] = {"C2_27": str(c27), "trace_index_27": str(idx27),
                 "C2_adjoint": str(cadj6), "kappa": str(kappa)}
RESULTS["kac_walton"] = {"max_level_in_26x26": maxlev,
                         "N_9_w4_w4_w4": t2626.get(fw[3], 0)}

meta = {"python": sys.version.split()[0], "platform": platform.platform(),
        "script_sha256": hashlib.sha256(open(__file__, "rb").read()).hexdigest()}
RESULTS["_meta"] = meta
with open("results.json", "w") as f:
    json.dump(RESULTS, f, indent=1)
print(f"\nscript sha256 = {meta['script_sha256']}")
print("wrote results.json")
