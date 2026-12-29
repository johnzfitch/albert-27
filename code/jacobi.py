#!/usr/bin/env python3
"""jacobi.py -- index and nullity of the focal planes AP^2 = G/K in S(V_A), from characters, in exact arithmetic.

On normal sections (K-equivariant maps G -> W) the Jacobi operator is Cas_G - c, and c is the Casimir of
so(V_A)/Der H_3(A), because the normal parts of the ambient Killing fields are Jacobi fields. The script lists every
irreducible G-module with Casimir <= c, with dim Hom_K(U, W_C): below c they count the index, at c the nullity."""
from fractions import Fraction as F
from itertools import product, permutations
from collections import defaultdict
def dot(a, b): return sum(x*y for x, y in zip(a, b))
def half_sum(P): return tuple(sum(F(r[i]) for r in P)/2 for i in range(len(P[0])))
def weyl(P):
    rho = half_sum(P); seen = {rho: 1}; q = [rho]
    while q:
        v = q.pop()
        for a in P:
            u = tuple(x - 2*dot(v, a)/F(dot(a, a))*y for x, y in zip(v, a))
            if u not in seen: seen[u] = -seen[v]; q.append(u)
    return rho, seen
def freud(lam, P):
    rho = half_sum(P); m = {lam: 1}; lvl = {lam}; top = dot(lam, lam) + 2*dot(lam, rho)
    lr = tuple(x + y for x, y in zip(lam, rho)); T = dot(lr, lr)
    simple = [a for a in P if not any(tuple(x + y for x, y in zip(b, c)) == a for b in P for c in P)]
    while lvl:
        nxt = {tuple(x - y for x, y in zip(v, a)) for v in lvl for a in simple}; lvl = set()
        for v in nxt:
            vr = tuple(x + y for x, y in zip(v, rho)); den = T - dot(vr, vr)
            if den <= 0: continue
            s = 0
            for a in P:
                u = tuple(x + y for x, y in zip(v, a))
                while u in m: s += m[u]*dot(u, a); u = tuple(x + y for x, y in zip(u, a))
            if s: m[v] = 2*s/F(den); lvl.add(v)
    return m
def e(n, i, s=1): return tuple(F(s) if j == i else F(0) for j in range(n))
def pm(a, b, s=1): return tuple(x + s*y for x, y in zip(a, b))
E3 = [e(3, i) for i in range(3)]; E4 = [e(4, i) for i in range(4)]
A2 = [pm(E3[i], E3[j], -1) for i in range(3) for j in range(i+1, 3)]
C3 = A2 + [pm(E3[i], E3[j]) for i in range(3) for j in range(i+1, 3)] + [e(3, i, 2) for i in range(3)]
B4 = [pm(E4[i], E4[j], s) for i in range(4) for j in range(i+1, 4) for s in (1, -1)] + E4
F4 = B4 + [(F(1, 2),) + tuple(F(s, 2) for s in t) for t in product((1, -1), repeat=3)]
KC = [A2[0]]; KH = [r for r in C3 if (r[0] == 0) or r == e(3, 0, 2)]
rows = {"C": (A2, KC, pm(E3[0], E3[1], -1), 20, 8), "H": (C3, KH, pm(E3[1], E3[2]), 70, 14), "O": (F4, B4, E4[0], 273, 26)}
for A, (P, K, mu, nul, ind) in rows.items():
    rho = half_sum(P); rk, W = weyl(K); C = lambda l: dot(l, l) + 2*dot(l, rho); cand = []
    rng = [F(i, 6) for i in range(-24, 25)] if A == "C" else [F(i, 2) for i in range(0, 13)]
    N = len(P[0])
    if A == "O": rng = [F(i, 2) for i in range(-1, 9)]
    simple = [a for a in P if not any(pm(b, c) == a for b in P for c in P)]
    it = ((x, y, -x-y) for x in rng for y in rng) if A == "C" else product(rng, repeat=N)
    bound = {"C": 12, "H": 24, "O": 24}[A]
    for l in it:
        if all((2*dot(l, a)/F(dot(a, a))).denominator == 1 and dot(l, a) >= 0 for a in simple) and C(l) <= bound:
            if A == "O" and any((2*x).denominator != 1 for x in l): continue
            cand.append(l)
    I = Nl = 0
    for l in sorted(set(cand), key=C):
        m = freud(l, P); dim = sum(m.values())
        mult = sum(s*m.get(tuple(a + b - c for a, b, c in zip(mu, rk, w)), 0) for w, s in W.items())
        print(f"  {A}: dim {int(dim):4d}  C2 = {str(C(l)):5s} mult of W = {mult}")
        if C(l) < bound: I += mult*dim
        else: Nl += mult*dim
    print(A, "index", I, "nullity", Nl); assert (I, Nl) == (ind, nul)
print("R: SO(3)/O(2), W = weight 2; V_l contains W once iff l >= 2; C2 = l(l+1), Killing fields l = 3 -> index 5, nullity 7")
