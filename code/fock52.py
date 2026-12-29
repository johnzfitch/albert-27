#!/usr/bin/env python3
"""fock52.py -- the F4-invariants of weight at most three in V_{D26}, in exact integer arithmetic.

V_{D26} = L_1(so_52) is the even part of the Fock space of 52 free fermions with the modes psi_{-1/2}, psi_{-3/2}, ...
The fermions form the adjoint module g of F4 (the conformal embedding of L_9(f4)). As F4-modules
   V_1 = L^2 g,   V_2 = L^4 g + g x g,   V_3 = L^6 g + L^3 g x g + g x g + L^2 g .
Multiplicities by the alternating sum [M : V_l] = sum_w sgn(w) m_M(l + rho - w rho)."""
from collections import Counter
from itertools import combinations, product
from math import comb
# F4 roots in doubled orthonormal coordinates: long +-e_i+-e_j, short +-e_i, (+-1+-1+-1+-1)/2
roots=set()
for i,j in combinations(range(4),2):
    for a,b in product((2,-2),repeat=2):
        v=[0]*4; v[i]=a; v[j]=b; roots.add(tuple(v))
for i in range(4):
    for a in (2,-2):
        v=[0]*4; v[i]=a; roots.add(tuple(v))
for s in product((1,-1),repeat=4): roots.add(s)
assert len(roots)==48
add=lambda x,y: tuple(p+q for p,q in zip(x,y)); sub=lambda x,y: tuple(p-q for p,q in zip(x,y))
dot=lambda x,y: sum(p*q for p,q in zip(x,y))
g=Counter(roots); g[(0,0,0,0)]=4
assert sum(g.values())==52
def mul(A,B):
    C=Counter()
    for x,m in A.items():
        for y,n in B.items(): C[add(x,y)]+=m*n
    return C
# exterior powers up to 6
ext=[Counter({(0,0,0,0):1})]+[Counter() for _ in range(6)]
for w,m in g.items():
    for _ in range(m):
        for k in range(6,0,-1):
            for x,c in list(ext[k-1].items()): ext[k][add(x,w)]+=c
for k in range(7): assert sum(ext[k].values())==comb(52,k)
# Weyl group orbit of rho with signs
h=(1000,100,10,1)
pos=[r for r in roots if dot(r,h)>0]; rho2=[sum(r[i] for r in pos) for i in range(4)]   # 2 rho in doubled coordinates
rho=tuple(x//2 for x in rho2); assert all(x%2==0 for x in rho2)
refl=lambda v,r: tuple(x-(2*dot(v,r)*y)//dot(r,r) for x,y in zip(v,r))
def ok(v,r): return (2*dot(v,r))%dot(r,r)==0
simple=[r for r in pos if not any(sub(r,s) in roots and sub(r,s) in set(pos) for s in pos)]
assert len(simple)==4
orb={rho:1}; stack=[rho]
while stack:
    v=stack.pop()
    for r in simple:
        assert ok(v,r); u=refl(v,r)
        if u not in orb: orb[u]=-orb[v]; stack.append(u)
assert len(orb)==1152
def mult(M,lam): return sum(s*M.get(sub(add(lam,rho),w),0) for w,s in orb.items())
theta=max(roots,key=lambda r: dot(r,h)); assert mult(g,theta)==1 and mult(g,(0,0,0,0))==0
z=(0,0,0,0); gg=mul(g,g)
print('dim g, L^2, L^3, L^4, L^6:',52,comb(52,2),comb(52,3),comb(52,4),comb(52,6))
print('[L^k g : 1], k=0..6 :',[mult(ext[k],z) for k in range(7)],'  (the generators of (L g)^F4 have degrees 3, 11, 15, 23)')
print('[L^k g : g], k=0..5 :',[mult(ext[k],theta) for k in range(6)])
V1=ext[2]; inv1=mult(V1,z)
inv2=mult(ext[4],z)+mult(gg,z)
l3g=mult(ext[3],theta)            # Hom_{F4}(1, L^3 g x g) = [L^3 g : g], g is self-dual
inv3=mult(ext[6],z)+l3g+mult(gg,z)+mult(ext[2],z)
print('dim V_1, V_2, V_3 =',comb(52,2),comb(52,4)+52**2,comb(52,6)+comb(52,3)*52+52**2+comb(52,2))
print('dim of F4-invariants in V_1, V_2, V_3 =',inv1,inv2,inv3)
# lattice count of dim V_2, V_3 for D26: q^h coefficient of theta_{D26}/eta^26
N1=2*26*25
p=lambda n: {0:1,1:26,2:26+351,3:26+26*26+comb(28,3)}[n]
nrm4=2*26+2**4*comb(26,4)                       # vectors of norm 4: +-2e_i and +-1 four times
nrm6=2**6*comb(26,6)+4*26*comb(25,2)*2                 # norm 6: six +-1, or one +-2 and two +-1
print('lattice count of dim V_1, V_2, V_3   =',p(1)+N1,p(2)+N1*p(1)+nrm4,p(3)+N1*p(2)+nrm4*p(1)+nrm6)
assert (inv1,inv2,inv3)==(0,1,1)
print('PASS: the only F4-invariant state of weight 3 is dT, so V_{D26} has no F4-invariant weight-three primary')
