#!/usr/bin/env python3
"""Independent implementations of selected identities, not a formal verifier."""
import itertools as it
import json
import math
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp, quad

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(130032)
out = {}

def entropy(xs):
    a = list(xs)
    if not a: return 0.0
    counts = np.array(list(Counter(a).values()))
    p = counts / len(a)
    return float(-np.sum(p * np.log2(p)))

def conditional(y, z):
    return entropy(list(zip(y, z))) - entropy(z)

def projector(blocks):
    m = sum(map(len, blocks))
    s = np.zeros((m, len(blocks)))
    for j, b in enumerate(blocks):
        s[list(b), j] = 1 / math.sqrt(len(b))
    return s @ s.T

# Recompute the four-vertex witness from enumerated samples and matrix products.
A, B = ((0,1,2),(3,)), ((0,1),(2,3))
pa, pb = projector(A), projector(B)
xs = list(it.product((-1,1), repeat=4))
ys = [[x[3] for x in xs], [x[0]*x[1] for x in xs]]
def code(x, blocks): return tuple(sum(x[i] for i in b) for b in blocks)
def ranks(blocks):
    edges = [(0,1),(1,2),(0,2),(2,3)]
    owner = {v:j for j,b in enumerate(blocks) for v in b}
    m = sum(owner[u] != owner[v] for u,v in edges)
    return m-len(blocks)+1
fine_rank = 4-4+1
J = np.zeros((2,2))
for s, L in enumerate((pa,pb)):
    for f, (blocks, p) in enumerate(((A,pa),(B,pb))):
        z = [code(x,blocks) for x in xs]
        J[s,f] = conditional(ys[s],z) + .25*abs(fine_rank-ranks(blocks)) + np.linalg.norm((np.eye(4)-p)@L@p, 'fro')**2
ad = np.min(J, axis=1).mean()
fixed = np.min(J.mean(axis=0))
assert abs(ad-1/8)<1e-12 and abs(fixed-13/36)<1e-12
assert abs(fixed-ad-17/72)<1e-12
out['central_witness'] = dict(losses=J.tolist(), adaptive=float(ad), fixed=float(fixed), gap=float(fixed-ad))

# Integer-valued losses permit exact checks of ties and strictness.
for _ in range(4000):
    a = rng.integers(0,8,size=(4,5))
    m = a.min(axis=1)
    gap = int(a.sum(axis=0).min()-m.sum())
    common = np.any(np.all(a==m[:,None],axis=0))
    assert (gap==0)==common and gap>=0
    noise=rng.uniform(-.1,.1,size=a.shape)
    estimated = (a+noise).argmin(axis=1)
    regret = np.mean(a[np.arange(4),estimated]-m)
    assert regret <= .2+1e-12
out['finite_selection'] = dict(random_integer_tables=4000, uniform_error=.1)

def connected(n, edges, vertices=None):
    vertices = set(range(n)) if vertices is None else set(vertices)
    if not vertices: return False
    reached={next(iter(vertices))}
    while True:
        nxt = reached | {v for u,v in edges if u in reached and v in vertices} | {u for u,v in edges if v in reached and u in vertices}
        if nxt==reached: return reached==vertices
        reached=nxt

def partitions(n):
    def rec(i, blocks):
        if i==n:
            yield [tuple(b) for b in blocks]
            return
        for b in blocks:
            b.append(i)
            yield from rec(i+1, blocks)
            b.pop()
        blocks.append([i])
        yield from rec(i+1, blocks)
        blocks.pop()
    yield from rec(0, [])

checked = graphs = 0
for n in range(1,6):
    possible=list(it.combinations(range(n),2))
    parts=list(partitions(n))
    for mask in range(1<<len(possible)):
        edges=[e for j,e in enumerate(possible) if (mask>>j)&1]
        if not connected(n,edges): continue
        graphs+=1
        for blocks in parts:
            if not all(connected(n,edges,b) for b in blocks): continue
            owner={v:j for j,b in enumerate(blocks) for v in b}
            external=[(owner[u],owner[v]) for u,v in edges if owner[u]!=owner[v]]
            # Count parallel quotient edges separately.
            before=len(edges)-n+1
            after=len(external)-len(blocks)+1
            internal=sum(sum(u in b and v in b for u,v in edges)-len(b)+1 for b in blocks)
            assert before-after==internal and internal>=0
            checked+=1
out['graph_contraction'] = dict(connected_simple_graphs=graphs, connected_partitions=checked, max_vertices=5)

# Orthogonal projection residual and semigroup error bound, independently evaluated.
worst_semigroup_ratio=0.0
worst_rank_error=0.0
for _ in range(250):
    d=int(rng.integers(3,10)); k=int(rng.integers(1,d))
    S=np.linalg.qr(rng.normal(size=(d,k)))[0]
    M=rng.normal(size=(d,d)); L=M.T@M
    P=S@S.T; Lc=S.T@L@S; R=(np.eye(d)-P)@L@S
    err=np.linalg.norm(R.T@R-(S.T@L@L@S-Lc@Lc))
    worst_rank_error=max(worst_rank_error,float(err))
    assert err<1e-8
    t=float(rng.uniform(.01,2))
    delta=np.linalg.norm(expm(-t*L)@S-S@expm(-t*Lc),2)
    bound=t*np.linalg.norm(R,2)
    assert delta<=bound+1e-10
    worst_semigroup_ratio=max(worst_semigroup_ratio,float(delta/bound))
out['linear_leakage'] = dict(trials=250, max_identity_error=worst_rank_error, max_bound_ratio=worst_semigroup_ratio)

# Rank/orientation inequality for unequal local dimensions in a common ambient space.
for _ in range(500):
    d=10
    a,b=map(int,rng.integers(1,d+1,size=2))
    U=np.linalg.qr(rng.normal(size=(d,a)))[0]
    V=np.linalg.qr(rng.normal(size=(d,b)))[0]
    delta=np.linalg.norm(U@U.T-V@V.T,'fro')**2/(a+b)
    rhs=(a+b-2*np.linalg.norm(U.T@V,'fro')**2)/(a+b)
    assert abs(delta-rhs)<1e-12
    assert abs(a-b)/(a+b)-1e-12<=delta<=1+1e-12
out['rank_orientation'] = dict(trials=500, common_ambient_dimension=10)

# Nonlinear dissipative field, lifted coarse trajectory and integrated residual.
S=np.linalg.qr(rng.normal(size=(5,2)))[0]; P=S@S.T
lam=np.array([.5,1.,1.5,2.,2.5])
def F(x): return -lam*x**3
def f(t,z): return S.T@F(S@z)
x0=S@np.array([.7,-.4])+np.array([.1,-.1,.05,0,.02])
z0=S.T@x0
times=np.linspace(0,1,31)
x=solve_ivp(lambda t,x:F(x),(0,1),x0,t_eval=times,rtol=1e-10,atol=1e-12,dense_output=True)
z=solve_ivp(f,(0,1),z0,t_eval=times,rtol=1e-10,atol=1e-12,dense_output=True)
e0=np.linalg.norm(x0-S@z0)
for t in times:
    err=np.linalg.norm(x.sol(t)-S@z.sol(t))
    integ=quad(lambda u:np.linalg.norm((np.eye(5)-P)@F(S@z.sol(u))),0,t,epsabs=1e-10)[0]
    assert err<=e0+integ+1e-8
out['nonlinear_leakage'] = dict(time_points=len(times), one_sided_lipschitz=0, solver='scipy.solve_ivp')

# XOR/parity: equal pair marginals, different full joint information.
for n in range(3,10):
    x=list(it.product((0,1),repeat=n))
    even=[v for v in x if sum(v)%2==0]
    for i,j in it.combinations(range(n),2):
        assert abs(entropy([(v[i],v[j]) for v in even])-2)<1e-12
    assert abs(entropy(even)-(n-1))<1e-12
out['parity_marginals'] = dict(dimensions_tested=list(range(3,10)))

# Fixed feature maps define PSD Gram matrices even with heterogeneous input labels.
phi=rng.normal(size=(20,7)); gram=phi@phi.T
minimum=float(np.linalg.eigvalsh(gram).min())
assert minimum>=-1e-10
out['kernel_gram'] = dict(inputs=20, features=7, minimum_eigenvalue=minimum)
out['scope'] = 'Selected finite numerical and exhaustive checks; not a proof of all manuscript statements or external peer review.'
dest=ROOT/'validation'/'outputs'/'audit_rev13.json'
dest.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
