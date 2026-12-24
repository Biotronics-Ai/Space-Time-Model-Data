"""Finite flag-complex homology over F2 and reproducible graph controls."""
from itertools import combinations
import numpy as np

def gf2_rank(cols):
    basis={}
    for v in cols:
        v=int(v)
        while v:
            p=v.bit_length()-1
            if p not in basis:
                basis[p]=v
                break
            v ^= basis[p]
    return len(basis)

def components(A):
    unseen=set(range(len(A))); c=0
    while unseen:
        c+=1; stack=[unseen.pop()]
        while stack:
            i=stack.pop()
            neighbors=set(np.flatnonzero(A[i])) & unseen
            unseen-=neighbors; stack.extend(neighbors)
    return c

def invariants(A):
    n=len(A); edges=[(i,j) for i in range(n) for j in range(i+1,n) if A[i,j]]
    ix={e:k for k,e in enumerate(edges)}
    tri=[(i,j,k) for i,j,k in combinations(range(n),3) if A[i,j] and A[i,k] and A[j,k]]
    cols=[(1<<ix[i,j])^(1<<ix[i,k])^(1<<ix[j,k]) for i,j,k in tri]
    c=components(A); rank=gf2_rank(cols)
    tetra=sum(all(A[i,j] for i,j in combinations(q,2)) for q in combinations(range(n),4))
    return dict(n=n,m=len(edges),b0=c,b1=len(edges)-n+c-rank,
                triangles=len(tri),tetra=tetra,rank2=rank)

def adjacency(n,edges):
    A=np.zeros((n,n),dtype=bool)
    for i,j in edges:A[i,j]=A[j,i]=True
    return A
