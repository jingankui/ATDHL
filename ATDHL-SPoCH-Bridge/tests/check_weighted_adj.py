#!/usr/bin/env python3
"""Sanity checker for the PBBS/GBBS weighted adjacency file exported by the bridge."""
import sys
from pathlib import Path

def check(path):
    tokens=Path(path).read_text(encoding='ascii').split()
    assert tokens[0]=='WeightedAdjacencyGraph'
    n,m=map(int,tokens[1:3])
    assert len(tokens)==3+n+2*m,(len(tokens),3+n+2*m)
    offset=list(map(int,tokens[3:3+n]))
    dest=list(map(int,tokens[3+n:3+n+m]))
    weights=list(map(int,tokens[3+n+m:]))
    assert offset[0]==0 and all(x<=y for x,y in zip(offset,offset[1:]))
    assert all(0<=v<n for v in dest)
    assert all(w>0 for w in weights)
    arcs={}
    for u in range(n):
        for j in range(offset[u],offset[u+1] if u<n-1 else m):
            arcs[u,dest[j]]=weights[j]
    assert len(arcs)==m,'Duplicate directed arc in exported graph'
    assert all(arcs.get((v,u))==w for (u,v),w in arcs.items()),'Asymmetric graph'
    print('PASS', path, 'vertices=',n,'directed_arcs=',m,'undirected_edges=',m//2)
if __name__=='__main__':
    check(sys.argv[1])
