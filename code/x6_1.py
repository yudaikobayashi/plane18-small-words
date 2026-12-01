import sys; sys.path.insert(0,'.')
import networkx as nx
from biglp import build, show
found=[]
for seed in range(20000):
    G=nx.random_regular_graph(4,9,seed=seed)
    if not any(nx.is_isomorphic(G,H) for H in found): found.append(G)
print('graphs',len(found),flush=True)
for gi,G in enumerate(found):
    E=list(G.edges())
    big=[frozenset(k for k,e in enumerate(E) if v in e) for v in range(9)]+[frozenset(range(18,24))]
    r,t=build(big); print('graph',gi,'types',len(t),flush=True); show(r,t)
