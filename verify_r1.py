"""Constructive checks for leaf-preserving edge-rotation stability of trees.

Requires NetworkX. All computations are exact; finite tests are not proofs.
Run: python verify_r1.py --trees-up-to 15 --exact-up-to 15
"""
import argparse
from collections import deque, Counter
from itertools import combinations
import networkx as nx


def h(s,n): return s*(n-s)


def greedy(n,p,c): return sum(h(s,n) for s in range(c,n,p))


def profile(T):
    ecc=nx.eccentricity(T)
    centers=[v for v,e in ecc.items() if e==min(ecc.values())]
    d=nx.multi_source_dijkstra_path_length(T,centers)
    counts=Counter(d.values()); layers=[counts[i] for i in range(max(d.values())+1)]
    S=[sum(layers[:i+1]) for i in range(len(layers))]
    return centers,layers,S


def leafcount(T): return sum(deg==1 for _,deg in T.degree())


def extremal(T,p):
    n=len(T); C,layers,S=profile(T); q,r=divmod(n-1,p)
    expected=([2]+[p]*q if r==1 else [1]+[p]*q+([r] if r else []))
    return layers==expected and leafcount(T)==p


def make_arms(left,right=None):
    T=nx.Graph(); T.add_node(0)
    groups=[left]
    if right is not None: T.add_edge(0,1); groups.append(right)
    v=len(groups)
    for root,ls in enumerate(groups):
        for l in ls:
            par=root
            for _ in range(l): T.add_edge(par,v);par=v;v+=1
    return T


def target(n,p):
    q,r=divmod(n-1,p)
    assert r!=1
    return make_arms([q+1]*r+[q]*(p-r))


def double_distance_formula(groups,Q):
    a,b=map(len,groups)
    if a==b: return a-1
    small=groups[0] if a<b else groups[1]
    return min(a,b)-1+int(not any(len(arm)==Q for arm in small))


def transform(T):
    """Return transformed tree and counts, retaining original vertex labels."""
    H=T.copy();n=len(H);p=leafcount(H)
    C,layers,S=profile(H);c=len(C);q,r=divmod(n-1,p);Q,R=divmod(n-c,p)
    D=sum(min(s+p,n)-v for s,v in zip(S,S[1:])); A=Q*p-sum(layers[1:Q+1]);
    E=n-(S[Q+1] if Q+1<len(S) else n)
    assert Q>=1 and len(layers)>Q and A<=D and E<=D
    parent={v:None for v in C};root={v:v for v in C};children={v:[] for v in H};todo=deque(C)
    while todo:
        v=todo.popleft()
        for w in H[v]:
            if w not in parent:
                parent[w]=v;root[w]=root[v];children[v].append(w);todo.append(w)
    moves=0
    def replace(a,b,x,y):
        nonlocal moves
        assert H.has_edge(a,b) and not H.has_edge(x,y)
        assert len({a,b} & {x,y}) == 1  # Edge rotation, not an arbitrary replacement.
        H.remove_edge(a,b);H.add_edge(x,y);moves+=1
        assert nx.is_tree(H) and len(H)==n and leafcount(H)==p
    # Fix a continuation per noncentral internal vertex before any edits.
    for v in T:
        if v not in C:
            for w in children[v][1:]: replace(v,w,root[v],w)
    assert moves==p-layers[1] <=D
    groups=[]
    for v in C:
        arms=[]
        for w in H[v]:
            if w in C: continue
            arm=[w];par=v
            while H.degree(arm[-1])>1:
                nxt=[x for x in H[arm[-1]] if x!=par];assert len(nxt)==1
                par=arm[-1];arm.append(nxt[0])
            arms.append(arm)
        groups.append(arms)
    arms=[a for group in groups for a in group]; assert len(arms)==p
    short=sum(max(Q-len(a),0) for a in arms)
    long=sum(max(len(a)-Q-1,0) for a in arms)
    assert short<=A and long<=E
    def transfer(donor,recipient):
        assert len(donor)>1 and recipient
        tip=donor.pop(); replace(donor[-1],tip,recipient[-1],tip);recipient.append(tip)
    before=moves
    while True:
        s=next((a for a in arms if len(a)<Q),None)
        l=next((a for a in arms if len(a)>Q+1),None)
        if s is None and l is None: break
        if s is not None and l is not None: transfer(l,s)
        elif s is not None:
            d=next(a for a in arms if len(a)>Q);transfer(d,s)
        else:
            t=next(a for a in arms if len(a)<Q+1);transfer(l,t)
    assert moves-before==max(short,long)<=D
    center_cost=0;predicted=None
    if c==2 and r!=1:
        predicted=double_distance_formula(groups,Q)
        # When equal sizes, choose a side with a short arm. Otherwise choose smaller.
        if len(groups[0])==len(groups[1]):
            i=next(i for i in (0,1) if any(len(a)==Q for a in groups[i]))
        else: i=min((0,1),key=lambda j:len(groups[j]))
        j=1-i; small=groups[i];other=groups[j];before=moves
        selected=next((a for a in small if len(a)==Q),small[0])
        for arm in small:
            if arm is not selected: replace(C[i],arm[0],C[j],arm[0]);other.append(arm)
        selected.insert(0,C[i]);other.append(selected)
        if len(selected)>Q+1:
            short_arm=next(a for a in other if len(a)==Q);transfer(selected,short_arm)
        center_cost=moves-before
        assert center_cost==predicted<=(p-1)//2
    assert extremal(H,p)
    assert moves<=D+p-layers[1]+((p-1)//2 if c==2 and r!=1 else 0)
    old={frozenset(e) for e in T.edges()};new={frozenset(e) for e in H.edges()}
    assert len(old-new)<=moves
    return H,moves,D,c,r,center_cost,predicted,S


def tree_code(T):
    def rooted(v,parent): return '('+''.join(sorted(rooted(w,v) for w in T[v] if w!=parent))+')'
    # Canonical unrooted encoding: root at either center, take minimum.
    return min(rooted(v,None) for v in nx.center(T))


def signatures(T,k):
    ed=list(T.edges());G=T.copy()
    out=set()
    for removed in combinations(ed,k):
        G.remove_edges_from(removed)
        out.add(tuple(sorted(tree_code(G.subgraph(V)) for V in nx.connected_components(G))))
        G.add_edges_from(removed)
    return out


def exact_distance(T,U,upper):
    # Removing k edges from each gives isomorphic forests iff an alignment
    # with at least n-1-k shared edges exists. No heuristic hashes are used.
    for k in range(upper+1):
        if signatures(T,k)&signatures(U,k): return k
    raise AssertionError('no alignment within claimed upper bound')


def run(trees_up_to=15, exact_up_to=15):
    if not __debug__: raise RuntimeError('Run without -O')
    if min(trees_up_to, exact_up_to) < 3: raise ValueError('Both maxima must be at least 3')
    stats=Counter()
    for n in range(3,trees_up_to+1):
        for T in nx.nonisomorphic_trees(n):
            p=leafcount(T);H,moves,D,c,r,cost,pred,S=transform(T)
            gap=sum(h(s,n) for s in S[:-1])-min(greedy(n,p,1),greedy(n,p,2))
            stats['trees']+=1
            if D: stats['positive_deficiency']+=1
            if c==2 and r!=1:
                stats['center_conversion']+=1
                if D==0:
                    stats['greedy_wrong_center']+=1
                    if n<=exact_up_to:
                        assert exact_distance(T,target(n,p),pred)==pred
                        stats['exact_distance_checks']+=1
            if gap==1:
                assert n==2*p and p>=3 and D==1 and c==1 and moves==1
                stats['unit_gap_trees']+=1
            if n==2*p and p>=3 and c==1:
                C,lay,_=profile(T)
                if lay==[1,p-1,p]: assert gap==1
    # Infinite families: test a finite sample of their parameter values.
    for p in range(4,101):
        a=p//2;b=p-a
        T=make_arms([2]+[1]*(a-1),[2]+[1]*(b-1))
        H,moves,D,c,r,cost,pred,S=transform(T); n=len(T)
        assert n==p+4 and c==2 and D==0 and pred==a-1
        assert sum(h(s,n) for s in S[:-1])-min(greedy(n,p,1),greedy(n,p,2))==2
        assert p-max(dict(T.degree()).values())==pred
        stats['fixed_gap_obstruction_parameters']+=1
    for p in range(3,102,2):
        a=p//2;b=p-a
        T=make_arms([2]*a,[1]+[2]*(b-1))
        H,moves,D,c,r,cost,pred,S=transform(T)
        assert len(T)==2*p+1 and c==2 and r==0 and D==0 and pred==a
        stats['sharp_odd_center_penalty_parameters']+=1
    # Sharp coefficient 2: t branching cherries and t length-three arms.
    for t in range(3,31):
        T=nx.Graph();T.add_node(0);v=1
        for _ in range(t):
            T.add_edges_from([(0,v),(v,v+1),(v,v+2)]);v+=3
        for _ in range(t):
            T.add_edges_from([(0,v),(v,v+1),(v+1,v+2)]);v+=3
        H,moves,D,c,r,cost,pred,S=transform(T)
        assert (len(T),leafcount(T),c,r,D,moves)==(6*t+1,3*t,1,0,t,2*t)
        assert T.degree(0)==2*t and max(T.degree(v) for v in T if v!=0)==3
        stats['sharp_coefficient_parameters']+=1
    return '\n'.join(['PASS: finite constructive verification (not a proof)',
        f'Tree order limit: {trees_up_to}; independent exact distance order limit: {exact_up_to}']
        + [f'{k}: {v}' for k,v in stats.items()]) + '\n'

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--trees-up-to',type=int,default=15)
    ap.add_argument('--exact-up-to',type=int,default=15)
    args=ap.parse_args()
    print(run(args.trees_up_to,args.exact_up_to),end='')

if __name__=='__main__': main()
