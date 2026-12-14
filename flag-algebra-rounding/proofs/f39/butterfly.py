"""Extract a joint butterfly/F39 bound from the published exact butterfly certificate."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from pathlib import Path
import argparse, json, os, subprocess, tempfile
import numpy as np

ROOT=Path(__file__).resolve().parent
OLD=ROOT
from gram import induced, slacks


def graph_masks(n):
    path=OLD/('hosts.g6' if n==8 else f'h{n}.g6')
    return np.array([sum(((g[1+j//6]-63)>>(5-j%6)&1)<<j
                         for j in range(comb(n,2))) for g in path.read_bytes().splitlines()])


def raise_joint_bound(scores, table, seven_graphs):
    """Lift the rational seven-point inequality. A negative graph has a negative deletion."""
    def bitgraph(mask,n):
        return tuple(frozenset(j for j in range(n) if i!=j and
                     (mask>>(comb(max(i,j),2)+min(i,j)))&1) for i in range(n))
    def isomorphic(G,H):
        # Try every degree-preserving bijection, checking each new pair.
        order=sorted(range(len(G)),key=lambda i:-len(G[i]))
        assigned={}
        def search(k):
            if k==len(G):return True
            i=order[k]
            for j in range(len(H)):
                if len(G[i])!=len(H[j]) or j in assigned.values():continue
                if any((u in G[i])!=(v in H[j]) for u,v in assigned.items()):continue
                assigned[i]=j
                if search(k+1):return True
                del assigned[i]
            return False
        return search(0)
    parents=[int(seven_graphs[i]) for i in np.flatnonzero(scores<0)]
    sizes=[len(parents)]
    for n in range(8,14):
        m=n-1
        children=[]
        by_degrees={}
        rows=np.arange(1<<m,dtype='i8')
        for base in parents:
            total=sum(int(scores[table[induced(base,t)]]) for t in combinations(range(m),7))
            values=np.full(len(rows),total,dtype='i8')
            for t in combinations(range(m),6):
                pattern=sum(((rows>>v)&1)<<i for i,v in enumerate(t))
                lifted=induced(base,t)+(pattern<<15)
                values+=scores[table[lifted]]
            for pat in np.flatnonzero(values<0):
                child=base+(int(pat)<<comb(m,2))
                graph=bitgraph(child,n)
                key=tuple(sorted(map(len,graph)))
                reps=by_degrees.setdefault(key,[])
                if not any(isomorphic(graph,g) for g in reps):
                    reps.append(graph);children.append(child)
        parents=children;sizes.append(len(parents))
    assert sizes==[5,3,4,2,1,1,0],sizes
    return sizes


def check(directory, cross_check=False):
    tables={}
    exe=directory/'catalog'
    subprocess.run(['g++','-O3','-std=c++17','-fopenmp',str(OLD/'catalog.cpp'),'-o',str(exe)],check=True)
    for n in (5,6,7):
        fn=directory/f'map{n}.bin'
        subprocess.run([exe,str(n),OLD/f'h{n}.g6',fn,directory/f'orbit{n}.txt'],
                       env=dict(os.environ,OMP_NUM_THREADS='8'),check=True)
        tables[n]=np.fromfile(fn,dtype='u2')
    def graph(edges):
        return sum(1<<(comb(max(i,j),2)+min(i,j)) for i,j in edges)
    p7=graph_masks(7)
    target6=tables[6][graph([(0,1),(0,3),(0,4),(0,5),(1,3),(4,5)])]
    target5=tables[5][graph([(0,1),(0,2),(0,3),(0,4),(1,2),(3,4)])]
    hits5=sum((tables[5][induced(p7,t)]==target5).astype('i4') for t in combinations(range(7),5))
    s7=slacks(tables[7],hits5)
    assert len(s7)==1044 and min(s7)>=0
    g8=graph_masks(8)
    hits=sum((tables[6][induced(g8,t)]==target6).astype('i4') for t in combinations(range(8),6))
    raised=sum(s7[tables[7][induced(g8,t)]] for t in combinations(range(8),7))/8
    ans,h=min((s*28/int(c),i) for i,(s,c) in enumerate(zip(raised,hits)) if c)
    assert ans>Q(399,10000)
    g7=graph_masks(7)
    hits6=sum((tables[6][induced(g7,t)]==target6).astype('i8') for t in combinations(range(7),6))
    # Seven times six times 10^8 times (slack - density(F39)/6).
    floor=np.array([int(q*10**8) for q in s7],dtype='i8')
    assert np.all(floor>=0) and floor.max()<10**9
    seven_scores=42*floor-10**8*hits6
    assert int(np.max(abs(seven_scores)))*comb(13,7)<2**63
    counts=raise_joint_bound(seven_scores,tables[7],g7)
    if cross_check:
        path=directory/'joint-scores.bin';seven_scores.astype(np.int64).tofile(path)
        gallery=directory/'gallery.bin';g7.astype(np.uint32).tofile(gallery)
        second=directory/'lift'
        subprocess.run(['g++','-O3','-std=c++17',str(ROOT/'lift.cpp'),'-lnauty','-o',second],check=True)
        row=subprocess.check_output([second,directory/'map7.bin',path,gallery],text=True)
        assert list(map(int,row.split()))==counts
    return {'public_bound':'5/32','joint_coefficient_proved':'1/6',
            'negative_classes_orders_7_to_13':counts,'seven_hosts':1044,'eight_hosts':len(g8),
            'coefficient_at_order_eight':str(ans),'minimizing_host':h}


if __name__=='__main__':
    if not __debug__:raise RuntimeError('The verifier needs assertions.')
    p=argparse.ArgumentParser();p.add_argument('--save',type=Path)
    p.add_argument('--cross-check',action='store_true');a=p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:result=check(Path(tmp),a.cross_check)
    print(json.dumps(result,indent=2))
    if a.save:a.save.write_text(json.dumps(result,indent=2)+'\n')
