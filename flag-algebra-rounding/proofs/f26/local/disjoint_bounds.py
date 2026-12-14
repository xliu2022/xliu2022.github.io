from free_bounds import *
def disjoint(ppms):
    data=defaultdict(dict)
    for line in (HERE/'F26-disjoint.tsv').read_text().splitlines():
        a=list(map(int,line.split()));data[tuple(a[:4])][tuple(a[4:14])]=a[14]
    ns=sorted(set(n for rr in data.values() for n in rr));G,_=tensors(ns,2)
    w=np.array([[r.get(n,0) for n in ns] for r in data.values()],dtype='int64')
    assert int(abs(w).sum(axis=1).max())**2*max(int(abs(g).max()) for g in G[1:])<2**63
    sq=[(w*(w@g)).sum(axis=1) for g in G[1:]]
    out={}
    for m in ppms:
        eta=Q(m,10**6);caps={1:Q(0),7:Q(0)}
        for i,(j,*_) in enumerate(data):
            val=Q(int(w[i].sum()),100)+sum(sqrt_up(Q(int(z[i]),factorial(h)**2*10**(4-h))*eta**h) for h,z in enumerate(sq,1))
            caps[j]=max(caps[j],val)
        out[m]={('missing' if j==7 else 'extra'):str(Q(ceil(val*10**8),10**8)) for j,val in caps.items()}
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);a=p.parse_args();o=disjoint([0,10,16,30,50,75,100,200,300,647]);print(o)
    if a.out:a.out.write_text(json.dumps(o,indent=2)+'\n')
