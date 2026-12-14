from mixed_bounds import *
def typed(eps):
    out={}
    for (k,j),rr in groups().items():
        if k!=1:continue
        subgroups=defaultdict(dict)
        for (c,pat),g in rr.items():
            wrong=[int(not(LABELS[z]&LABELS[c])) for i,z in enumerate((0,j)) if z!=c and ((pat>>i)&1)!=int(not(LABELS[z]&LABELS[c]))]
            subgroups[tuple(sorted(wrong))][c,pat]=g
        for ty,sub in sorted(subgroups.items()):
            out[('missing' if j==7 else 'extra')+'-' + ''.join('m' if z else 'e' for z in ty)]=estimates(sub,1,j,eps,1)
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);a=p.parse_args()
    o=typed([0,10,16,30,50,75,100,200,300,647]);print('typed single-probe checks complete')
    if a.out:a.out.write_text(json.dumps(o,indent=2)+'\n')
