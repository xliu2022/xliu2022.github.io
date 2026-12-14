"""Exact quartic pair margin and conditional first-layer repair bounds."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json,sys
def square_certificate(C,slope):
    # Twice the matrix of C_2(z)+slope*sum(z_i^2), restricted to z perpendicular to 1.
    A=[[0 for i in range(27)] for j in range(27)]
    for (i,j),v in C.items():A[i][j]+=v;A[j][i]+=v
    for i in range(27):A[i][i]+=2*slope
    M=[[A[i][j]-A[i][26]-A[26][j]+A[26][26] for j in range(26)] for i in range(26)]
    # Fraction-free symmetric Gaussian elimination. Successive leading minors are positive.
    pivots=[];previous=1
    for i in range(26):
        pivot=M[i][i];assert pivot>0;pivots.append(pivot)
        for a in range(i+1,26):
            for b in range(i+1,26):
                val=M[a][b]*pivot-M[a][i]*M[i][b];assert val%previous==0
                M[a][b]=val//previous
        previous=pivot
    return pivots
def expand(path,slope):
    table=[Counter() for d in range(5)]
    for line in path.read_text().splitlines():
        *cols,c=map(int,line.split())
        for d in range(5):
            for idx in combinations(range(4),d):table[d][tuple(cols[i] for i in idx)]+=c
    med=sorted(table[1][(i,)] for i in range(27))[13]
    for i in range(27):table[1][(i,)]-=med
    pivots=square_certificate(table[2],slope)
    return [table[0][()],sum(map(abs,table[1].values())),27*slope,sum(map(abs,table[3].values())),sum(map(abs,table[4].values()))],pivots
def local(path):
    out={}
    for line in path.read_text().splitlines():
        key,*a=line.split()
        if key=='type':row=out[a[0]]={};continue
        if key in ('endpoint','witness-end','witness-couple'):key+=a.pop(0)
        row[key]=list(map(int,a))
    return out
def summary(p,l):
    out={};co=local(l)
    for k,slope in [('missing',1080),('extra',1100)]:
        a,piv=expand(p.with_name(p.name+'-'+k+'.tsv'),slope);item=co[k]
        A=F(max(max(item['endpoint0']),max(item['endpoint1'])),360360*27**3);B=F(max(item['satellites']),360360*27**2)
        N=sum(item['witnesses'])
        I=max(i+j for i,j in zip(item['witness-end0'],item['witness-end1']))
        J=max(i+j for i,j in zip(item['witness-couple0'],item['witness-couple1']))
        out[k]={'quartic':a,'quadratic_leading_minors':piv,'A':str(A),'B':str(B),'witness_count':N,'max_extensions_one_colour':I,'max_extensions_pair_colours':J}
    cases=[]
    for eps in [F(0),F(1,200),F(1,400),F(1,1000)]:
        r=27*eps
        gamma=[(a[0]-sum(a[i]*r**i for i in range(1,5)))/27**4 for a in [out[k]['quartic'] for k in ('missing','extra')]]
        A=max(F(d['A']) for d in out.values())*(1+r)**3;B=max(F(d['B']) for d in out.values())*(1+r)**2
        eta=min(gamma)/(A+B/4)
        cases.append(dict(epsilon=str(eps),gamma=list(map(str,gamma)),A=str(A),B=str(B),sufficient_Dmax=str(eta)))
    out['cases']=cases
    return out
if __name__=='__main__':
    p,l=map(Path,sys.argv[1:3]);v=summary(p,l)
    if len(sys.argv)>3:Path(sys.argv[3]).write_text(json.dumps(v,indent=2)+'\n')
    for row in v['cases']:print(row['epsilon'],[float(F(s)) for s in row['gamma']],float(F(row['sufficient_Dmax'])))
