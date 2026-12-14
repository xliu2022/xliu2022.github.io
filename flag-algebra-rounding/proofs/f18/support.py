from pathlib import Path
import gzip
root=Path(__file__).resolve().parent
def components(a,S,flip=False):
    todo=set(S);out=[]
    while todo:
        comp={todo.pop()};stack=list(comp)
        while stack:
            y=stack.pop()
            fresh={z for z in todo if (z in a[y])!=flip}
            comp.update(fresh);todo-=fresh;stack.extend(fresh)
        out.append(comp)
    return out
def clique(a,S):
    return all(S-{i}<=a[i] for i in S)
def U(a,S):
    parts=components(a,S,True)
    if len([p for p in parts if len(p)>1])>2 or (len(parts)>2 and sum(len(p)>1 for p in parts)==2):return False
    for p in parts:
        cs=components(a,p)
        if len(cs)>5 or not all(clique(a,c) for c in cs):return False
    return True
def F(a,S):
    cs=components(a,S);big=[c for c in cs if not clique(a,c)]
    return all(U(a,c) for c in big) and len(big)<=2 and len(cs)-len(big)<=5*(2-len(big))
def adj(g):
    a=[set() for i in range(8)]
    for j in range(8):
        for i in range(j):
            k=j*(j-1)//2+i
            if (g[1+k//6]-63)>>(5-k%6)&1:a[i].add(j);a[j].add(i)
    return a
def check_support(tight):
    lines=gzip.decompress((root/'five/slacks.txt.gz').read_bytes()).splitlines()
    S=set(range(8));small=[];large=[]
    for h,line in enumerate(lines):
        g,num=line.split();a=adj(g)
        if U(a,S):small.append(h)
        if F(a,S):large.append(h)
        assert (int(num)==0)==U(a,S),(h,num,U(a,S))
    assert (len(small),len(large))==(83,236) and large==tight
    print('Both sets of zero rows match their entire template supports.')
