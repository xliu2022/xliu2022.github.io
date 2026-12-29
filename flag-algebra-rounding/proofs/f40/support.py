from pathlib import Path
def pullback(s):
 # Vertices with equal closed neighbourhoods can be sent to the same clique.
 def edge(i,j):
    if i==j:return 1
    a,b=sorted((i,j));p=b*(b-1)//2+a
    return (ord(s[1+p//6])-63)>>(5-p%6)&1
 rows=list(dict.fromkeys(tuple(edge(i,j) for j in range(8)) for i in range(8)))
 reps=[next(i for i in range(8) if tuple(edge(i,j) for j in range(8))==row) for row in rows]
 def rec(chosen):
    k=len(chosen)
    if k==len(reps):return True
    for c in range(10 if k else 1):
       if c in chosen:continue
       if all(rows[k][reps[j]]==((c//2-e//2)%5 in [1,4]) for j,e in enumerate(chosen)) and rec(chosen+[c]):return True
    return False
 return rec([])
