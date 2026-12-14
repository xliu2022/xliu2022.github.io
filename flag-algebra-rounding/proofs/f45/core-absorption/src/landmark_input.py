import json,sys
from pathlib import Path
from itertools import combinations,permutations
def code(edges,p):
    return sum(1<<(max(p[i],p[j])*(max(p[i],p[j])-1)//2+min(p[i],p[j])) for i,j in edges)
def main(dest):
    family=json.loads((Path(__file__).resolve().parents[1]/'certificates/detector-edges.json').read_text())
    table=bytearray(32768)
    for entry in family.values():
        for p in permutations(range(6)):table[code(entry,p)]=2
    for graph in [[(i,i+1) for i in range(5)],[(0,2),(0,3),(1,2),(1,3),(2,3),(0,4),(3,5)]]:
        for p in permutations(range(6)):
            k=code(graph,p);assert table[k]&2;table[k]|=1
    assert table.count(3)==1080 and len(family)==13
    Path(dest).write_bytes(table)
if __name__=='__main__': main(sys.argv[1])
