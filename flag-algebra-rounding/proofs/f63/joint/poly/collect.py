from certify import *
def combined(certs):
 r=prior()+json.loads((certs/'poly.json').read_text())
 # Remove duplicates and loose directions by support tests at all vertices.
 vv=vertices(r)
 keep=[]
 for row in r:
    a,b,c,h=row
    face=[x for x in vv if a*x[0]+b*x[1]+c*x[2]==h]
    if (len(face)>=3 or sum(bool(z)for z in (a,b,c))==1) and row not in keep:keep.append(row)
 assert set(vertices(keep))==set(vv)
 return keep
if __name__=='__main__':
 d=here/'certs'
 audit(root_data())
 rows=combined(d)
 assert rows==json.loads((d/'combined.json').read_text())
 print("Combined support inequalities verified",len(rows))
