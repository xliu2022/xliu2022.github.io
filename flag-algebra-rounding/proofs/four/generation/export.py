"""Write the portable JSON certificate, including the rational preconditioner."""
import pickle
import numpy as np
from model import load
import gzip,json
def main():
 d,b=load();gs=[bytes(g).decode() for g in d['graphs']]
 bas=pickle.load(open('kernels.pkl','rb'));fs=pickle.load(open('factors.pkl','rb'))
 c=np.load('choice.npz');rel=np.load('relations.npy')
 blocks=[]
 for v in b:
    den,free,E=bas[v.t]
    if not len(free):continue
    k,L=fs[v.t];erows=[]
    for row in E:
        live=np.flatnonzero(row.any(axis=1))
        erows.append([[int(j),*map(int,row[j])] for j in live])
    blocks.append(dict(tag=v.t,codes=v.codes.tolist(),den=den,E=erows,margin_exponent=k,
                       factor=[row[:i+1].tolist() for i,row in enumerate(L)]))
 order=np.r_[c['hosts'],c['tail']]
 V=np.rint(c['V']*(2**40)).astype(np.int64)
 cert=dict(graphs=gs,blocks=blocks,sharp=order.tolist(),relations=rel[order].tolist(),directions=c['directions'].tolist(),inverse=V.tolist())
 with gzip.GzipFile('certificate.json.gz','wb',compresslevel=6,mtime=0) as f:f.write(json.dumps(cert,separators=(',',':')).encode())
if __name__=='__main__':main()
