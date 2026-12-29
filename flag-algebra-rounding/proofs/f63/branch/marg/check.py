from amplify import *
def check(t,folder):
 p=base/folder
 r=json.loads((p/'poly.json').read_text())
 assert len(r)=={'run1':12,'run2':14}[folder]
 for i,line in enumerate(r):
    f=np.load(p/'certs'/f'{i}.npz',allow_pickle=False)
    assert f['v'].tolist()==line[:3] and bound(f,*t)==line[3]
 print('PASS',folder,len(r))
 return r
if __name__=='__main__':
 B,V,M,P=inputs()
 r1=check((B,V,M,P),'run1')
 Y=ordered(np.loadtxt(base/'hosts.txt',dtype='i8'))
 H=amp(Y,r1);assert H.shape==(1044,266)
 B2=np.column_stack([B*(Qbig//scale),H])
 r2=check((B2,V,M,P,Qbig),'run2')
 assert [-1,1,1,-1038864] in r2
 show(r1+r2)
