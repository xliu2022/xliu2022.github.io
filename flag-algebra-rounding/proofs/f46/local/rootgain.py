from pathlib import Path
import os,sys,numpy as np
from math import comb
P=Path(os.environ['W'])/'tail'
R=Path(os.environ['R'])
B=32768
def get():
 raw=np.fromfile(P/'data','i4').reshape(12346,-1)
 bits,d,fs,H,diff=raw[:,:5].T
 flip=raw[:,5:33];err=raw[:,33:61];G,C=raw[:,61:63].T;g=raw[:,63:91]
 sub=raw[:,91:].reshape(12346,-1)
 f=sub[:,:140].reshape(-1,28,5)
 fg=sub[:,140:].reshape(-1,28,3,28)
 assert (fg[:,:,:2,:].sum(3)==5*f[:,:,:2]).all() and (fg[:,:,2,:].sum(2)==5*f[:,:,2:].sum(2)).all()
 assert (H==err.sum(1)).all()
 t=None
 return raw,d,fs,H,diff,flip,err,G,C,g,f,fg,t
