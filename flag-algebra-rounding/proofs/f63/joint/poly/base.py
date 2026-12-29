from pathlib import Path
import sys,os
here=Path(__file__).resolve().parent
old=here.parents[1]/'branch'
sys.path.insert(0,str(old/'marg'))
from amplify import *
def prior():
 r=sum((json.loads((base/(f"run{i}/poly.json")).read_text()) for i in [1,2]),[])
 return [p for p in r if p[1:3]!=[0,0]] + [[1,0,0,46740000],[-1,0,0,-45444000]]
def build(Y,P):
 B,V=payload(Y)
 uv=indicators(Y)
 d=uv['d'];f=uv['f'];ed=uv['a'];fn=uv['aa']
 hi=90195*10**8
 B=np.column_stack([B,d*hi-ed*scale,(5040-d)*hi-fn*scale])
 A=amp(Y,P)
 return np.column_stack([B.astype(object)*(Qbig//scale),A]),V
