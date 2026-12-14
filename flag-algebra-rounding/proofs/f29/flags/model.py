from pathlib import Path
from fractions import Fraction as F
from math import factorial,comb
import numpy as np
ROOT=Path(__file__).resolve().parents[1]; FLAGS=ROOT/'flags'
ELL=F(1553113928107,10**14)
def raw(m,k):
    t=np.loadtxt(FLAGS/f'seed{m}-{k}.tsv',usecols=range(1,10),dtype='int64').reshape(-1,3,3)
    # Per-root probes are unordered, all other free roles averaged in hosts.cpp.
    den=2*factorial(8)//factorial(8-k)*comb(8-k,2)//(12 if k<6 else 72)
    return t,den

def observables(k,mode,alpha=F(1,6)):
    t,den=raw(6,k)
    weights={'plain':(1,0,0),'single':(0,1,0),'double':(0,0,1),'square':(alpha**2,-2*alpha,1)}[mode]
    c=np.array([float(w) for w in weights]);a=np.einsum('i,hij->hj',c,t)/den
    return a[:,0],a[:,1]/2,a[:,2]/6

def calc_density():
    t,den=raw(6,6);return t[:,0,0]/den
