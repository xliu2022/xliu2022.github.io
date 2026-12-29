"""Bit-for-bit cross-checks against scalar arbitrary precision Python."""
import os
import time
from fractions import Fraction as Q
from tempfile import TemporaryDirectory
from pathlib import Path
import numpy as np
from gram8 import Evaluator, PREVIOUS

def direct(ev, gs):
    z=[]
    for g in gs:
        g=g.astype(object)
        z.extend((g@g.T)[np.tril_indices(len(g))].tolist())
    z=np.asarray(z, dtype=object)
    return np.array([r[:,1].astype(object)@z[r[:,0]] for r in ev.rows], object)
