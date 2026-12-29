"""Exact comparison of standard and nonstandard rows with two competing repeated-pair cases."""
from joint import *
if not __debug__:raise RuntimeError('Enable assertions')
def price(id):
    d={}
    for row in (R/('leg'+id+'.txt')).read_text().splitlines():
        b,v=map(int,row.split())
        assert b not in d and v>=0
        d[b]=v
    return d
