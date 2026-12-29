"""Check Sylvester's criterion without division rounding.
Successive pivots are the leading principal determinants."""
def check_sylvester(G):
    n=G.shape[0]
    assert G.shape==(n,n) and (G.T==G).all()
    a=[[int(y) for y in x] for x in G.tolist()]
    prev=1
    for k in range(n):
        pivot=a[k][k]
        assert pivot>0
        for i in range(k+1,n):
            for j in range(i,n):
                # Only upper-triangle entries are read.
                q,r=divmod(a[i][j]*pivot-a[k][j]*a[k][i],prev)
                assert r==0
                a[i][j]=q
        prev=pivot
    return prev
