"""Run from any directory. Requires Python 3, SciPy and NumPy."""
from exact import check,compute,compute_map,Q,Path
here=Path(__file__).resolve().parent
def interval(tag):
    asp=tag[1:].split('-')
    lo,hi=(Q(int(a),100)for a in asp)
    l,r={'a':('.84462','.853'),'b':('.84462','.853'),'d':('.84462','.848'),'e':('.848','.851'),'f':('.851','.853')}[tag[0]]
    return lo,hi,Q(l),Q(r)
def run():
    assert __debug__
    data=compute()
    M=compute_map(data)
    selected='a10-24 a24-28 a25-30 a30-33 a33-34 a76-78 a78-80 a80-90 a90-100'.split()
    rect=[]
    for tag in selected:
        rect.append(interval(tag))
        check(data,M,here/'certs'/('cert-'+tag+'.npz'),*rect[-1])
    for a,b in [(Q('.10'),Q('.34')),(Q('.76'),Q(1))]:
        for c,d in [(Q('.84462'),Q('.848')),(Q('.848'),Q('.851')),(Q('.851'),Q('.853'))]:
            x=a
            for lo,hi,l,r in sorted(rect):
                if l<=c and r>=d and lo<=x:x=max(x,hi)
            assert x>=b
    print('STRICT DEGREE EXCLUSIONS PASS')
if __name__=='__main__':run()
