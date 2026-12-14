"""Arithmetic of the high-density partition and of the ten-point certificates."""
import json
from fractions import Fraction as F
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
D=630*90*40320*2**92
def results():
    c=ROOT/'certificates';old=json.loads((ROOT/'prior/certificates/upper45.json').read_text())
    L=F(old['lower']);U=F(old['upper']);gap=U-L
    specs=json.loads((c/'lifts/mix.json').read_text());peaks=(c/'lifts/ten-maxima.txt').read_text().splitlines();assert len(specs)==len(peaks)==2
    coarse=ROOT/'prior/certificates/coarse45'
    oldmodel=json.loads((coarse/'model.json').read_text());oldverified=json.loads((coarse/'verified.json').read_text())
    ucoarse=F(oldmodel['rho'])+F(oldverified['maximum'])/L
    assert ucoarse==F(oldverified['seed']) and F(oldmodel['m'])+ucoarse-F(oldmodel['rho'])>=0 and ucoarse<F(7,50000)
    eta={}
    for s,line in zip(specs,peaks):
        assert F(int(line.split()[0]),D)==U
        eta[s['family']]=F(s['eta'],s['den'])
    allq=gap/eta['all'];two=gap/eta['pair'];assert eta['all']>=F(86,1000) and eta['pair']>=F(101,1000)
    xi=F(7,50000);a=F(1,27);k=F(8,1000);assert k*a-2*xi-k*k/8>0
    pg=1-xi/(a*a-xi);b4=F(31,1000);b5=F(317,10000);assert 4*(a-b4)**2>xi and 5*(a-b5)**2>xi and xi<a*a/4
    k6=F(263169,512000);assert k6==F(720*1296,32**4)*(1-F(32**2,10000)-F(32,100))
    E=2*xi+(2*k+2*two/(7200*b5**5)+two/(288*b4**4))/pg
    assert E<F(195,10000) and 2*allq/k6<F(5,10**7)
    wagner=5*40320*F(32,1000)**8*pg;assert 8*(a-F(32,1000))**2>xi
    lines=[r.split() for r in (c/'slack.tsv').read_text().splitlines()[1:]]
    eta0,h=min(((U-F(int(s),D))*210/F(int(cnt)),h) for cnt,s,h,b,bl in lines if int(cnt))
    qlaw={name:{'eta':str(val),'density_upper':str(gap/val),'decimal':float(gap/val)} for name,val in eta.items()}
    return dict(unrestricted_lower=str(L),unrestricted_upper=str(U),gap=str(gap),gap_decimal=float(gap),ten_hosts=int(old['ten_hosts']),fixed_gram_penalty=str(eta0),fixed_gram_limiting_host=h,penalties=qlaw,
        good_landmarks_lower=str(pg),wagner_density_lower=str(wagner),wagner_density_lower_decimal=float(wagner),positive_Q_partition_E_upper=str(E),positive_Q_partition_E_decimal=float(E),moment_conditional_E_upper=str(2*allq/k6),moment_conditional_E_decimal=float(2*allq/k6))
if __name__=='__main__':print(json.dumps(results(),indent=2))
