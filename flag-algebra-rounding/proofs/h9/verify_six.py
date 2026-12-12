"""Recheck the intermediate six-vertex upper bound for H9 with Python integers."""
from fractions import Fraction
import gzip
import json

from verify import HERE, gram, lower_bound, require, six_catalogue


def main():
    lower_bound()
    cert = json.loads(gzip.decompress((HERE / 'certificate-six.json.gz').read_bytes()))
    den, weights = cert['denominator'], cert['degree_weights']
    require(type(den) is int and den > 0 and len(weights) == 8
            and all(type(x) is int and x >= 0 for x in weights), 'invalid degree correction')
    grams = {(b['t'], b['root']): gram(b, {0:2, 2:12, 4:64}[b['t']]) for b in cert['blocks']}
    require(len(cert['blocks']) == 7 and set(grams) == {(0,0),(2,0),*((4,i) for i in (0,1,3,7,15))},
            'unexpected root catalogue')
    rows, _ = six_catalogue(grams, weights, den)
    bound = Fraction(5, 9) - Fraction(min(s for _,s in rows), 12960*den)
    require(bound == Fraction(50000161096949,90000000000000), 'unexpected intermediate bound')
    print(json.dumps(dict(six_hosts=len(rows),upper=str(bound),gap=str(bound-Fraction(5,9))),indent=2))


if __name__ == '__main__':
    main()
