"""Verify the 169-block certificate in the positive-root convention of Theorem 2.2."""
import hashlib
import json

import numpy as np
from sage.all import QQ
from scipy import sparse

from certificate import COUNT, ROOT, build_rows, corrected_slacks, verify_signs
from interpolate import check_interpolation


def check_standard(info, bases, field, theta, blocks, matrices, counts, binary_file, output):
    spec = json.loads((ROOT.parent/'nonempty.json').read_bytes())
    omit = spec['excluded_block']
    assert [b for b, data in enumerate(blocks) if data['t'] == 0] == [omit]
    assert all(b != omit for b, i, j in info['coordinates'])
    updated = dict(info, corrections=spec['corrections'])
    assert len(updated['corrections']) == len(updated['coordinates']) == 38
    assert all(len(row) == 4 for row in updated['corrections'])
    limit = QQ(973)/1000
    reduced = list(matrices)
    reduced[omit] = sparse.csr_matrix(reduced[omit].shape, dtype='i4')
    residual, columns, common, scale = build_rows(updated, bases, reduced, counts)
    num, den = corrected_slacks(updated, residual, columns, common, scale, field, theta, limit)
    zero, margin, bits = verify_signs(num, den, updated, theta)
    assert margin > QQ(261)/10**9
    alt, div = check_interpolation(ROOT, binary_file, bases, updated, field, theta, COUNT,
                                   excluded=(omit,), limit=limit)
    assert np.all(num*div == alt*den)
    digest = hashlib.sha256((str(den)+'\n').encode())
    for row in num:
        digest.update((' '.join(str(c) for c in row)+'\n').encode())
    result = {
        'types': [2, 4, 6], 'semidefinite_blocks': len(blocks)-1,
        'sum_abs_corrections_strictly_less_than': '973/1000',
        'zero_rows': len(zero), 'positive_rows': COUNT-len(zero),
        'positive_slack_strictly_greater_than': '261/1000000000',
        'sign_enclosure_precision_bits': bits,
        'all_field_coefficients_agree_by_ten_point_interpolation': True,
        'slack_coefficients_sha256': digest.hexdigest(),
    }
    output.write_text(json.dumps(result, indent=2)+'\n')
