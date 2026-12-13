"""Certify the strict quadratic maximum needed for the part-size estimate."""
from math import factorial, prod
from sage.all import QQ, PolynomialRing, matrix, vector

from models import decimal_floor, edge_mask, model_weights, occupancy


def check_curvature(info,field,theta):
    case=info['case']
    weights=model_weights(info,field,theta)
    m=len(weights)
    gradient=vector(field,m)
    hessian=matrix(field,m,m)
    for counts in occupancy(7,m):
        colors=[i for i,n in enumerate(counts) for _ in range(n)]
        if edge_mask(case,colors).bit_count()!=case%10:
            continue
        coefficient=factorial(7)//prod(factorial(n) for n in counts)
        mass=coefficient*prod(p**n for p,n in zip(weights,counts))
        log_derivative=vector(field,[n/p for n,p in zip(counts,weights)])
        diagonal=matrix.diagonal(field,[n/p**2 for n,p in zip(counts,weights)])
        gradient+=mass*log_derivative
        hessian+=mass*(log_derivative.column()*log_derivative.row()-diagonal)
    # Independent coordinates p_0,...,p_{m-2}; p_{m-1}=1-sum(p_i).
    embed=matrix(field,m,m-1,lambda i,j:int(i==j)-int(i==m-1))
    assert (embed.transpose()*gradient).is_zero()
    test=-embed.transpose()*hessian*embed-matrix.identity(field,m-1)
    assert test==test.transpose()
    polynomial=PolynomialRing(QQ,'x')
    minors=[polynomial(test[:j,:j].det().list())(theta) for j in range(1,m)]
    assert all(v>0 for v in minors)  # Sylvester's criterion in the specified embedding
    return dict(constrained_gradient_zero=True,
                negative_hessian_minus_identity_leading_minors_floor=[decimal_floor(v,10) for v in minors],
                near_optimal_part_ratio_error='O(sqrt(p_n-p(G))+1/n)',
                exact_extremal_part_size_error_in_vertices='O(1)')
