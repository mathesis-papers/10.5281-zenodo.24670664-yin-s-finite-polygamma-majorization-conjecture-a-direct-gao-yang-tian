import argparse
import json
from fractions import Fraction
from functools import cache
from itertools import product
from math import factorial, prod

from flint import fmpq_poly


@cache
def normalized_sums(cutoff, max_order):
    nodes = [fmpq_poly([shift, 1]) for shift in range(cutoff + 1)]
    factors = [product_without(nodes, index) for index in range(len(nodes))]
    return {order: sum(factor ** (order + 1) for factor in factors)
            for order in range(1, max_order + 1)}


def product_without(nodes, index):
    result = fmpq_poly([1])
    for position, node in enumerate(nodes):
        if position != index:
            result *= node
    return result


def remove_zero_root(poly):
    coefficients = poly.coeffs()
    start = next(index for index, coefficient in enumerate(coefficients) if coefficient)
    return fmpq_poly(coefficients[start:])


def primitive(poly):
    numerator = poly.numer()
    return fmpq_poly(numerator // numerator.content())


def sign(value):
    return (value > 0) - (value < 0)


def variations(values):
    nonzero = [value for value in values if value]
    return sum(left != right for left, right in zip(nonzero, nonzero[1:]))


def positive_root_count(poly):
    previous = primitive(remove_zero_root(poly))
    current = primitive(previous.derivative())
    endpoints = [(sign(previous[0]), sign(previous.leading_coefficient()))]
    while current:
        endpoints.append((sign(current[0]), sign(current.leading_coefficient())))
        remainder = -(previous % current)
        previous, current = current, primitive(remainder) if remainder else remainder
    return variations([value[0] for value in endpoints]) - variations([value[1] for value in endpoints])


def check_cutoff(cutoff, max_order):
    if not 1 <= cutoff <= 10 or not 3 <= max_order <= 25:
        raise ValueError('Supported ranges are 1 <= cutoff <= 10 and 3 <= max-order <= 25')
    sums = normalized_sums(cutoff, max_order)
    checked = 0
    for high, low in product(range(3, max_order + 1), range(1, max_order)):
        for middle in range(low + 1, (high + low) // 2 + 1):
            upper_middle = high + low - middle
            numerator = sums[upper_middle] * sums[middle]
            denominator = sums[high] * sums[low]
            common = numerator.gcd(denominator)
            numerator, denominator = numerator // common, denominator // common
            derivative = numerator.derivative() * denominator - numerator * denominator.derivative()
            if not derivative or positive_root_count(derivative) != 1:
                raise ArithmeticError((cutoff, high, upper_middle, middle, low))
            checked += 1
    return {'p': cutoff, 'R_max': max_order, 'quadruples': checked,
            'distinct_positive_derivative_roots_per_quotient': 1}


def main():
    parser = argparse.ArgumentParser(description='Exact Sturm counts for finite two-order quotients.')
    parser.add_argument('--cutoffs', nargs='+', type=int)
    parser.add_argument('--max-order', type=int)
    args = parser.parse_args()
    if args.cutoffs is None and args.max_order is None:
        grid = [(2, 12), (3, 12), (4, 10), (6, 8), (10, 5)]
    elif args.cutoffs is not None and args.max_order is not None and len(args.cutoffs) <= 10:
        grid = [(cutoff, args.max_order) for cutoff in args.cutoffs]
    else:
        parser.error('Supply both --cutoffs (at most ten) and --max-order.')
    checks = [check_cutoff(cutoff, max_order) for cutoff, max_order in grid]
    def four_quotient(point):
        def moment(order):
            return factorial(order) * sum(Fraction(1, point + shift) ** (order + 1)
                                          for shift in (0, 1))
        return moment(4) ** 4 / prod(moment(order) for order in (1, 3, 5, 7))

    x1, x2 = four_quotient(1), four_quotient(2)
    assert x1 == Fraction(18974736, 248486875)
    assert x2 == Fraction(3660250000, 47717711587)
    assert x1 < x2
    print(json.dumps({'method': 'exact rational Sturm sequence, distinct roots on (0,infinity)',
                      'checks': checks,
                      'four_factor_witness': {'p': 1, 'k': 1, 'm': 4,
                                              'Q(1)': str(x1), 'Q(2)': str(x2)}}, indent=2))


if __name__ == '__main__':
    main()
