import argparse
from fractions import Fraction
from itertools import combinations_with_replacement
import json
from math import factorial, prod
from pathlib import Path


def moment(p, k, x, order):
    return sum((x + index * k) ** (-order) for index in range(p + 1))


def derivative(p, k, x, order):
    return (-1) ** (order + 1) * factorial(order) * moment(p, k, x, order + 1)


def quotient(p, k, x, alpha, beta):
    return prod(derivative(p, k, x, order) for order in alpha) / prod(
        derivative(p, k, x, order) for order in beta
    )


def constant(alpha, beta):
    return Fraction(prod(factorial(order) for order in alpha),
                    prod(factorial(order) for order in beta))


def majorized(alpha, beta):
    descending_alpha = sorted(alpha, reverse=True)
    descending_beta = sorted(beta, reverse=True)
    return (descending_alpha != descending_beta and sum(alpha) == sum(beta)
            and all(sum(descending_alpha[:length]) <= sum(descending_beta[:length])
                    for length in range(1, len(alpha))))


def series_product(first, second):
    return [sum(first[index] * second[degree - index] for index in range(degree + 1))
            for degree in range(3)]


def normalized_moment_series(shifts, weights, order):
    total = sum(weights)
    mean = sum(weight * shift for weight, shift in zip(weights, shifts)) / total
    second = sum(weight * shift ** 2 for weight, shift in zip(weights, shifts)) / total
    return [Fraction(1), -order * mean, Fraction(order * (order + 1), 2) * second]


def quotient_series(shifts, weights, alpha, beta):
    numerator = denominator = [Fraction(1), Fraction(0), Fraction(0)]
    for order in alpha:
        numerator = series_product(numerator, normalized_moment_series(shifts, weights, order + 1))
    for order in beta:
        denominator = series_product(denominator, normalized_moment_series(shifts, weights, order + 1))
    inverse = [Fraction(1), -denominator[1], denominator[1] ** 2 - denominator[2]]
    return series_product(numerator, inverse)


def weighted_quotient(shifts, weights, argument, alpha, beta):
    def weighted_moment(order):
        return sum(weight * (argument + shift) ** (-order - 1)
                   for shift, weight in zip(shifts, weights))
    return constant(alpha, beta) * prod(weighted_moment(order) for order in alpha) / prod(
        weighted_moment(order) for order in beta)


def quadratic_multiply(first, second):
    return (first[0] * second[0] + 3 * first[1] * second[1],
            first[0] * second[1] + first[1] * second[0])


def quadratic_add(first, second):
    return (first[0] + second[0], first[1] + second[1])


def quadratic_divide(first, second):
    norm = second[0] ** 2 - 3 * second[1] ** 2
    return quadratic_multiply(first, (second[0] / norm, -second[1] / norm))


def cutoff_one_checks():
    count = 0
    for largest in range(3, 11):
        for smallest in range(1, largest - 1):
            for lower in range(smallest + 1, largest):
                upper = largest + smallest - lower
                if not lower <= upper < largest:
                    continue
                for spacing in (Fraction(1, 2), Fraction(1), Fraction(3, 2)):
                    for argument in (Fraction(1, 8), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(8)):
                        ratio = argument / (argument + spacing)
                        alpha = (upper, lower)
                        beta = (largest, smallest)
                        gap = 1 - quotient(1, spacing, argument, alpha, beta) / constant(alpha, beta)
                        factored_gap = ratio ** (smallest + 1) * (1 - ratio ** (upper - smallest)) * (
                            1 - ratio ** (lower - smallest)) / (
                                (1 + ratio ** (largest + 1)) * (1 + ratio ** (smallest + 1)))
                        assert gap == factored_gap > 0
                        logarithmic_second = -sum(
                            Fraction(exponent ** 2) * ratio ** exponent / (1 - ratio ** exponent) ** 2
                            for exponent in (upper - smallest, lower - smallest)) - sum(
                                Fraction(exponent ** 2) * ratio ** exponent / (1 + ratio ** exponent) ** 2
                                for exponent in (largest + 1, smallest + 1))
                        assert logarithmic_second < 0
                        count += 1
    unit = (Fraction(1), Fraction(0))
    zero = (Fraction(0), Fraction(0))
    root = (Fraction(1), Fraction(1))
    square = quadratic_multiply(root, root)
    assert quadratic_add(square, quadratic_add((-2 * root[0], -2 * root[1]), (-2, 0))) == zero
    denominator = quadratic_multiply(root, quadratic_add(square, (-2, 0)))
    gap = quadratic_divide(quadratic_add(root, (-2, 0)), denominator)
    normalized_minimum = quadratic_add(unit, (-gap[0], -gap[1]))
    minimum = (Fraction(2, 3) * normalized_minimum[0], Fraction(2, 3) * normalized_minimum[1])
    assert minimum == (Fraction(3, 2), Fraction(-1, 2))
    return count


def run():
    first = quotient(1, Fraction(1), Fraction(1), (2, 2), (1, 3))
    second = quotient(1, Fraction(1), Fraction(2), (2, 2), (1, 3))
    assert first == Fraction(54, 85)
    assert second == Fraction(2450, 3783)
    assert second - first == Fraction(3968, 321555) > 0
    moment_checks = 0
    family_checks = 0
    majorization_checks = 0
    hinge_checks = 0
    four_order_checks = 0
    scaling_checks = 0
    coefficient_checks = 0
    weighted_checks = 0
    parameters = [
        (p, k, x)
        for p in range(1, 6)
        for k in (Fraction(1, 2), Fraction(1), Fraction(3, 2))
        for x in (Fraction(1, 8), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(8))
    ]
    for p, k, x in parameters:
        nodes = [(x + index * k) ** -1 for index in range(p + 1)]
        for order in range(2, 8):
            gap = (moment(p, k, x, order) * moment(p, k, x, order + 2)
                   - moment(p, k, x, order + 1) ** 2)
            dispersion = sum(
                nodes[left] ** order * nodes[right] ** order
                * (nodes[left] - nodes[right]) ** 2
                for left in range(p + 1) for right in range(left + 1, p + 1)
            )
            assert gap == dispersion > 0
            moment_checks += 1
            for length in range(2, 7):
                alpha = (order,) * length
                beta = (order - 1, order + 1) + (order,) * (length - 2)
                assert majorized(alpha, beta)
                value = quotient(p, k, x, alpha, beta)
                reduced = (Fraction(order, order + 1) * moment(p, k, x, order + 1) ** 2
                           / (moment(p, k, x, order) * moment(p, k, x, order + 2)))
                assert value == reduced
                assert 0 < value < constant(alpha, beta)
                family_checks += 1
        for order in range(4, 9):
            alpha = (order,) * 4
            beta = (order - 3, order - 1, order + 1, order + 3)
            assert majorized(alpha, beta)
            expected = Fraction((order - 2) * (order - 1) * order ** 2,
                                (order + 1) ** 2 * (order + 2) * (order + 3))
            assert constant(alpha, beta) == expected
            assert 0 < quotient(p, k, x, alpha, beta) < expected
            four_order_checks += 1
    pair_count = 0
    for length in range(2, 5):
        tuples = list(combinations_with_replacement(range(1, 6), length))
        for alpha in tuples:
            for beta in tuples:
                if not majorized(alpha, beta):
                    continue
                pair_count += 1
                maximum = max(alpha + beta)
                deficits = [sum(max(order - threshold, 0) for order in beta)
                            - sum(max(order - threshold, 0) for order in alpha)
                            for threshold in range(1, maximum + 1)]
                assert all(deficit >= 0 for deficit in deficits)
                assert any(deficit > 0 for deficit in deficits)
                hinge_checks += 1
                for p in (1, 2, 4):
                    for k in (Fraction(1), Fraction(3, 2)):
                        shifts = [index * k for index in range(p + 1)]
                        weights = [Fraction(1)] * (p + 1)
                        coefficient = quotient_series(shifts, weights, alpha, beta)
                        square_gap = sum(order ** 2 for order in beta) - sum(order ** 2 for order in alpha)
                        assert square_gap > 0
                        expected_tail = k ** 2 * Fraction(p * (p + 2), 24) * square_gap
                        assert coefficient == [1, 0, -expected_tail]
                        coefficient_checks += 1
                        for x in (Fraction(1, 4), Fraction(1), Fraction(3)):
                            assert 0 < quotient(p, k, x, alpha, beta) < constant(alpha, beta)
                            majorization_checks += 1
                            assert quotient(p, k, x, alpha, beta) == quotient(p, Fraction(1), x / k, alpha, beta)
                            scaling_checks += 1
                configurations = [
                    ([Fraction(0), Fraction(1, 3), Fraction(2)],
                     [Fraction(1, 2), Fraction(2), Fraction(3, 2)]),
                    ([Fraction(0), Fraction(2), Fraction(5), Fraction(9)],
                     [Fraction(3), Fraction(1), Fraction(1, 4), Fraction(2)])]
                for shifts, weights in configurations:
                    for x in (Fraction(1, 4), Fraction(1), Fraction(3)):
                        assert 0 < weighted_quotient(shifts, weights, x, alpha, beta) < constant(alpha, beta)
                        weighted_checks += 1
    cancellation_checks = 0
    derivative_checks = 0
    for p in range(1, 6):
        for k in (Fraction(1, 2), Fraction(1), Fraction(2)):
            for x in (Fraction(1, 100), Fraction(1, 10), Fraction(1), Fraction(3)):
                shift = (p + 1) * k
                exponent = 1 / x - 1 / (x + shift)
                assert -moment(p, k, x, 1) + exponent == -sum(1 / (x + index * k) for index in range(1, p + 2))
                cancellation_checks += 1
                if x == Fraction(1, 100):
                    negative_derivative = 1 / x ** 2 - 1 / (x + shift) ** 2
                    positive_sum = sum(1 / (x + index * k) ** 2 for index in range(1, p + 2))
                    exponential_lower_minus_one = exponent + exponent ** 2 / 2 + exponent ** 3 / 6
                    assert positive_sum - negative_derivative / exponential_lower_minus_one > 0
                    derivative_checks += 1
    x = Fraction(1, 10)
    exponent = 1 / x - 1 / (x + 2)
    derivative_lower = sum(1 / (x + index) ** 2 for index in (1, 2)) - (
        1 / x ** 2 - 1 / (x + 2) ** 2) / (exponent + exponent ** 2 / 2 + exponent ** 3 / 6)
    assert derivative_lower > 0
    cutoff_checks = cutoff_one_checks()
    return {
        "status": "ALL_CHECKS_OK",
        "arithmetic": "Exact fractions.Fraction arithmetic; no rounding",
        "witness": {"Q(1)": str(first), "Q(2)": str(second), "difference": str(second - first)},
        "counts": {"moment_gap_identities": moment_checks,
                   "neighboring_order_embeddings": family_checks,
                   "strict_majorization_pairs": pair_count,
                   "hinge_comparisons": hinge_checks,
                   "majorization_quotient_bounds": majorization_checks,
                   "four_order_quotient_bounds": four_order_checks,
                   "scaling_identities": scaling_checks,
                   "quadratic_tail_coefficient_identities": coefficient_checks,
                   "weighted_shift_bounds": weighted_checks,
                   "digamma_pole_cancellations": cancellation_checks,
                   "digamma_positive_derivative_bounds": derivative_checks + 1,
                   "cutoff_one_gap_factorizations_and_log_concavity": cutoff_checks,
                   "sharp_minimum_quadratic_field_identities": 1},
        "sharp_minimum": {"p": 1, "a": [2, 2], "b": [1, 3],
                          "value": "(3-sqrt(3))/2", "argument": "k*(sqrt(3+2*sqrt(3))-1)/2",
                          "arithmetic": "Exact Q(sqrt(3)) represented by pairs of rational fractions"},
        "digamma_derivative_witness": {
            "p": 1, "k": "1", "x": "1/10", "strict_lower_bound": str(derivative_lower),
            "reason": "For d>0, exp(d)-1>d+d^2/2+d^3/6; substitute into G'=sum_j (x+jk)^(-2)+d'/(exp(d)-1), where d'<0"},
        "ranges": {
            "moment_and_family": {"p": "1..5", "k": ["1/2", "1", "3/2"],
                                  "x": ["1/8", "1/2", "1", "2", "8"],
                                  "m": "2..7", "length": "2..6"},
            "general_majorization": {"length": "2..4", "orders": "1..5",
                                     "tuples": "nondecreasing representatives of every multiset",
                                     "p": [1, 2, 4], "k": ["1", "3/2"],
                                     "x": ["1/4", "1", "3"]},
            "four_order": {"p": "1..5", "k": ["1/2", "1", "3/2"],
                           "x": ["1/8", "1/2", "1", "2", "8"], "m": "4..8"},
            "weighted_shifts": {"shifts": [["0", "1/3", "2"], ["0", "2", "5", "9"]],
                                "weights": [["1/2", "2", "3/2"], ["3", "1", "1/4", "2"]],
                                "x": ["1/4", "1", "3"], "tuple_pairs": "all 199 general-majorization pairs above"},
            "digamma": {"p": "1..5", "k": ["1/2", "1", "2"],
                        "cancellation_x": ["1/100", "1/10", "1", "3"],
                        "derivative_x": ["1/100"], "additional_witness": "p=k=1, x=1/10"},
            "cutoff_one_shape": {"largest_order": "3..10", "smallest_order": "1..largest-2",
                                 "pairs": "all largest>upper>=lower>smallest with equal sums",
                                 "k": ["1/2", "1", "3/2"], "x": ["1/8", "1/2", "1", "2", "8"]}},
        "scope": "Finite exact identities, coefficient comparisons and inequalities; universal inequalities, endpoint limits and image statements have written proofs in note.tex"
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()
    content = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    if arguments.output:
        arguments.output.write_text(content)
    else:
        print(content, end="")
