from fractions import Fraction
from random import Random


def transpose(matrix):
    return tuple(zip(*matrix))


def times(left, right):
    return tuple(tuple(dot(row, col) for col in transpose(right)) for row in left)


def dot(left, right):
    return sum(first * second for first, second in zip(left, right))


def add(left, right, factor=1):
    return tuple(tuple(first + factor * second for first, second in zip(row, other))
                 for row, other in zip(left, right))


def inner(left, right):
    return sum(dot(row, other) for row, other in zip(left, right))


def eq26(first, second, row, other):
    mixed = add(times((row,), second), times((other,), first), -1)
    outer = add(times(transpose((row,)), (other,)), times(transpose((other,)), (row,)), -1)
    commutator = add(times(first, second), times(second, first), -1)
    total = add(commutator, outer)
    return inner(mixed, mixed) - Fraction(inner(outer, outer), 2) + Fraction(inner(total, total), 4)


def gauss(first, second, row, other):
    left, right = first + (row,), second + (other,)
    symmetric_twice = add(times(transpose(left), right), times(transpose(right), left))
    return (inner(times(transpose(left), left), times(transpose(right), right))
            - Fraction(inner(symmetric_twice, symmetric_twice), 4))


def expanded(first, second, size_first, size_second):
    commutator = add(times(first, second), times(second, first), -1)
    cross = dot(second[0], first[1]) + dot(first[0], second[1])
    squared_first, squared_second = inner(first, first), inner(second, second)
    absolute_pairing = abs(dot(second[0], first[1])) + abs(dot(first[0], second[1]))
    assert 4 * absolute_pairing**2 <= squared_first * squared_second
    assert inner(commutator, commutator) <= squared_first * squared_second
    return (Fraction(inner(commutator, commutator), 4) + size_first**2 * dot(second[0], second[0])
            + size_second**2 * dot(first[1], first[1]) - size_first * size_second * cross
            - Fraction(size_first**2 * size_second**2, 2))


def skew(dimension, random):
    matrix = [[0] * dimension for _ in range(dimension)]
    for first in range(dimension):
        for second in range(first + 1, dimension):
            matrix[first][second] = random.randint(-3, 3)
            matrix[second][first] = -matrix[first][second]
    return tuple(map(tuple, matrix))


def coordinate(dimension, index, coefficient=1):
    return tuple(coefficient if position == index else 0 for position in range(dimension))


def sectional(first, second, row, other):
    left, right = first + (row,), second + (other,)
    gram_det = inner(left, left) * inner(right, right) - inner(left, right)**2
    assert gram_det > 0
    return eq26(first, second, row, other) / gram_det


def scaled(matrix, factor):
    return tuple(tuple(factor * entry for entry in row) for row in matrix)


def weighted_curvature(first, second, row, other, beta):
    mixed = add(times((row,), second), times((other,), first), -1)
    outer = add(times(transpose((row,)), (other,)), times(transpose((other,)), (row,)), -1)
    commutator = add(times(first, second), times(second, first), -1)
    total = add(commutator, outer, 4*beta - 3)
    return ((1-2*beta)**3 * inner(outer, outer)/2 + beta**2 * inner(mixed, mixed)
            + beta * inner(total, total)/4)


def weighted_expansion(first, second, row_length, other_length, beta):
    commutator = add(times(first, second), times(second, first), -1)
    row_pairing = dot(second[0], first[1])
    other_pairing = dot(first[0], second[1])
    row_product = row_length * other_length
    return (beta * inner(commutator, commutator)/4
            + beta**2 * (row_length**2 * dot(second[0], second[0])
                         + other_length**2 * dot(first[1], first[1]))
            + (1 - 3*beta/2) * row_product**2
            + beta * row_product * ((2*beta - 3)*row_pairing + (3 - 4*beta)*other_pairing))


def check_weighted(random):
    weights = (Fraction(1, 3), Fraction(1, 2), Fraction(2, 3), Fraction(1),
               Fraction(9, 8), Fraction(2), Fraction(5), Fraction(10))
    comparisons, controls = 0, 0
    for dimension in range(2, 9):
        zero = ((0,) * dimension,) * dimension
        unit, other_unit = coordinate(dimension, 0), coordinate(dimension, 1)
        simple_skew = (other_unit, coordinate(dimension, 0, -1)) + zero[2:]
        for beta in weights:
            for _ in range(24):
                first, second = skew(dimension, random), skew(dimension, random)
                row_length, other_length = random.randrange(4), random.randrange(4)
                row = coordinate(dimension, 0, row_length)
                other = coordinate(dimension, 1, other_length)
                assert weighted_curvature(first, second, row, other, beta) == weighted_expansion(
                    first, second, row_length, other_length, beta)
                comparisons += 1
            for skew_scale, row_scale in ((0, 1), (Fraction(3, 5), Fraction(4, 5)),
                                           (Fraction(4, 5), Fraction(3, 5)), (1, 0)):
                skew_block = scaled(simple_skew, skew_scale)
                other_row = coordinate(dimension, 1, row_scale)
                norm_squared = 2*beta*skew_scale**2 + row_scale**2
                proportion = 2*beta*skew_scale**2 / norm_squared
                actual = weighted_curvature(zero, skew_block, unit, other_row, beta) / norm_squared
                assert actual == proportion*beta/2 + (1-proportion)*(1-3*beta/2)
                if beta >= 1:
                    assert 1-3*beta/2 <= actual <= beta/2
                if beta <= Fraction(2, 3):
                    assert actual <= Fraction(7, 18)/beta
                controls += 1
    print(f'{comparisons} weighted expansions and {controls} weighted curvature values '
          'along the displayed family agree in exact arithmetic (p = 2 through 8).')


def main():
    random = Random(240301879)
    for dimension in range(3, 9):
        for sample in range(120):
            first, second = skew(dimension, random), skew(dimension, random)
            row, other = (tuple(random.randint(-3, 3) for _ in range(dimension)) for _ in range(2))
            assert eq26(first, second, row, other) == gauss(first, second, row, other)
            size_first, size_second = random.randrange(4), random.randrange(4)
            row, other = coordinate(dimension, 0, size_first), coordinate(dimension, 1, size_second)
            assert eq26(first, second, row, other) == expanded(first, second, size_first, size_second)
            if sample == 0:
                zero = ((0,) * dimension,) * dimension
                unit, other_unit, empty = coordinate(dimension, 0), coordinate(dimension, 1), zero[0]
                simple_skew = (other_unit, coordinate(dimension, 0, -1)) + zero[2:]
                assert sectional(zero, zero, unit, other_unit) == Fraction(-1, 2)
                assert sectional(zero, simple_skew, unit, empty) == Fraction(1, 2)
    print('Exact finite checks: 720 Gauss-formula comparisons, 720 row-expansion and inequality comparisons, and 12 endpoint evaluations (p = 3 through 8).')
    check_weighted(random)


if __name__ == '__main__':
    main()
