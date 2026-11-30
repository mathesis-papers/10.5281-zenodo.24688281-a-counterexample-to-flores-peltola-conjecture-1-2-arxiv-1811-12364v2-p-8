import argparse
from fractions import Fraction
import json
from pathlib import Path


ZERO = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))
OMEGA = (Fraction(0), Fraction(1))


def add(first, second):
    return (first[0] + second[0], first[1] + second[1])


def multiply(first, second):
    return (first[0] * second[0] + 3 * first[1] * second[1],
            first[0] * second[1] + first[1] * second[0])


def total(values):
    result = ZERO
    for value in values:
        result = add(result, value)
    return result


def matmul(first, second):
    columns = list(zip(*second))
    return [[total(multiply(left, right) for left, right in zip(row, column))
             for column in columns] for row in first]


def vecmul(row, matrix):
    return matmul([row], matrix)[0]


def scale(scalar, matrix):
    return [[multiply(scalar, value) for value in row] for row in matrix]


def matadd(first, second):
    return [[add(left, right) for left, right in zip(row, other)]
            for row, other in zip(first, second)]


def require(condition, label):
    if not condition:
        raise ValueError(label)


def decode(value):
    if (isinstance(value, list) and len(value) == 2 and
            all(isinstance(part, str) for part in value)):
        return tuple(Fraction(part) for part in value)
    return [decode(part) for part in value]


def encoded(value):
    if isinstance(value, tuple):
        return [str(part) for part in value]
    return [encoded(part) for part in value]


def verify(path):
    certificate = json.loads(path.read_text())
    require(certificate['coefficient_relation'] == 'omega^2=3', 'coefficient relation')
    require(certificate['dimension'] == 9, 'dimension')
    generators = decode(certificate['generators'])
    projector = decode(certificate['projector'])
    row = decode(certificate['row'])
    steps = decode(certificate['successive_rows'])
    word = certificate['word_zero_based']
    require(len(generators) == 5, 'five generators')
    require(all(len(matrix) == 9 and all(len(line) == 9 for line in matrix)
                for matrix in generators + [projector]), 'matrix dimensions')
    require(len(row) == 9 and len(steps) == 8 and all(len(step) == 9 for step in steps),
            'row dimensions')
    require(word == [1, 0, 3, 2, 1, 4, 3], 'witness word')
    identity = [[ONE if row_index == column_index else ZERO
                 for column_index in range(9)] for row_index in range(9)]
    negative_omega = (Fraction(0), Fraction(-1))
    quadratic_count = adjacent_count = distant_count = 0
    for index, matrix in enumerate(generators):
        require(matmul(matrix, matrix) == scale(negative_omega, matrix),
                f'quadratic relation {index}')
        quadratic_count += 1
        for other_index, other in enumerate(generators):
            if abs(index - other_index) == 1:
                require(matmul(matmul(matrix, other), matrix) == matrix,
                        f'adjacent relation {index},{other_index}')
                adjacent_count += 1
            if abs(index - other_index) > 1:
                require(matmul(matrix, other) == matmul(other, matrix),
                        f'distant relation {index},{other_index}')
                distant_count += 1
    computed_projector = identity
    for index in [0, 2, 4]:
        computed_projector = matmul(computed_projector, matadd(
            identity, scale((Fraction(0), Fraction(1, 3)), generators[index])))
    require(projector == computed_projector, 'projector product')
    require(matmul(projector, projector) == projector, 'projector idempotence')
    require(row == [ZERO, (Fraction(3), Fraction(-1)), ZERO, ZERO, ZERO,
                    ZERO, ZERO, ZERO, (Fraction(2), Fraction(0))], 'separating row')
    require(vecmul(row, projector) == row, 'row fixed by projector')
    eigenvalue = (Fraction(0), Fraction(-1, 3))
    for index in [1, 3]:
        require(vecmul(vecmul(row, generators[index]), projector) ==
                [multiply(eigenvalue, value) for value in row],
                f'uncompressed eigenvector {index}')
        compressed = matmul(matmul(projector, generators[index]), projector)
        require(vecmul(row, compressed) == [multiply(eigenvalue, value) for value in row],
                f'compressed eigenvector {index}')
    require(steps[0] == row, 'initial row')
    current = row
    for index, letter in enumerate(word):
        current = vecmul(current, generators[letter])
        require(current == steps[index + 1], f'successive row {index + 1}')
    witness_row = vecmul(current, projector)
    coordinate = certificate['separating_coordinate_zero_based']
    expected_value = decode(certificate['separating_value'])
    require(coordinate == 6 and row[coordinate] == ZERO, 'vanishing coordinate')
    require(expected_value == (Fraction(0), Fraction(-2, 3)), 'specified nonzero value')
    require(witness_row[coordinate] == expected_value != ZERO, 'witness separation')
    require(multiply(OMEGA, OMEGA) == (Fraction(3), Fraction(0)), 'arithmetic control')
    return {'coefficient_ring': 'Q[omega]/(omega^2-3)', 'dimension': 9,
            'quadratic_relations': quadratic_count, 'ordered_adjacent_relations': adjacent_count,
            'ordered_distant_relations': distant_count, 'projector_product': True,
            'projector_idempotence': True, 'row_projector_identity': True,
            'compressed_generator_eigenvector_identities': 2,
            'successive_row_identities': 7, 'separating_coordinate_zero_based': coordinate,
            'separating_value': encoded(expected_value), 'all_identities_hold': True}


def main():
    parser = argparse.ArgumentParser(description='Exact rational Jones-Wenzl matrix identities.')
    parser.add_argument('certificate', nargs='?', type=Path,
                        default=Path(__file__).with_name('certificate.json'))
    args = parser.parse_args()
    print(json.dumps(verify(args.certificate), indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
