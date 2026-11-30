from fractions import Fraction
import json
from pathlib import Path

from verify import ONE, ZERO, decode, multiply, require, vecmul
from verify_diagrams import (
    algebra_add, algebra_multiply, algebra_scale, concatenate,
    extend_span, generate, matchings, negative, partner_tuple,
)


def is_in_span(basis, element):
    return not extend_span(dict(basis), element)


def verify():
    diagrams = [partner_tuple(pairs) for pairs in matchings(tuple(range(12)))]
    unit_diagram = tuple(11 - vertex for vertex in range(12))
    unit = {unit_diagram: ONE}
    generators = []
    for index in range(5):
        diagram = list(unit_diagram)
        diagram[index], diagram[index + 1] = index + 1, index
        diagram[11 - index], diagram[10 - index] = 10 - index, 11 - index
        generators.append({tuple(diagram): ONE})
    projector = unit
    for index in [0, 2, 4]:
        projector = algebra_multiply(projector, algebra_add(unit, algebra_scale(
            (Fraction(0), Fraction(1, 3)), generators[index])))
    compressed = [algebra_multiply(algebra_multiply(projector, generators[index]), projector)
                  for index in [1, 3]]
    local_dimensions = []
    local_bases = []
    for indices, boundary in [([0, 1, 2], compressed[0]), ([2, 3, 4], compressed[1])]:
        local_ambient = generate(unit, [generators[index] for index in indices])
        require(len(local_ambient) == 14, 'four-strand local ambient dimension')
        local_corner = {}
        for element in local_ambient.values():
            extend_span(local_corner, algebra_multiply(algebra_multiply(
                projector, element), projector))
        polynomial = {}
        for element in [projector, boundary, algebra_multiply(boundary, boundary)]:
            extend_span(polynomial, element)
        require(len(local_corner) == len(polynomial) == 3, 'three-dimensional local polynomial span')
        require(all(is_in_span(polynomial, element) for element in local_corner.values()),
                'local corner equals polynomial span')
        local_dimensions.append(len(local_corner))
        local_bases.extend(local_corner.values())
    generated = generate(projector, compressed)
    local_generated = generate(projector, local_bases)
    require(len(generated) == len(local_generated) == 14, 'local families generate same proper algebra')
    require(all(is_in_span(generated, element) for element in local_generated.values()),
            'local generated span equality')
    certificate = json.loads(Path(__file__).with_name('certificate.json').read_text())
    matrices = [[[decode(value) for value in row] for row in matrix]
                for matrix in certificate['generators']]
    matrix_projector = [[decode(value) for value in row] for row in certificate['projector']]
    row = [decode(value) for value in certificate['row']]
    words = {unit_diagram: ((), ONE)}
    pending = [unit_diagram]
    while pending:
        diagram = pending.pop()
        word, scalar = words[diagram]
        for index, generator in enumerate(generators):
            product, loops = concatenate(diagram, next(iter(generator)))
            if product not in words:
                words[product] = (word + (index,), multiply(scalar, loops))
                pending.append(product)
    require(set(words) == set(diagrams), 'all diagram words present')
    word_element = unit
    for index in [1, 0, 3, 2, 1, 4, 3]:
        word_element = algebra_multiply(word_element, generators[index])
    witness = algebra_multiply(algebra_multiply(projector, word_element), projector)
    decompositions = 0
    nonzero_values = 0
    for diagram in diagrams:
        word, scalar = words[diagram]
        image = row
        for index in word:
            image = vecmul(image, matrices[index])
        image = vecmul(image, matrix_projector)
        denominator = scalar[0] * scalar[0] - 3 * scalar[1] * scalar[1]
        require(denominator != 0, 'nonzero diagram word scalar')
        reciprocal = (scalar[0] / denominator, -scalar[1] / denominator)
        functional = multiply(reciprocal, image[6])
        normalized = multiply((Fraction(0), Fraction(-1, 2)), functional)
        element = algebra_multiply(algebra_multiply(projector, {diagram: ONE}), projector)
        remainder = algebra_add(element, algebra_scale(negative(normalized), witness))
        require(is_in_span(generated, remainder), 'hyperplane decomposition of compressed diagram')
        decompositions += 1
        nonzero_values += normalized != ZERO
    fusion = {0: 1}
    for count in range(3):
        following = {}
        for defect, multiplicity in fusion.items():
            for new_defect in range(abs(defect - 2), defect + 3, 2):
                following[new_defect] = following.get(new_defect, 0) + multiplicity
        fusion = following
    require(fusion == {0: 1, 2: 3, 4: 2, 6: 1}, 'untruncated valenced multiplicities')
    require(sum(value * value for value in fusion.values()) == 15, 'diagram dimension formula')
    return {
        'coefficient_field': 'Q(sqrt(3))',
        'adjacent_pair_corner_dimensions': local_dimensions,
        'local_polynomial_spans_equal_pair_corners': True,
        'algebra_generated_by_all_adjacent_pair_corners_dimension': len(local_generated),
        'compressed_basis_hyperplane_decompositions': decompositions,
        'compressed_basis_elements_outside_generated_algebra': nonzero_values,
        'fusion_multiplicities_by_defect': fusion,
        'sum_of_squared_multiplicities': 15,
        'all_checks_hold': True,
    }


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2, sort_keys=True))
