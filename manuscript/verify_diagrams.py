from functools import lru_cache
from fractions import Fraction
import json

from verify import ZERO, ONE, add, multiply, require


def negative(value):
    return (-value[0], -value[1])


def inverse(value):
    denominator = value[0] * value[0] - 3 * value[1] * value[1]
    require(denominator != 0, 'nonzero field denominator')
    return (value[0] / denominator, -value[1] / denominator)


def matchings(vertices):
    if not vertices:
        yield ()
        return
    first = vertices[0]
    for partner_position in range(1, len(vertices), 2):
        partner = vertices[partner_position]
        for interior in matchings(vertices[1:partner_position]):
            for exterior in matchings(vertices[partner_position + 1:]):
                yield ((first, partner),) + interior + exterior


def partner_tuple(pairs):
    partners = [0] * 12
    for first, second in pairs:
        partners[first] = second
        partners[second] = first
    return tuple(partners)


@lru_cache(maxsize=17424)
def concatenate(first, second):
    parents = list(range(18))

    def representative(vertex):
        while parents[vertex] != vertex:
            parents[vertex] = parents[parents[vertex]]
            vertex = parents[vertex]
        return vertex

    def combine(start, end):
        parents[representative(start)] = representative(end)

    for diagram, layer in [(first, 0), (second, 1)]:
        def vertex_number(boundary):
            return layer * 6 + boundary if boundary < 6 else (layer + 1) * 6 + 11 - boundary
        for start, end in enumerate(diagram):
            if start < end:
                combine(vertex_number(start), vertex_number(end))
    groups = {}
    for vertex in range(18):
        groups.setdefault(representative(vertex), []).append(vertex)
    result = [0] * 12
    loops = 0
    for group in groups.values():
        exterior = [vertex if vertex < 6 else 23 - vertex
                    for vertex in group if vertex < 6 or vertex >= 12]
        if not exterior:
            loops += 1
        else:
            require(len(exterior) == 2, 'two exterior ends per strand')
            result[exterior[0]], result[exterior[1]] = exterior[1], exterior[0]
    scalar = ONE
    for count in range(loops):
        scalar = multiply(scalar, (Fraction(0), Fraction(-1)))
    return tuple(result), scalar


def algebra_add(first, second):
    result = dict(first)
    for diagram, value in second.items():
        result[diagram] = add(result.get(diagram, ZERO), value)
        if result[diagram] == ZERO:
            del result[diagram]
    return result


def algebra_scale(scalar, element):
    return {diagram: multiply(scalar, value) for diagram, value in element.items()
            if multiply(scalar, value) != ZERO}


def algebra_multiply(first, second):
    result = {}
    for first_diagram, first_value in first.items():
        for second_diagram, second_value in second.items():
            diagram, loops = concatenate(first_diagram, second_diagram)
            value = multiply(multiply(first_value, second_value), loops)
            result[diagram] = add(result.get(diagram, ZERO), value)
    return {diagram: value for diagram, value in result.items() if value != ZERO}


def extend_span(basis, element):
    remainder = dict(element)
    for pivot, vector in sorted(basis.items()):
        if pivot in remainder:
            remainder = algebra_add(remainder, algebra_scale(negative(remainder[pivot]), vector))
    if not remainder:
        return False
    pivot = min(remainder)
    basis[pivot] = algebra_scale(inverse(remainder[pivot]), remainder)
    return True


def generate(projector, generators):
    basis = {}
    pending = [projector]
    while pending:
        element = pending.pop()
        if extend_span(basis, element):
            pending.extend(algebra_multiply(element, generator) for generator in generators)
    return basis


def verify():
    diagrams = [partner_tuple(pairs) for pairs in matchings(tuple(range(12)))]
    require(len(set(diagrams)) == 132, 'Catalan basis of TL6')
    unit = {tuple(11 - vertex for vertex in range(12)): ONE}
    generators = []
    for index in range(5):
        diagram = list(next(iter(unit)))
        diagram[index], diagram[index + 1] = index + 1, index
        diagram[11 - index], diagram[10 - index] = 10 - index, 11 - index
        generators.append({tuple(diagram): ONE})
    reachable = {next(iter(unit))}
    pending = list(reachable)
    while pending:
        diagram = pending.pop()
        for generator in generators:
            product, scalar = concatenate(diagram, next(iter(generator)))
            require(scalar != ZERO, 'nonzero loop scalar')
            if product not in reachable:
                reachable.add(product)
                pending.append(product)
    require(reachable == set(diagrams), 'all basis diagrams generated')
    associativity_count = 0
    for diagram in diagrams:
        element = {diagram: ONE}
        require(algebra_multiply(unit, element) == element == algebra_multiply(element, unit),
                'unit on every basis diagram')
        for first_generator in generators:
            for second_generator in generators:
                require(algebra_multiply(algebra_multiply(element, first_generator), second_generator) ==
                        algebra_multiply(element, algebra_multiply(first_generator, second_generator)),
                        'associativity controls')
                associativity_count += 1
    for index, generator in enumerate(generators):
        require(algebra_multiply(unit, generator) == generator == algebra_multiply(generator, unit),
                'unit relations')
        require(algebra_multiply(generator, generator) == algebra_scale(
            (Fraction(0), Fraction(-1)), generator), 'diagram quadratic relations')
        for other_index, other in enumerate(generators):
            if abs(index - other_index) == 1:
                require(algebra_multiply(algebra_multiply(generator, other), generator) == generator,
                        'diagram adjacent relations')
            if abs(index - other_index) > 1:
                require(algebra_multiply(generator, other) == algebra_multiply(other, generator),
                        'diagram distant relations')
    projector = unit
    for index in [0, 2, 4]:
        projector = algebra_multiply(projector, algebra_add(unit, algebra_scale(
            (Fraction(0), Fraction(1, 3)), generators[index])))
    require(algebra_multiply(projector, projector) == projector, 'diagram projector')
    compressed = [algebra_multiply(algebra_multiply(projector, generators[index]), projector)
                  for index in [1, 3]]
    word = unit
    for index in [1, 0, 3, 2, 1, 4, 3]:
        word = algebra_multiply(word, generators[index])
    witness = algebra_multiply(algebra_multiply(projector, word), projector)
    generated = generate(projector, compressed)
    generated_dimension = len(generated)
    require(extend_span(dict(generated), witness), 'witness outside generated corner algebra')
    ambient_generated = dict(generated)
    require(extend_span(ambient_generated, unit), 'ambient unit outside the corner')
    ambient_dimension = len(ambient_generated)
    require(extend_span(ambient_generated, witness), 'witness outside ambient-unital generated algebra')
    corner = {}
    for diagram in diagrams:
        extend_span(corner, algebra_multiply(algebra_multiply(projector, {diagram: ONE}), projector))
    enlarged = generate(projector, compressed + [witness])
    require((len(corner), generated_dimension, ambient_dimension, len(enlarged)) == (15, 14, 15, 15),
            'specified corner and generated dimensions')
    return {'diagram_basis_size': len(diagrams), 'coefficient_field': 'Q(sqrt(3))',
            'basis_diagrams_reached_by_generators': len(reachable),
            'associativity_controls': associativity_count,
            'corner_dimension': len(corner), 'generated_corner_dimension': generated_dimension,
            'generated_ambient_unital_dimension': ambient_dimension,
            'witness_outside_generated_corner': True, 'witness_outside_ambient_unital_closure': True,
            'corner_dimension_after_adjoining_witness': len(enlarged),
            'all_checks_hold': True}


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2, sort_keys=True))
