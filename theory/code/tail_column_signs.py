"""Find all relative column sign choices for two row spaces modulo an odd prime."""

from operator import index

from sympy import GF, Matrix, isprime
from sympy.polys.matrices import DomainMatrix


def relative_column_signs(source_rows, target_rows, prime):
    """Return (one sign assignment, freely flippable components), or None.

    The inputs generate row spaces on the same ordered coordinates. For
    the grouped completion test, use the rows of T and of B_R.T @ H.
    Each returned component is a tuple of zero-based column indices.
    """
    prime = index(prime)
    if prime <= 2 or not isprime(prime):
        raise ValueError("expected an odd prime")
    source, target = Matrix(source_rows), Matrix(target_rows)
    if source.cols != target.cols or not source.cols:
        raise ValueError("expected a common positive number of columns")
    if any(not value.is_Integer for matrix in (source, target) for value in matrix):
        raise ValueError("expected integer generator entries")

    def systematic(matrix):
        reduced, pivots = DomainMatrix.from_Matrix(matrix).convert_to(GF(prime)).rref()
        return reduced.to_Matrix(), pivots

    left, pivots = systematic(source)
    right, target_pivots = systematic(target)
    # A diagonal sign change preserves the rank of every column prefix.
    if pivots != target_pivots:
        return None
    nonpivots = sorted(set(range(source.cols)).difference(pivots))
    graph = [[] for _ in range(source.cols)]
    for row, pivot in enumerate(pivots):
        for column in nonpivots:
            a, b = left[row, column], right[row, column]
            if a == 0 and b == 0:
                continue
            if a == b:
                sign = 1
            elif (a + b) % prime == 0:
                sign = -1
            else:
                return None
            graph[pivot].append((column, sign))
            graph[column].append((pivot, sign))

    signs = [0] * source.cols
    components = []
    for start in range(source.cols):
        if signs[start]:
            continue
        signs[start] = 1
        stack = [start]
        component = []
        while stack:
            vertex = stack.pop()
            component.append(vertex)
            for neighbor, label in graph[vertex]:
                expected = signs[vertex] * label
                if signs[neighbor] == 0:
                    signs[neighbor] = expected
                    stack.append(neighbor)
                elif signs[neighbor] != expected:
                    return None
        components.append(tuple(component))
    return tuple(signs), tuple(components)
