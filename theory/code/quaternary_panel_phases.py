"""Select component phases for an entrywise Gaussian congruence."""

from sympy import MatrixBase, sympify


def _integer_parts(z):
    a, b = sympify(z).as_real_imag()
    if not a.is_Integer or not b.is_Integer:
        raise ValueError("entries and denominator must be exact Gaussian integers")
    return int(a), int(b)


def _rotated_keys(block, denominator, modulus):
    a, b = denominator
    rotations = [[] for _ in range(4)]
    for z in block:
        x, y = _integer_parts(z)
        real, imag = a*x + b*y, a*y - b*x  # z times the conjugate denominator
        u, v = real+imag, real-imag
        for key in rotations:
            key.extend((u % modulus, v % modulus))
            u, v = v, -u
    unique = {}
    for exponent, key in enumerate(rotations):
        unique.setdefault(tuple(key), exponent)
    return unique


def _half_table(components, zero, modulus):
    # Store the chosen phases as base-four digits, one per component.
    table = {zero: 0}
    for _, choices in components:
        following = {}
        for partial, code in table.items():
            for added, exponent in choices.items():
                result = tuple((a+b) % modulus for a,b in zip(partial, added))
                following.setdefault(result, 4*code + exponent)
        table = following
    return table


def find_panel_component_phases(contributions, denominator):
    """Find phases e with e[0]=0 and sum(i**e[j] L[j]) = delta J mod (1+i)delta.

    The inputs are equally shaped Gaussian-integer SymPy matrices and a
    nonzero Gaussian integer delta. J is the all-ones matrix. Return a
    tuple of exponents 0..3, or None exactly when no assignment satisfies
    the congruences. Each half uses at most 4**ceil((c-1)/2) residue keys
    for c components. Equal keys share a witness. Zero matrices may occur.
    """
    blocks = tuple(contributions)
    if not blocks or not all(isinstance(block, MatrixBase) for block in blocks):
        raise ValueError("supply a nonempty sequence of SymPy matrices")
    if any(block.shape != blocks[0].shape for block in blocks):
        raise ValueError("component matrices must have the same shape")
    delta = _integer_parts(denominator)
    norm = sum(x*x for x in delta)
    if not norm:
        raise ValueError("denominator must be nonzero")
    modulus = 2*norm
    target = (norm,)*(2*len(blocks[0]))
    active = []
    for j, block in enumerate(blocks):
        choices = _rotated_keys(block, delta, modulus)
        if j == 0 or len(choices) == 1:
            fixed = next(iter(choices))  # The unrotated key is inserted first.
            target = tuple((a-b) % modulus for a,b in zip(target, fixed))
        else:
            active.append((j, choices))

    split = len(active)//2
    zero = (0,)*len(target)
    left = _half_table(active[:split], zero, modulus)
    right = _half_table(active[split:], zero, modulus)
    for residue, right_code in right.items():
        complement = tuple((a-b) % modulus for a,b in zip(target, residue))
        if complement in left:
            exponents = [0]*len(blocks)
            for terms, code in ((active[:split], left[complement]),
                                (active[split:], right_code)):
                for j, _ in reversed(terms):
                    code, exponents[j] = divmod(code, 4)
            return tuple(exponents)
    return None
