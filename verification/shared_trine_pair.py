"""Exact certificate for two trines with one shared receiver frame."""

from itertools import combinations, product
from sympy import Matrix, Poly, QQ, sqrt, symbols
from sympy.polys.matrices import DomainMatrix

field = QQ.algebraic_field(sqrt(-3))
zero, one = field.zero, field.one
omega = (field.unit - one) / 2
x = symbols("x")


def matrix(rows, columns):
    return [[zero for _ in range(columns)] for _ in range(rows)]


def product_matrix(left, right):
    return [
        [sum((a * b for a, b in zip(row, column) if a and b), zero)
         for column in zip(*right)]
        for row in left
    ]


def add(left, right):
    return [[a + b for a, b in zip(row_l, row_r)] for row_l, row_r in zip(left, right)]


def multiply(scalar, source):
    return [[scalar * value for value in row] for row in source]


def basis_vector_norm_squared(counts):
    return 2 ** counts.count(1)


def vector_action(source, vector):
    return [sum((a * b for a, b in zip(row, vector) if a and b), zero) for row in source]


class PairSpinSector:
    def __init__(self, active_classes):
        self.active_classes = active_classes
        self.basis = list(product(range(3), repeat=len(active_classes)))
        self.positions = {counts: i for i, counts in enumerate(self.basis)}
        size = len(self.basis)
        self.identity = matrix(size, size)
        self.plus = matrix(size, size)
        self.minus = matrix(size, size)
        self.signal = matrix(size, size)
        self.jz_squared = matrix(size, size)
        for col, counts in enumerate(self.basis):
            self.identity[col][col] = one
            self.jz_squared[col][col] = one * (len(active_classes) - sum(counts)) ** 2
            for slot, direction in enumerate(active_classes):
                count = counts[slot]
                if count:
                    target = counts[:slot] + (count - 1,) + counts[slot + 1:]
                    row = self.positions[target]
                    self.plus[row][col] = one * (3 - count)
                    self.signal[row][col] = self.plus[row][col] * omega ** ((-direction) % 3) / 2
                if count < 2:
                    target = counts[:slot] + (count + 1,) + counts[slot + 1:]
                    row = self.positions[target]
                    self.minus[row][col] = one * (count + 1)
                    self.signal[row][col] = self.minus[row][col] * omega ** direction / 2
        self.j_square = add(
            self.jz_squared,
            multiply(one / 2, add(product_matrix(self.plus, self.minus), product_matrix(self.minus, self.plus))),
        )
        self.centered = self.signal
        if len(active_classes) >= 2:
            cubic = add(
                product_matrix(self.plus, product_matrix(self.plus, self.plus)),
                product_matrix(self.minus, product_matrix(self.minus, self.minus)),
            )
            self.centered = add(self.signal, multiply(-29 * one / 264, product_matrix(self.spin_projector(2), cubic)))

    def spin_projector(self, spin):
        result = self.identity
        for other in range(len(self.active_classes) + 1):
            if other == spin:
                continue
            result = product_matrix(
                result,
                multiply(
                    one / (spin * (spin + 1) - other * (other + 1)),
                    add(self.j_square, multiply(-one * other * (other + 1), self.identity)),
                ),
            )
        return result

    def squared_norm_polynomial(self):
        # Use the smaller parity block. Nonzero spectra of the two
        # parity blocks of the Hermitian square agree.
        smaller = [i for i, counts in enumerate(self.basis) if sum(counts) % 2 == 1]
        squared = product_matrix(self.centered, self.centered)
        block = [[4 * squared[row][col] for col in smaller] for row in smaller]
        if not block:
            return Poly(1, x)
        exact_block = Matrix([[field.to_sympy(value) for value in row] for row in block])
        polys = DomainMatrix.from_Matrix(exact_block, fmt="dense").convert_to(field).charpoly()
        return Poly.from_list([field.to_sympy(p) for p in polys], x)


def verify_upper():
    # Each same-axis pair contributes one singlet or one spin-one sector.
    # The four counts of active classes exhaust the original six-spin space.
    expected = [
        Poly(1, x),
        Poly(x - 4, x),
        Poly(
            x * (121 * x - 687) * (121 * x**2 - 3899 * x + 18706), x
        ).monic(),
        Poly(
            x**3 * (x - 33) * (121 * x - 3415) * (x - 4)**2
            * (121 * x**2 - 1534 * x + 2112)
            * (121 * x**2 - 3261 * x + 20446)**2,
            x,
        ).monic(),
    ]
    for n_active, expected_polynomial in enumerate(expected):
        for classes in combinations(range(3), n_active):
            polynomial = PairSpinSector(classes).squared_norm_polynomial()
            assert polynomial == expected_polynomial
            for factor, _ in polynomial.factor_list()[1]:
                assert factor.degree() in (1, 2)
                if factor.degree() == 1:
                    assert factor.eval(33) >= 0
                else:
                    assert factor.eval(33) > 0 and factor.diff().eval(33) > 0


def even_amplitude(counts):
    weight = sum(counts)
    if weight in (0, 6):
        return one
    if weight not in (2, 4):
        return zero
    light_counts = counts if weight == 2 else tuple(2 - value for value in counts)
    power = 2 if weight == 2 else 1
    if 2 in light_counts:
        return 3 * one / 2 * omega ** ((power * light_counts.index(2)) % 3)
    return 3 * one / 4 * omega ** ((power * light_counts.index(0)) % 3)


def verify_lower():
    sector = PairSpinSector((0, 1, 2))
    even = [even_amplitude(counts) for counts in sector.basis]
    odd = vector_action(sector.centered, even)
    assert vector_action(sector.centered, odd) == [33 * value / 4 for value in even]
    size = len(even)
    cycle_projector = matrix(size, size)
    for col, counts in enumerate(sector.basis):
        orbit = (counts, counts[-1:] + counts[:-1], counts[1:] + counts[:1])
        for rotated_counts in orbit:
            cycle_projector[sector.positions[rotated_counts]][col] += one / 3
    readout = add(sector.spin_projector(3), product_matrix(
        sector.spin_projector(1), add(sector.identity, multiply(-one, cycle_projector))
    ))
    assert vector_action(readout, even) == even
    assert not any(vector_action(readout, odd))
    norm = zero
    # Conjugation fixes rationals and maps ω to ω².
    for counts, value in zip(sector.basis, even):
        conjugate = field.from_sympy(field.to_sympy(value).conjugate())
        norm += basis_vector_norm_squared(counts) * value * conjugate
    assert norm == 29 * one



def main():
    verify_upper()
    verify_lower()
    print("PASS exact shared-frame upper bound and attaining binary projector (F = 33)")


if __name__ == "__main__":
    main()
