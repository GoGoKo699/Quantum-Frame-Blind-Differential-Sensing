"""Deterministic finite checks for frame-blind differential sensing."""

from itertools import combinations

import numpy as np

from shared_trine_pair import even_amplitude, field, main as verify_shared_trine_pair


ATOL = 2e-12
PAULIS = np.array(
    [
        [[0, 1], [1, 0]],
        [[0, -1j], [1j, 0]],
        [[1, 0], [0, -1]],
    ]
)
IDENTITY = np.eye(2)
TRINE = np.array([[1, 0, 0], [-0.5, np.sqrt(3) / 2, 0], [-0.5, -np.sqrt(3) / 2, 0]])


def assert_close(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=ATOL, rtol=ATOL)


def tensor_product(factors):
    product = np.ones(1)
    for factor in factors:
        product = np.kron(product, factor)
    return product


def pauli(direction):
    return np.tensordot(direction, PAULIS, axes=1)


def rotation(axis, angle):
    radius = np.linalg.norm(axis)
    if radius == 0:
        return IDENTITY
    return np.cos(radius * angle / 2) * IDENTITY - 1j * np.sin(
        radius * angle / 2
    ) * pauli(axis / radius)


def generator(axes):
    count = len(axes)
    total = np.zeros((2**count, 2**count), dtype=complex)
    for site, axis in enumerate(axes):
        factors = [IDENTITY] * count
        factors[site] = pauli(axis) / 2
        total += tensor_product(factors)
    return total


def permutation(order):
    dimension = 2 ** len(order)
    return np.eye(dimension).reshape((2,) * len(order) + (dimension,)).transpose(
        (*order, len(order))
    ).reshape(dimension, dimension)


def probability(state, projector):
    return float(np.vdot(state, projector @ state).real)


def signed_binary_fisher(input_state, hamiltonian, projector):
    p = probability(input_state, projector)
    tangent = -1j * hamiltonian @ input_state
    slope = 2 * np.vdot(input_state, projector @ tangent).real
    assert 0 < p < 1
    return p, slope, slope**2 / (p * (1 - p))


def check_trine_matrices():
    hamiltonian = generator(TRINE)
    cycle = permutation((2, 0, 1))
    identity = np.eye(len(hamiltonian))
    assert_close(np.linalg.matrix_power(cycle, 3), identity)

    root = np.exp(2j * np.pi / 3)
    projectors = [
        (identity + root ** (-k) * cycle + root ** (-2 * k) * cycle @ cycle) / 3
        for k in range(3)
    ]
    assert_close(sum(projectors), identity)
    for projector, expected_rank in zip(projectors, (4, 2, 2)):
        assert_close(projector @ projector, projector)
        assert_close(projector.conj().T, projector)
        assert_close(np.trace(projector), expected_rank)

    expected_blocks = [[0.25, 0.25, 0.75, 0.75], [0.25, 1.75], [0.25, 1.75]]
    for projector, expected in zip(projectors, expected_blocks):
        coupling = projector @ hamiltonian @ (identity - projector)
        eigenvalues = np.linalg.eigvalsh(coupling @ coupling.conj().T)
        assert_close(eigenvalues, [0] * (8 - len(expected)) + expected)

    spin_half = identity - projectors[0]
    internal_spectrum = np.linalg.eigvalsh(spin_half @ hamiltonian @ spin_half)
    assert_close(internal_spectrum, [-1, 0, 0, 0, 0, 0, 0, 1])

    subtraction = np.zeros_like(hamiltonian)
    subtraction[0, -1] = subtraction[-1, 0] = 1
    assert_close(projectors[0] @ subtraction @ projectors[0], subtraction)
    radius = np.sqrt(7) / 2
    assert_close(
        np.linalg.eigvalsh(hamiltonian - subtraction),
        [-radius, -radius, -0.5, -0.5, 0.5, 0.5, radius, radius],
    )

    for first, second in combinations(range(len(TRINE)), 2):
        local_axes = TRINE[[first, second]]
        local_hamiltonian = generator(local_axes)
        plus = (np.eye(4) + permutation((1, 0))) / 2
        coupling = plus @ local_hamiltonian @ (np.eye(4) - plus)
        assert_close(4 * np.linalg.norm(coupling, ord=2) ** 2, 3)
    return hamiltonian, projectors[1]


def check_trine_receiver(hamiltonian, projector, frames):
    identity = np.eye(len(hamiltonian))
    coupling = projector @ hamiltonian @ (identity - projector)
    left, singular_values, right = np.linalg.svd(coupling)
    u = left[:, 0]
    v = right.conj().T[:, 0]
    assert_close(singular_values[0], np.sqrt(7) / 2)
    assert_close(projector @ u, u)
    assert_close(projector @ v, np.zeros_like(v))
    probe = (u + 1j * v) / np.sqrt(2)
    centered_p, slope, fisher = signed_binary_fisher(probe, hamiltonian, projector)
    assert_close([centered_p, slope, fisher], [0.5, np.sqrt(7) / 2, 7])

    angle = 2e-5
    positive = tensor_product(rotation(axis, angle) for axis in TRINE)
    negative = tensor_product(rotation(axis, -angle) for axis in TRINE)
    assert probability(positive @ probe, projector) > 0.5
    assert probability(negative @ probe, projector) < 0.5
    np.testing.assert_allclose(
        (probability(positive @ probe, projector) - probability(negative @ probe, projector))
        / (2 * angle),
        slope,
        rtol=5e-9,
    )
    for frame in frames:
        shared_rotation = tensor_product([frame] * 3)
        for encoded in [probe, positive @ probe, negative @ probe]:
            assert_close(
                probability(shared_rotation @ encoded, projector),
                probability(encoded, projector),
            )
    return u, v


def check_independent_frames(hamiltonian, projector, u, v, frames):
    # The local phase readout is the observable with eigenvalues +1 and -1.
    signed_readout = 2 * projector - np.eye(len(hamiltonian))
    plus, minus = (u + v) / np.sqrt(2), (u - v) / np.sqrt(2)
    for count in (2, 3):
        probe = (
            tensor_product([plus] * count) + 1j * tensor_product([minus] * count)
        ) / np.sqrt(2)
        # The product observable records only the parity of the local outcomes.
        parity = tensor_product([signed_readout] * count)
        parity_projector = (np.eye(len(parity)) + parity) / 2
        block_axes = np.tile(TRINE, (count, 1))
        block_generator = generator(block_axes)
        p, slope, fisher = signed_binary_fisher(probe, block_generator, parity_projector)
        assert_close([p, abs(slope), fisher], [0.5, count * np.sqrt(7) / 2, 7 * count**2])

        encoded = tensor_product(rotation(axis, 0.021) for axis in block_axes) @ probe
        distinct_frames = tensor_product(
            tensor_product([frame] * 3) for frame in frames[:count]
        )
        assert_close(
            probability(distinct_frames @ encoded, parity_projector),
            probability(encoded, parity_projector),
        )


def branch_for_direction(direction, sign):
    values, vectors = np.linalg.eigh(pauli(direction))
    return vectors[:, np.argmax(sign * values)]


def check_paired_median(axes, median, directions, pairing, expected_width):
    shifted = axes - median
    residual_weights = np.linalg.norm(shifted, axis=1)
    assert_close(shifted, directions * residual_weights[:, None])
    assert_close(residual_weights.sum(), expected_width)
    # The chosen median satisfies the subgradient criterion. Zero residual sites
    # have subgradient freedom up to the number of such sites.
    nonzero = residual_weights > ATOL
    balance = np.linalg.norm(directions[nonzero].sum(axis=0))
    assert balance <= np.count_nonzero(~nonzero) + ATOL

    swap_order = list(range(len(axes)))
    for left, right in pairing:
        assert_close(directions[left], -directions[right])
        swap_order[left], swap_order[right] = right, left
    swaps = permutation(swap_order)
    branch_plus = tensor_product(branch_for_direction(direction, 1) for direction in directions)
    # Fix the relative phase directly using the frame-invariant swaps.
    branch_minus = swaps @ branch_plus
    hamiltonian = generator(shifted)
    assert_close(hamiltonian @ branch_plus, expected_width * branch_plus / 2)
    assert_close(hamiltonian @ branch_minus, -expected_width * branch_minus / 2)
    assert_close(np.vdot(branch_plus, branch_minus), 0)
    probe = (branch_plus + 1j * branch_minus) / np.sqrt(2)
    projector = (np.eye(len(swaps)) + swaps) / 2
    p, slope, fisher = signed_binary_fisher(probe, generator(axes), projector)
    assert_close([p, abs(slope), fisher], [0.5, expected_width / 2, expected_width**2])


def check_geometric_examples():
    # Unequal residual lengths and a nonzero collective component.
    median = np.array([0.4, -0.3, 0.2])
    directions = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]])
    weights = np.array([2.0, 0.8, 0.3, 1.2])
    check_paired_median(
        median + directions * weights[:, None], median, directions, [(0, 1), (2, 3)], 4.3
    )
    # Three zero-residual sites allow the trine directions to be paired.
    axes = np.vstack([TRINE, np.zeros_like(TRINE)])
    check_paired_median(axes, np.zeros(3), np.vstack([TRINE, -TRINE]), [(0, 3), (1, 4), (2, 5)], 3)


def check_shared_frame_pair(frames):
    axes = np.vstack([TRINE, TRINE])
    hamiltonian = generator(axes)
    identity = np.eye(len(hamiltonian))
    collective = [generator(np.tile(axis, (6, 1))) for axis in np.eye(3)]
    j_squared = sum(component @ component for component in collective)
    j_plus = collective[0] + 1j * collective[1]
    j_plus_cubed = np.linalg.matrix_power(j_plus, 3)

    def spin_projector(spin):
        result = identity
        for other in range(4):
            if other != spin:
                value = other * (other + 1)
                result = result @ (j_squared - value * identity) / (spin * (spin + 1) - value)
        return result

    cycle = permutation((2, 0, 1, 5, 3, 4))
    trivial_cycle = (identity + cycle + cycle @ cycle) / 3
    projector = spin_projector(3) + spin_projector(1) @ (identity - trivial_cycle)
    assert_close(projector @ projector, projector)
    assert_close(projector.conj().T, projector)

    subtraction = 29 / 264 * spin_projector(2) @ (j_plus_cubed + j_plus_cubed.conj().T)
    centered = hamiltonian - subtraction
    radius = np.sqrt(33) / 2
    assert_close(np.linalg.norm(centered, ord=2), radius)
    assert_close(subtraction @ projector, projector @ subtraction)
    even = []
    for index in range(64):
        slots = [(index >> (5 - slot)) & 1 for slot in range(6)]
        counts = tuple(slots[axis] + slots[axis + 3] for axis in range(3))
        even.append(complex(field.to_sympy(even_amplitude(counts))))
    even = np.asarray(even)
    odd = centered @ even / radius
    assert_close(projector @ even, even)
    assert_close(projector @ odd, 0)
    probe = (even + 1j * odd) / np.sqrt(58)
    assert_close(np.linalg.norm(probe), 1)
    assert_close(signed_binary_fisher(probe, hamiltonian, projector), [0.5, radius, 33])

    for angle in (-2e-5, 2e-5):
        signal = tensor_product(rotation(axis, angle) for axis in axes)
        unrotated = probability(signal @ probe, projector)
        assert (unrotated - 0.5) * angle > 0
        for frame in frames:
            rotated = tensor_product([frame] * 6)
            assert_close(probability(rotated @ signal @ probe, projector), unrotated)


def main():
    hamiltonian, projector = check_trine_matrices()
    print("PASS trine Fourier sectors and pair-only benchmark")
    axes_and_angles = [([1, 2, 3], 0.7), ([-2, 1, 1], 0.43), ([3, 0, -1], -0.54)]
    frames = [rotation(axis, angle) for axis, angle in axes_and_angles]
    u, v = check_trine_receiver(hamiltonian, projector, frames)
    print("PASS signed trine Fisher information and frame-invariant probabilities")
    check_independent_frames(hamiltonian, projector, u, v, frames)
    print("PASS parity readout for independently rotated triples")
    verify_shared_trine_pair()
    check_shared_frame_pair(frames)
    print("PASS full six-spin probabilities, signed slope and common-rotation invariance")
    check_geometric_examples()
    print("PASS median-width saturation with antipodal pairs and sheltered spins")


if __name__ == "__main__":
    main()
