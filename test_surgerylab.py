import random
from fractions import Fraction
from surgerylab import *


def matmul(A, B):
    return [[sum(a * b for a, b in zip(r, c)) for c in zip(*B)] for r in A]


def test_e8():
    assert det(E8) == 1 and signature(E8) == 8 and is_even(E8) and is_unimodular(E8)


def test_inertia_cases():
    assert inertia(HYPERBOLIC) == (1, 1, 0)          # zero diagonal handled
    assert inertia([[1, 1], [1, 1]]) == (1, 0, 1)    # radical of dimension 1
    assert inertia(direct_sum(E8, [[-1]], HYPERBOLIC)) == (9, 2, 0)


def test_inertia_is_congruence_invariant():
    rng = random.Random(1)
    for _ in range(30):
        n = 5
        A = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                A[i][j] = A[j][i] = rng.randint(-3, 3)
        U = [[int(i == j) for j in range(n)] for i in range(n)]
        for _ in range(8):  # random elementary (unimodular) operations
            i, j = rng.sample(range(n), 2)
            c = rng.randint(-2, 2)
            U[i] = [x + c * y for x, y in zip(U[i], U[j])]
        UT = [list(r) for r in zip(*U)]
        assert inertia(matmul(matmul(UT, A), U)) == inertia(A)
        assert det(matmul(matmul(UT, A), U)) == det(A)


def test_classification():
    assert classify_unimodular(direct_sum(E8, HYPERBOLIC, HYPERBOLIC)) == "1 E8 + 2 H  (even)"
    assert classify_unimodular(direct_sum([[1]], [[1]], [[-1]])) == "2 <1> + 1 <-1>  (odd)"


def random_form(rng, n):
    while True:
        B = [0] * n
        for i in range(n):
            for j in range(i + 1, n):
                if rng.random() < 0.5:
                    B[i] |= 1 << j
                    B[j] |= 1 << i
        try:
            symplectic_basis(B)
            return B, [rng.randint(0, 1) for _ in range(n)]
        except ValueError:
            continue


def test_arf_matches_bruteforce_and_lagrangian():
    rng = random.Random(2)
    seen = set()
    for _ in range(60):
        n = rng.choice([2, 4, 6])
        B, qb = random_form(rng, n)
        a = arf(B, qb)
        seen.add(a)
        assert a == arf_bruteforce(B, qb)
        L = singular_lagrangian(B, qb)
        if a == 1:
            assert L is None
            continue
        assert len(L) == n // 2
        for u in range(1 << len(L)):  # q vanishes on the whole span
            v = 0
            for i, x in enumerate(L):
                if u >> i & 1:
                    v ^= x
            assert qval(B, qb, v) == 0
        assert all(bil(B, x, y) == 0 for x in L for y in L)
    assert seen == {0, 1}


def test_genera():
    L, A = L_genus(3), A_genus(3)
    assert L[1] == {(1, 0, 0): Fraction(1, 3)}
    assert L[2] == {(0, 1, 0): Fraction(7, 45), (2, 0, 0): Fraction(-1, 45)}
    assert L[3] == {(0, 0, 1): Fraction(62, 945), (1, 1, 0): Fraction(-13, 945), (3, 0, 0): Fraction(2, 945)}
    assert A[1] == {(1, 0, 0): Fraction(-1, 24)}
    assert A[2] == {(2, 0, 0): Fraction(7, 5760), (0, 1, 0): Fraction(-4, 5760)}


def test_leading_coefficient_of_L():
    L = L_genus(6)
    for k in range(1, 7):
        key = tuple(int(i == k - 1) for i in range(6))
        want = Fraction(2 ** (2 * k) * (2 ** (2 * k - 1) - 1), factorial(2 * k)) * abs(bernoulli(2 * k))
        assert L[k][key] == want


def test_ahat_equals_eells_kuiper_expression():
    L, A = L_genus(2), A_genus(2)
    rng = random.Random(3)
    for _ in range(20):
        p1, p2 = Fraction(rng.randint(-50, 50)), Fraction(rng.randint(-50, 50))
        sigma = evaluate(L[2], [p1, p2])
        assert evaluate(A[2], [p1, p2]) == (p1 ** 2 - 4 * sigma) / 896


def test_bP_orders():
    assert [bP_order(k) for k in (8, 12, 16, 20)] == [28, 992, 8128, 261632]
    assert [bP_order(k) for k in (3, 4, 6, 10, 14, 18)] == [1, 1, 1, 2, 1, 2]


def test_milnor_spheres_and_theta7():
    classes = {theta7_class(h) for h in range(60)}
    assert len(classes) == 16 and 1 in classes  # Milnor spheres give 16 of the 28 classes
    assert theta7_class(0) == theta7_class(1) == 0
    mu = eells_kuiper(0, 8)  # boundary of the E8 plumbing
    assert mu == Fraction(27, 28) and mu.denominator == bP_order(8)


def test_surgery_obstruction():
    assert surgery_obstruction(8, direct_sum(E8, E8)) == 2
    assert surgery_obstruction(8, direct_sum(E8, [[-2, 1], [1, 0]], [[-2, 1], [1, 0]])) == 1
    assert surgery_obstruction(7, None) == 0
    H2 = [0b10, 0b01]
    assert surgery_obstruction(6, (H2, [1, 1])) == 1
    assert surgery_obstruction(6, (H2, [0, 1])) == 0
