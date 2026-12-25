"""surgerylab.py: algorithms from simply connected surgery theory. Standard library only.

Contents
  1. Integral symmetric forms: determinant, inertia, signature, classification of
     indefinite unimodular lattices.
  2. Quadratic forms over F_2: symplectic basis, Arf invariant, and a totally singular
     Lagrangian (the algebraic data needed to finish surgery in dimension 4m+2).
  3. Hirzebruch genera (L and A-hat) as exact polynomials in the Pontryagin classes.
  4. Eells-Kuiper invariant and Milnor spheres.
  5. Orders of the Kervaire-Milnor groups bP_k, and the simply connected surgery
     obstruction in L_n(1).
"""
import sys
from fractions import Fraction
from math import comb, factorial, prod


# ---------- 1. Integral symmetric forms ----------

def det(M):
    """Exact determinant of an integer matrix (Bareiss fraction-free elimination)."""
    n = len(M)
    if n == 0:
        return 1
    A, sign, prev = [r[:] for r in M], 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            swap = next((i for i in range(k + 1, n) if A[i][k]), None)
            if swap is None:
                return 0
            A[k], A[swap], sign = A[swap], A[k], -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[-1][-1]


def inertia(M):
    """(n_plus, n_minus, n_zero) of a symmetric matrix, by congruence diagonalization over Q."""
    A = [[Fraction(x) for x in r] for r in M]
    n, pos, neg, active = len(A), 0, 0, list(range(len(A)))
    while active:
        i = next((i for i in active if A[i][i] != 0), None)
        if i is None:  # zero diagonal: replace e_i by e_i + e_j to create a nonzero pivot
            pair = next(((i, j) for i in active for j in active if i < j and A[i][j] != 0), None)
            if pair is None:
                break  # the rest is the radical
            i, j = pair
            for k in range(n):
                A[i][k] += A[j][k]
            for k in range(n):
                A[k][i] += A[k][j]
        d = A[i][i]
        pos, neg = pos + (d > 0), neg + (d < 0)
        active.remove(i)
        for j in active:  # e_j <- e_j - (A_ji / d) e_i
            f = A[j][i] / d
            for k in range(n):
                A[j][k] -= f * A[i][k]
            for k in range(n):
                A[k][j] -= f * A[k][i]
    return pos, neg, len(active)


def signature(M):
    p, q, _ = inertia(M)
    return p - q


def is_unimodular(M):
    return abs(det(M)) == 1


def is_even(M):
    return all(M[i][i] % 2 == 0 for i in range(len(M)))


def direct_sum(*Ms):
    n = sum(len(M) for M in Ms)
    out, o = [[0] * n for _ in range(n)], 0
    for M in Ms:
        for i, r in enumerate(M):
            out[o + i][o:o + len(M)] = r
        o += len(M)
    return out


HYPERBOLIC = [[0, 1], [1, 0]]


def _e8():
    """Cartan matrix of E8: a 7-chain 0-...-6 with node 7 attached to node 2."""
    M = [[2 if i == j else 0 for j in range(8)] for i in range(8)]
    for a, b in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (2, 7)]:
        M[a][b] = M[b][a] = -1
    return M


E8 = _e8()


def classify_unimodular(M):
    """Isometry class of an indefinite unimodular lattice (Milnor-Husemoller, Ch. II)."""
    p, q, z = inertia(M)
    if z or not is_unimodular(M):
        raise ValueError("form is not unimodular")
    if p == 0 or q == 0:
        return f"definite of rank {p + q}: not determined by rank and signature"
    if is_even(M):
        k = (p - q) // 8
        return f"{abs(k)} {'E8' if k >= 0 else '-E8'} + {min(p, q)} H  (even)"
    return f"{p} <1> + {q} <-1>  (odd)"


# ---------- 2. Quadratic forms over F_2 ----------
# A vector is a bitmask. B is a list of row bitmasks (alternating, nondegenerate);
# qb[i] = q(e_i); q(x + y) = q(x) + q(y) + B(x, y).

def _par(x):
    return bin(x).count("1") & 1


def bil(B, u, v):
    return sum(_par(B[i] & v) for i in range(len(B)) if u >> i & 1) & 1


def qval(B, qb, v):
    idx = [i for i in range(len(B)) if v >> i & 1]
    cross = sum(B[i] >> j & 1 for a, i in enumerate(idx) for j in idx[a + 1:])
    return (sum(qb[i] for i in idx) + cross) & 1


def symplectic_basis(B):
    """Pairs (a_i, b_i) with B(a_i, b_i) = 1 and all other pairings 0. Raises if B is degenerate."""
    rest, pairs = [1 << i for i in range(len(B))], []
    while rest:
        a = rest.pop()
        j = next((k for k, w in enumerate(rest) if bil(B, a, w)), None)
        if j is None:
            raise ValueError("form is degenerate or of odd dimension")
        b = rest.pop(j)
        pairs.append((a, b))
        rest = [w ^ (bil(B, w, b) * a) ^ (bil(B, w, a) * b) for w in rest]
    return pairs


def arf(B, qb):
    """Arf invariant: sum of q(a_i) q(b_i) over a symplectic basis."""
    return sum(qval(B, qb, a) & qval(B, qb, b) for a, b in symplectic_basis(B)) & 1


def arf_bruteforce(B, qb):
    """Arf invariant as the value q takes on a majority of F_2^n (checks `arf`)."""
    ones = sum(qval(B, qb, v) for v in range(1 << len(B)))
    return int(ones > (1 << len(B)) // 2)


def singular_lagrangian(B, qb):
    """If Arf = 0, return n/2 independent vectors spanning a subspace L with B|L = 0 and q|L = 0.

    Geometrically: classes in the middle homology represented by embedded spheres with
    trivial normal bundle, on which surgery can be performed. Returns None if Arf = 1.
    """
    out, bad = [], []
    for a, b in symplectic_basis(B):
        qa, qb_ = qval(B, qb, a), qval(B, qb, b)
        if qa == 0:
            out.append(a)
        elif qb_ == 0:
            out.append(b)
        else:
            bad.append((a, b))
    if len(bad) % 2:
        return None
    for (a1, b1), (a2, b2) in zip(bad[::2], bad[1::2]):
        out += [a1 ^ a2, b1 ^ b2]  # q = 1 + 1 = 0 and B(a1+a2, b1+b2) = 0
    return out


# ---------- 3. Hirzebruch genera ----------

def bernoulli(n):
    """Bernoulli number B_n as a Fraction (B_1 = -1/2)."""
    B = [Fraction(1)]
    for m in range(1, n + 1):
        B.append(-sum(comb(m + 1, j) * B[j] for j in range(m)) / (m + 1))
    return B[n]


def _var(i, K):
    return {tuple(1 if j == i - 1 else 0 for j in range(K)): Fraction(1)}


def _padd(a, b, c=1):
    r = dict(a)
    for e, v in b.items():
        r[e] = r.get(e, 0) + c * v
    return {e: v for e, v in r.items() if v}


def _weight(e):
    return sum((i + 1) * x for i, x in enumerate(e))


def _pmul(a, b, K):
    r = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = tuple(x + y for x, y in zip(ea, eb))
            if _weight(e) <= K:
                r[e] = r.get(e, 0) + ca * cb
    return r


def genus(K, q):
    """Multiplicative sequence K_0..K_K for the series Q(z) = sum q[n] z^n (q[0] = 1).

    Each K_j is a dict {(e_1, ..., e_K): coefficient} meaning sum c * p_1^e_1 ... p_K^e_K.
    Method: log prod Q(z_i) = sum c_n P_n, P_n the power sums of the z_i (Pontryagin roots
    squared), rewritten in p_i = e_i(z) with Newton's identities, then exponentiated.
    """
    c = [Fraction(0)] * (K + 1)
    for n in range(1, K + 1):  # z Q'/Q = sum n c_n z^n
        c[n] = q[n] - sum((j * c[j] * q[n - j] for j in range(1, n)), Fraction(0)) / n
    P = [None]
    for k in range(1, K + 1):
        t = {}
        for i in range(1, k):
            t = _padd(t, _pmul(_var(i, K), P[k - i], K), (-1) ** (i - 1))
        P.append(_padd(t, _var(k, K), (-1) ** (k - 1) * k))
    X = {}
    for i in range(1, K + 1):
        X = _padd(X, P[i], c[i])
    zero = (0,) * K
    total, term = {zero: Fraction(1)}, {zero: Fraction(1)}
    for n in range(1, K + 1):
        term = {e: v / n for e, v in _pmul(term, X, K).items()}
        total = _padd(total, term)
    out = [{} for _ in range(K + 1)]
    for e, v in total.items():
        out[_weight(e)][e] = v
    return out


def L_genus(K):
    """Hirzebruch L-polynomials, Q(z) = sqrt(z)/tanh(sqrt(z)). L_k(p) evaluates to the signature."""
    return genus(K, [Fraction(4) ** n * bernoulli(2 * n) / factorial(2 * n) for n in range(K + 1)])


def A_genus(K):
    """A-hat polynomials, Q(z) = (sqrt(z)/2)/sinh(sqrt(z)/2)."""
    return genus(K, [(Fraction(2) ** (1 - 2 * n) - 1) * bernoulli(2 * n) / factorial(2 * n)
                     for n in range(K + 1)])


def evaluate(poly, ps):
    """Evaluate a genus polynomial at numeric Pontryagin numbers ps = [p_1, p_2, ...]."""
    return sum(c * prod(Fraction(p) ** x for p, x in zip(ps, e)) for e, c in poly.items())


def format_poly(poly):
    terms = []
    for e, c in sorted(poly.items(), reverse=True):
        mon = "*".join(f"p{i + 1}" + (f"^{x}" if x > 1 else "") for i, x in enumerate(e) if x)
        terms.append(f"{c}" + (f"*{mon}" if mon else ""))
    return " + ".join(terms) or "0"


# ---------- 4. Eells-Kuiper invariant ----------

def eells_kuiper(p1sq, sigma):
    """mu(M) = (p_1^2 - 4 sigma) / 896 mod 1 for M = boundary of a spin 8-manifold W.

    Here p1sq = <p_1(W)^2, [W, M]> and sigma = signature of W, and M must be a homotopy
    sphere so that p_1^2 makes sense. For closed spin W, A-hat(W) = (p_1^2 - 4 sigma)/896
    is an integer, which is why mu is well defined mod 1.
    """
    return Fraction(p1sq - 4 * sigma, 896) % 1


def milnor_sphere_mu(h, j):
    """mu of the boundary of the D^4-bundle over S^4 with Euler number h + j and p_1 = 2(h - j).

    This is a homotopy sphere exactly when h + j = 1 (intersection form (1), signature 1).
    """
    if h + j != 1:
        raise ValueError("boundary is a homotopy sphere only if h + j = 1")
    return eells_kuiper(4 * (h - j) ** 2, 1)


def theta7_class(h):
    """Class of the Milnor sphere M_{h,1-h} in Theta_7 = Z/28 (up to orientation convention).

    The class is h(h-1)/2 mod 28. Only 16 of the 28 classes occur this way (Eells-Kuiper);
    the generator is the boundary of the E8 plumbing, see `eells_kuiper(0, 8)`.
    """
    return int(milnor_sphere_mu(h, 1 - h) * 28) % 28


# ---------- 5. Kervaire-Milnor groups and the surgery obstruction ----------

KERVAIRE_DIMS = {2, 6, 14, 30, 62, 126}  # dimensions with a framed manifold of Kervaire invariant 1


def bP_order(k):
    """Order of bP_k in Theta_{k-1}: homotopy spheres bounding parallelizable k-manifolds."""
    if k % 2:
        return 1
    if k % 4 == 2:
        return 1 if k in KERVAIRE_DIMS else 2
    if k == 4:
        return 1
    m = k // 4
    num = (4 * abs(bernoulli(2 * m)) / m).numerator
    return 2 ** (2 * m - 2) * (2 ** (2 * m - 1) - 1) * num


def surgery_obstruction(n, form):
    """Simply connected surgery obstruction of a degree-one normal map M^n -> X^n, n >= 5.

    form: for n = 0 mod 4, the integer matrix of the intersection form on the kernel
    (even, unimodular); for n = 2 mod 4, a pair (B, qb) describing the Kervaire form.
    Returns the element of L_n(1) = Z, Z/2 or 0. The map is normally bordant to a homotopy
    equivalence exactly when this is 0.
    """
    if n % 4 == 0:
        if not (is_unimodular(form) and is_even(form)):
            raise ValueError("kernel form must be even and unimodular")
        return signature(form) // 8
    if n % 4 == 2:
        return arf(*form)
    return 0


# ---------- command line ----------

def _matrix(s):
    return [[int(x) for x in r.split()] for r in s.split(";")]


def main(argv):
    if len(argv) < 3:
        return print("usage: python surgerylab.py bp K | theta7 H | L K | A K | sig 'a b; c d' | arf 'B rows' 'q values'")
    cmd, a = argv[1], argv[2:]
    if cmd == "bp":
        print(bP_order(int(a[0])))
    elif cmd == "theta7":
        print(theta7_class(int(a[0])))
    elif cmd in ("L", "A"):
        for k, poly in enumerate((L_genus if cmd == "L" else A_genus)(int(a[0]))):
            print(f"{cmd}_{k} = {format_poly(poly)}")
    elif cmd == "sig":
        M = _matrix(a[0])
        print("det", det(M), "inertia", inertia(M), "signature", signature(M))
    elif cmd == "arf":
        B = [sum(b << j for j, b in enumerate(r)) for r in _matrix(a[0])]
        qb = [int(x) for x in a[1].split()]
        print("Arf =", arf(B, qb), "| Lagrangian:", singular_lagrangian(B, qb))
    else:
        print("unknown command")


if __name__ == "__main__":
    main(sys.argv)
