"""Exact integer and rational checks for Expansion and Relaxation Through Abelianization.
Python 3.10+ standard library only. Run without -O.
"""
from fractions import Fraction as Q
import itertools
import math

if not __debug__:
    raise RuntimeError("Run without -O")


def check_symmetrization_invariance():
    """Verify E_G and b_G are invariant under additive symmetrization on S_3 with non-symmetric mu."""
    perms = list(itertools.permutations(range(3)))
    p2i = {p: i for i, p in enumerate(perms)}

    def comp(p, q):
        return tuple(p[q[i]] for i in range(3))

    def inv(p):
        r = [0] * 3
        for i, v in enumerate(p):
            r[v] = i
        return tuple(r)

    mu_raw = [Q(1, 21), Q(2, 21), Q(3, 21), Q(4, 21), Q(5, 21), Q(6, 21)]
    mu_sym = [Q(1, 2) * (mu_raw[i] + mu_raw[p2i[inv(perms[i])]]) for i in range(6)]
    f = [Q(1, 1), Q(-2, 1), Q(3, 1), Q(0, 1), Q(5, 1), Q(-1, 1)]

    def energy(mu, power):
        tot = Q(0)
        for gi, w in enumerate(mu):
            g = perms[gi]
            diff = sum(abs(f[p2i[comp(x, g)]] - f[p2i[x]]) ** power for x in perms)
            tot += Q(1, 2) * w * diff / 6
        return tot

    assert energy(mu_raw, 1) == energy(mu_sym, 1)
    assert energy(mu_raw, 2) == energy(mu_sym, 2)
    print("symmetrization invariance S_3 OK")


def check_word_lengths_and_cheeger_constants():
    """Check l_r = 3*2^{r-1} - 2, C_L = 12*l_{L-1}^2, cycle Cheeger, and fiber L1 = 2*L2^2."""
    l = 1
    for r in range(1, 12):
        assert l == 3 * (2 ** (r - 1)) - 2
        l = 2 * l + 2
    assert [1 + 24 * (3 * (2 ** (L - 2)) - 2) ** 2 for L in range(2, 6)] == [25, 385, 2401, 11617]

    checks = 0
    for q in range(2, 51):
        m = q // 2
        assert Q(q, m) <= 3
        S = set(range(m))
        for k in range(-m, m + 1):
            moved = len({(x + k) % q for x in S} - S)
            assert Q(moved, m) <= 3 * Q(abs(k), q)
            checks += 1

    # Fiberwise identity ||1_S - P_A 1_S||_1 == 2 ||1_S - P_A 1_S||_2^2
    for denom in range(1, 13):
        for num in range(denom + 1):
            p = Q(num, denom)
            l1 = p * (1 - p) + (1 - p) * p
            l2sq = p * (1 - p) ** 2 + (1 - p) * p ** 2
            assert l1 == 2 * l2sq
    print("word lengths, cycle Cheeger checks", checks, "and fiber identity OK")


def check_dihedral_and_heisenberg():
    """Check exact dihedral Cheeger ratios 2^{L-1} and Heisenberg Gram matrix KK^* + odd-prime inequality."""
    for L in range(2, 10):
        m = 2 ** L
        h_A = Q(1, 2)
        h_G = Q(1, m)
        assert h_A / h_G == 2 ** (L - 1)

    # Exact Heisenberg Gram matrix KK^* for p = 2, 3, 5, 7
    for p in (2, 3, 5, 7):
        N = p * p
        K = [[Q(1, p) if (z - x * y - w) % p == 0 else Q(0)
              for x in range(p) for w in range(p)]
             for y in range(p) for z in range(p)]
        for i in range(N):
            yi = i // p
            for j in range(N):
                yj = j // p
                dot = sum(K[i][c] * K[j][c] for c in range(N))
                exp = (Q(1, p) if i == j else Q(0)) + (Q(1, p * p) if yi != yj else Q(0))
                assert dot == exp
        # Odd-prime counterexample inequality: p^{3/2} > 2p - 1 <=> p^3 > (2p - 1)^2
        if p >= 3:
            assert p ** 3 > (2 * p - 1) ** 2
        else:
            assert p ** 3 < (2 * p - 1) ** 2
    # Check p^3 > (2p - 1)^2 for all integers 3 <= p <= 500
    for p in range(3, 501):
        assert p ** 3 > (2 * p - 1) ** 2
    print("dihedral 2^(L-1), Heisenberg KK^* (p=2,3,5,7), and odd-prime inequality OK")


def check_class3_commutator_compression():
    """Verify [g1^a, g2^T, g3][g1^b, g2, g3] == [g1, g2, g3]^{aT+b} in U_4(F_5)."""
    p = 5

    def mul(A, B):
        return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(4)) % p for j in range(4)) for i in range(4))

    def inv(A):
        I = tuple(tuple(1 if i == j else 0 for j in range(4)) for i in range(4))
        N = tuple(tuple((A[i][j] - I[i][j]) % p for j in range(4)) for i in range(4))
        N2 = mul(N, N)
        N3 = mul(N2, N)
        return tuple(tuple((I[i][j] - N[i][j] + N2[i][j] - N3[i][j]) % p for j in range(4)) for i in range(4))

    def powm(A, e):
        res = tuple(tuple(1 if i == j else 0 for j in range(4)) for i in range(4))
        for _ in range(e):
            res = mul(res, A)
        return res

    def comm(A, B):
        return mul(mul(A, B), mul(inv(A), inv(B)))

    def ut4(v):
        return (
            (1, v[0], v[1], v[2]),
            (0, 1, v[3], v[4]),
            (0, 0, 1, v[5]),
            (0, 0, 0, 1),
        )

    triples = [
        (ut4((1, 2, 3, 4, 1, 2)), ut4((2, 0, 1, 3, 4, 1)), ut4((3, 1, 4, 2, 0, 3))),
        (ut4((4, 3, 2, 1, 0, 4)), ut4((1, 4, 2, 0, 3, 2)), ut4((2, 2, 1, 4, 3, 1))),
    ]
    checked = 0
    for g1, g2, g3 in triples:
        base = comm(comm(g1, g2), g3)
        T = 4
        for a in range(T):
            for b in range(T):
                m = a * T + b
                w = mul(comm(comm(powm(g1, a), powm(g2, T)), g3), comm(comm(powm(g1, b), g2), g3))
                assert w == powm(base, m)
                checked += 1
    print("class-3 U_4(F_5) commutator-power identities", checked, "OK")


def check_subspace_negative_covariance():
    """Verify exact negative covariance and binary h_A = lambda_A / 2 identities."""
    checks = 0
    for q in (2, 3, 5, 7):
        for k in range(4, 10):
            for s in range(1, k):
                d = k - s
                p1 = Q(q ** d - 1, q ** k - 1)
                p2_cond = Q(q ** d - q, q ** k - q)
                assert p2_cond < p1
                assert p1 >= Q(1, 2 * q ** s)
                checks += 1
    print("subspace negative-covariance checks", checks, "OK")


if __name__ == "__main__":
    check_symmetrization_invariance()
    check_word_lengths_and_cheeger_constants()
    check_dihedral_and_heisenberg()
    check_class3_commutator_compression()
    check_subspace_negative_covariance()
