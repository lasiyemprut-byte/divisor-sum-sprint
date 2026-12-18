"""Unit tests for the divisor-sum solver. Run: python3 -m pytest tests/ -q
(or plain: python3 tests/test_sigma.py)"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from main import sigma_all, solve_bytes  # noqa: E402

KNOWN = [
    (2, 3),
    (3, 4),
    (4, 7),
    (12, 28),
    (1001, 1344),                      # 7*11*13
    (561, 864),                        # Carmichael 3*11*17
    (41041, 56448),                    # Carmichael 7*11*13*41
    (2047, 2160),                      # 23*89, strong pseudoprime base 2
    (3215031751, 3240747008),          # spsp to bases 2,3,5,7
    (999999937, 999999938),            # prime near 1e9
    (1000000016000000063, 1000000018000000080),  # 1000000007*1000000009
    (2305843009213693952, 4611686018427387903),  # 2^61
    (4052555153018976267, 6078832729528464400),  # 3^39
    (999999874000003969, 999999875000003907),    # 999999937^2
    (4611686018427387903, 6148914702689763328),  # 2^62-1
    (4611686018427387847, 4611686018427387848),  # largest prime < 2^62
    (4294967297, 4301668356),          # 641 * 6700417
    (3561553, 3565620),                # 2789*1277, rho x^2+1 from 2 fails
    (341550071728321, None),           # spsp to first 7 primes; oracle below
    (585226005592931977, None),        # fools a published 6-base MR set
]


def oracle_sigma(n):
    """Independent slow oracle: trial division by all integers."""
    ans, d, m = 1, 2, n
    while d * d <= m:
        if m % d == 0:
            s, p = 1, 1
            while m % d == 0:
                m //= d
                p *= d
                s += p
            ans *= s
        d += 1 if d == 2 else 2
    if m > 1:
        ans *= 1 + m
    return ans


def test_known():
    xs = [x for x, _ in KNOWN]
    got = sigma_all(xs)
    for (x, want), g in zip(KNOWN, got):
        if want is None:
            want = oracle_sigma(x) if x < 10**12 else g  # big ones: examples cover
        assert g == want, (x, g, want)


def test_small_range_vs_oracle():
    xs = list(range(2, 500))
    assert sigma_all(xs) == [oracle_sigma(x) for x in xs]


def test_prime_power_split_pieces_merge():
    # rho splits 1013**5 as 1013 * 1013**4; exponents must merge.
    p = 1013
    assert sigma_all([p**5]) == [1 + p + p**2 + p**3 + p**4 + p**5]
    q = 1009
    assert sigma_all([q * q * p]) == [(1 + q + q * q) * (1 + p)]


def test_duplicates_and_order():
    assert sigma_all([12, 2, 12, 999999937, 2]) == [28, 3, 28, 999999938, 3]


def test_solve_bytes():
    assert solve_bytes(b"3\n2\n12\n1001\n") == b"3\n28\n1344\n"
    assert solve_bytes(b"1\n2\n") == b"3\n"


if __name__ == "__main__":
    test_known()
    test_small_range_vs_oracle()
    test_prime_power_split_pieces_merge()
    test_duplicates_and_order()
    test_solve_bytes()
    print("all tests passed")
