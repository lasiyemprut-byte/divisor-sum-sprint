"""Divisor Sum Sprint: sigma(X) for up to 128 integers X < 2^62, fast.

Reads /input/<id>.in, writes /output/<id>.out (falls back to stdin/stdout
when /input is absent, for local testing).

Method, per number:
  1. strip small prime factors with a single gcd against their primorial,
  2. deterministic Miller-Rabin for < 2^64 (built-in modular pow),
  3. perfect square / cube shortcut for prime powers,
  4. Pollard-Brent rho for the remaining composites,
then sigma = product over prime powers p^e of (1 + p + ... + p^e).
Duplicates within a run are answered from a cache. Fully deterministic.
"""
import os
import sys
from math import gcd, isqrt, prod


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit) if sieve[i]]


_SMALL = _primes_below(1000)
_PRIMORIAL = prod(_SMALL)

# Deterministic Miller-Rabin bases: [2, 7, 61] decides n < 2^32; the
# 7-base set decides every n < 2^64.
_MR_SMALL = (2, 7, 61)
_MR_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_SMALL if n < 4294967296 else _MR_BIG:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _brent(n, c):
    """One nontrivial factor of composite n via Pollard-Brent, or None if
    this polynomial's cycle closes without splitting n."""
    y, r, m = 2, 1, 128
    g = q = 1
    x = ys = 0
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            for _ in range(min(m, r - k)):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += m
        r <<= 1
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
        if g == n:
            return None
    return g


def _factor_into(n, mult, out):
    """Append (prime, exponent) pairs for n**mult to out."""
    if n == 1:
        return
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _SMALL:
            if p * p > g and g == 1:
                break
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                while g % p == 0:
                    g //= p
                out.append((p, e * mult))
                if n == 1:
                    return
    if _is_prime(n):
        out.append((n, mult))
        return
    r = isqrt(n)
    if r * r == n:
        _factor_into(r, mult * 2, out)
        return
    r = round(n ** (1 / 3))
    for cand in (r - 1, r, r + 1):
        if cand > 1 and cand * cand * cand == n:
            _factor_into(cand, mult * 3, out)
            return
    c = 1
    while True:
        d = _brent(n, c)
        if d is not None:
            break
        c += 1
    _factor_into(d, mult, out)
    _factor_into(n // d, mult, out)


def _sigma(x):
    factors = []
    _factor_into(x, 1, factors)
    ans = 1
    for p, e in factors:
        s, term = 1, 1
        for _ in range(e):
            term *= p
            s += term
        ans *= s
    return ans


def sigma_all(xs):
    cache = {}
    out = []
    for x in xs:
        v = cache.get(x)
        if v is None:
            v = cache[x] = _sigma(x)
        out.append(v)
    return out


def solve_bytes(data):
    nums = data.split()
    if not nums:
        return b""
    xs = [int(t) for t in nums[1 : 1 + int(nums[0])]]
    return "".join(f"{v}\n" for v in sigma_all(xs)).encode()


def main():
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "wb") as fh:
            fh.write(solve_bytes(data))
    else:
        sys.stdout.buffer.write(solve_bytes(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
