"""Divisor Sum Sprint: sigma(X) for up to 128 integers X < 2^62, fast.

Reads /input/<id>.in, writes /output/<id>.out (falls back to stdin/stdout
when /input is absent, for local testing).

Method:
  1. strip small prime factors with a single gcd against their primorial,
  2. deterministic Miller-Rabin for < 2^64 (built-in modular pow),
  3. perfect square / cube shortcut for prime powers, a few Fermat
     steps for close-prime products,
  4. Pollard-Brent rho for the remaining composites, run in batches:
     one walk modulo the product of a small group of composites advances
     the whole group at once (CRT), in stages of growing iteration cap
     with regrouping between stages,
then sigma = product over prime powers p^e of (1 + p + ... + p^e),
with exponents merged when a prime arrives in several pieces.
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

_GROUP = 4
_BATCHM = 128
_CAPS = (64, 512, 4096, 32768, 262144, 2097152, 16777216)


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


def _classify(n, mult, factors, queue):
    """Record n**mult's prime factors, or queue it for batch rho.

    Usually n has no prime factor below 1000 (small factors are stripped
    first); Fermat split pieces may, and are still handled correctly.
    """
    if n == 1:
        return
    if _is_prime(n):
        factors.append((n, mult))
        return
    r = isqrt(n)
    if r * r == n:
        _classify(r, mult * 2, factors, queue)
        return
    r = round(n ** (1 / 3))
    for cand in (r - 1, r, r + 1):
        if cand > 1 and cand * cand * cand == n:
            _classify(cand, mult * 3, factors, queue)
            return
    # A few Fermat steps: splits close-prime products rho would grind on.
    a = isqrt(n) + 1
    for _ in range(32):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2 and a - b > 1:
            _classify(a - b, mult, factors, queue)
            _classify(a + b, mult, factors, queue)
            return
        a += 1
    queue.append([n, mult, factors])


def _strip_small(x, factors):
    """Divide out prime factors below 1000; return the leftover."""
    g = gcd(x, _PRIMORIAL)
    if g == 1:
        return x
    for p in _SMALL:
        if g == 1:
            break
        if p * p > g:
            # Remaining g is prime (all its factors are below 1000).
            e = 0
            while x % g == 0:
                x //= g
                e += 1
            factors.append((g, e))
            break
        if g % p == 0:
            e = 0
            while x % p == 0:
                x //= p
                e += 1
            while g % p == 0:
                g //= p
            factors.append((p, e))
    return x


def _remove_identity(items, target):
    for i, it in enumerate(items):
        if it is target:
            del items[i]
            return


def _batch_stage(queue, c, cap):
    """Run Pollard-Brent on all queued composites at once.

    The iteration y -> y^2 + c runs modulo N, the product of every queued
    composite; by CRT its residue modulo each composite is exactly that
    composite's own rho walk, so one big-int step advances all of them.
    Batched gcds of the differences extract factors; solved items are
    divided out of N (residues project down), so the modulus shrinks as
    work completes. Returns (still_queued, failed_this_polynomial).
    """
    active = list(queue)
    new_items = []
    failed = []
    if not active:
        return new_items, failed
    N = prod(it[0] for it in active)
    y = 2 % N
    r = 1
    iters = 0
    while active and iters < cap:
        x = y
        left = r
        while left >= 4:
            y = (y * y + c) % N
            y = (y * y + c) % N
            y = (y * y + c) % N
            y = (y * y + c) % N
            left -= 4
        while left:
            y = (y * y + c) % N
            left -= 1
        iters += r
        k = 0
        while k < r and active:
            ys = y
            q = 1
            m = _BATCHM if r - k > _BATCHM else r - k
            left = m
            while left >= 4:
                y = (y * y + c) % N
                q = q * (x - y) % N
                y = (y * y + c) % N
                q = q * (x - y) % N
                y = (y * y + c) % N
                q = q * (x - y) % N
                y = (y * y + c) % N
                q = q * (x - y) % N
                left -= 4
            while left:
                y = (y * y + c) % N
                q = q * (x - y) % N
                left -= 1
            iters += m
            k += m
            g = gcd(q, N)
            if g == 1:
                continue
            touched = []
            need_backtrack = False
            for it in active:
                d = gcd(g, it[0])
                if d > 1:
                    touched.append((it, d))
                    if d == it[0]:
                        need_backtrack = True
            if not need_backtrack:
                for it, d in touched:
                    _remove_identity(active, it)
                    N //= it[0]
                    _classify(d, it[1], it[2], new_items)
                    _classify(it[0] // d, it[1], it[2], new_items)
                if active:
                    y %= N
                    x %= N
                continue
            # Some item matched modulo both its factors within this batch:
            # replay the batch step by step to isolate the first match.
            yy = ys
            for _ in range(m):
                if not active:
                    break
                yy = (yy * yy + c) % N
                gg = gcd(x - yy, N)
                if gg == 1:
                    continue
                for it in list(active):
                    d = gcd(gg, it[0])
                    if d == 1:
                        continue
                    _remove_identity(active, it)
                    N //= it[0]
                    if d == it[0]:
                        failed.append(it)
                    else:
                        _classify(d, it[1], it[2], new_items)
                        _classify(it[0] // d, it[1], it[2], new_items)
                    if not active:
                        break
                    yy %= N
                    x %= N
                    y %= N
            if active:
                y %= N
                x %= N
        r <<= 1
    return active + new_items, failed


def _factor_all(unique_xs):
    """Return {x: [(prime, exponent), ...]} for each distinct x."""
    result = {}
    queue = []
    for x in unique_xs:
        factors = []
        result[x] = factors
        _classify(_strip_small(x, factors), 1, factors, queue)
    c = 1
    for cap in _CAPS:
        if not queue:
            break
        # Group similarly-sized composites: one batch walk advances a
        # whole group, and hard numbers cluster at the top sizes.
        queue.sort(key=lambda it: it[0], reverse=True)
        survivors = []
        for i in range(0, len(queue), _GROUP):
            rest, failed = _batch_stage(queue[i : i + _GROUP], c, cap)
            survivors.extend(rest)
            survivors.extend(failed)
        queue = survivors
        c += 1
    # Practically unreachable fallback: individual Brent, fresh constants.
    while queue:
        n, mult, factors = queue.pop()
        d = None
        while d is None:
            d = _brent(n, c)
            c += 1
        _classify(d, mult, factors, queue)
        _classify(n // d, mult, factors, queue)
    return result


def sigma_all(xs):
    cache = {}
    unique = []
    for x in xs:
        if x not in cache:
            cache[x] = None
            unique.append(x)
    factored = _factor_all(unique)
    for x in unique:
        # The same prime can arrive in several pieces (rho splitting
        # p * p**e, square roots, ...); merge exponents before sigma.
        merged = {}
        for p, e in factored[x]:
            merged[p] = merged.get(p, 0) + e
        ans = 1
        for p, e in merged.items():
            s, term = 1, 1
            for _ in range(e):
                term *= p
                s += term
            ans *= s
        cache[x] = ans
    return [cache[x] for x in xs]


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
