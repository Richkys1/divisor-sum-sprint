# SPDX-License-Identifier: MIT
"""Exact divisor sums sigma(X) for X < 2^62, as fast as plain Python allows.

The expensive part is factoring, and a Python loop is the slowest tool here,
so the pipeline leans on C-implemented big-integer work wherever it can:

  1. One gcd against the primorial of the primes <= 1000 strips every small
     factor (smooth numbers finish here; primes skip 168 trial divisions).
  2. A perfect-square check, so prime squares never reach Pollard rho, and
     deterministic Miller-Rabin for < 2^64 (the seven-base set, with the
     cheaper [2, 7, 61] set below 2^32 where semiprime factors live).
  3. Batch trial division to 100000: the primorial of those primes, reduced
     modulo the product of all remaining composites, gives each composite's
     small factors with one gcd apiece; chunked primorials then name them.
  4. Pollard's p-1 in stages (B = 1000, 2500, 5000, 10000) for the large
     composites left.  The exponentiation is built-in pow(), in C, and it
     cracks a good share of hard semiprimes for a fraction of rho's cost.
  5. Brent's Pollard rho with batched gcd for whatever survives, trying
     x^2 + c for c = 1, 2, ... so the known x^2 + 1 dead ends just move on.

Repeated X values are factored once.
"""
import os
from itertools import compress
from math import gcd, isqrt, prod


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return list(compress(range(limit + 1), sieve))


_SMALL = _primes_upto(1000)
_PRIMORIAL = prod(_SMALL)

_BASES_32 = (2, 7, 61)  # exact below 2^32
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # exact below 2^64
_prime_memo = {}


def _is_prime(n):
    """Deterministic primality for n < 2^64.  Callers have stripped factors
    <= 1000, so n is odd, not divisible by 3, and above 1000 (or n == 1)."""
    if n < 2:
        return False
    hit = _prime_memo.get(n)
    if hit is not None:
        return hit
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    result = True
    for a in _BASES_32 if n < 4294967296 else _BASES_64:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            result = False
            break
    _prime_memo[n] = result
    return result


def _pollard(n):
    """A nontrivial factor of composite n (no prime factor <= 1000)."""
    for c in range(1, 1000):
        y = c + 1
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                steps = r - k
                if steps > 64:
                    steps = 64
                for _ in range(steps):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g == n:
            # The batch overshot: replay its last steps one at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                continue  # this polynomial dead-ends on n; try the next c
        return g
    raise ArithmeticError("pollard rho failed")  # unreachable in practice


# Pollard p-1 stage ratios.  M(B) = product of p^e over primes p with
# p^e <= B < p^(e+1); raising to M(B) in stages means each stage multiplies
# the exponent by the primes whose prime power falls in that stage's range.
_PM1_STAGES = (1000, 2500, 5000, 10000)
_pm1_ratios = None


def _pm1_factor(n):
    """A nontrivial factor of n if some prime factor p has p-1 smooth
    enough, else None.  Staged so that when both factors of a semiprime
    qualify, the earlier stage usually separates them."""
    global _pm1_ratios
    if _pm1_ratios is None:
        buckets = [[] for _ in _PM1_STAGES]
        for p in _primes_upto(_PM1_STAGES[-1]):
            q = p
            while q <= _PM1_STAGES[-1]:
                for i, bound in enumerate(_PM1_STAGES):
                    if q <= bound:
                        buckets[i].append(p)
                        break
                q *= p
        _pm1_ratios = [prod(bucket) for bucket in buckets]
    a = 2
    for ratio in _pm1_ratios:
        a = pow(a, ratio, n)
        g = gcd(a - 1, n)
        if g == n:
            return None
        if g > 1:
            return g
    return None


def _batch_strip(jobs):
    """Trial-divide composite jobs by every prime <= 100000 at once.

    jobs are [value, owner_factors, multiplicity] with no factor <= 1000.
    Returns jobs for the remainders (still composite, now with no factor
    <= 100000) and pushes finished / prime / square remainders back through
    the classifier via the returned `again` list.
    """
    primes = _primes_upto(100000)
    chunks = [primes[i : i + 128] for i in range(0, len(primes), 128)]
    chunk_prods = [prod(chunk) for chunk in chunks]
    total = prod(job[0] for job in jobs)
    # primorial(100000) mod total: gcd(value, that) is the product of the
    # distinct primes <= 100000 dividing value, since value divides total.
    residue = 1
    for chunk_prod in chunk_prods:
        residue = residue * chunk_prod % total
    again = []
    still = []
    for value, owner, mult in jobs:
        g = gcd(value, residue)
        if g == 1:
            still.append([value, owner, mult])
            continue
        # Name the primes in g chunk by chunk, stopping once g is spent.
        # The first chunk is all <= 1000, already stripped, so start at 1.
        for chunk, chunk_prod in zip(chunks[1:], chunk_prods[1:]):
            if g == 1:
                break
            if gcd(g, chunk_prod) == 1:
                continue
            for p in chunk:
                if p > 1000 and g % p == 0:
                    while value % p == 0:
                        value //= p
                        owner.extend([p] * mult)
                    g //= p
                    if g == 1:
                        break
        if value == 1:
            continue
        again.append([value, owner, mult])
    return still, again


def _factor_all(values):
    """Prime factors (with multiplicity) for each distinct value in `values`,
    as a dict value -> factor list."""
    owners = {value: [] for value in values}
    # Jobs: [remainder, owner factor list, multiplicity].  A square pushes
    # its root with doubled multiplicity instead of factoring it twice.
    stack = []
    for value in values:
        owner = owners[value]
        m = value
        g = gcd(m, _PRIMORIAL)
        if g > 1:
            for p in _SMALL:
                if g % p == 0:
                    while m % p == 0:
                        m //= p
                        owner.append(p)
                    g //= p
                    if g == 1:
                        break
        if m > 1:
            stack.append([m, owner, 1])

    composites = []

    def classify(stack):
        while stack:
            value, owner, mult = stack.pop()
            if value == 1:
                continue
            root = isqrt(value)
            if root * root == value:
                stack.append([root, owner, mult * 2])
            elif _is_prime(value):
                owner.extend([value] * mult)
            else:
                composites.append([value, owner, mult])

    classify(stack)
    if len(composites) >= 8:
        still, again = _batch_strip(composites)
        composites = still
        classify(again)

    # Split composites one at a time; sub-factors go back through classify,
    # which may append fresh composites to the same list.
    index = 0
    while index < len(composites):
        value, owner, mult = composites[index]
        index += 1
        factor = None
        if value.bit_length() > 36:
            factor = _pm1_factor(value)
        if factor is None:
            factor = _pollard(value)
        classify(
            [
                [factor, owner, mult],
                [value // factor, owner, mult],
            ]
        )
    return owners


def _sigma(factors):
    result = 1
    factors = sorted(factors)
    i = 0
    while i < len(factors):
        p = factors[i]
        e = 1
        i += 1
        while i < len(factors) and factors[i] == p:
            e += 1
            i += 1
        result *= (p ** (e + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    values = list(map(int, data[1 : 1 + count]))
    factored = _factor_all(list(dict.fromkeys(values)))
    answers = [_sigma(factored[value]) for value in values]
    text = "\n".join(map(str, answers)) + "\n"
    with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
        fh.write(text.encode())


if __name__ == "__main__":
    main()
