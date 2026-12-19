# SPDX-License-Identifier: MIT
"""Sum of divisors sigma(X) for up to 128 integers below 2^62.

Trial division by the primes below 1000, a deterministic Miller-Rabin
test for 64-bit integers, and Pollard's rho with Brent's cycle search,
restarting with a new constant when a cycle closes without a factor.
Perfect squares are split by an exact integer square root first.
"""
import os
from math import gcd, isqrt

# Miller-Rabin bases that decide primality for every n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i, v in enumerate(sieve) if v]


PRIMES = small_primes()


def is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        a %= n
        if a == 0:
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


def rho(n):
    """A nontrivial factor of composite n, by Brent's Pollard rho."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    """Add the prime factorization of n (no factor below 1000) to out."""
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factor(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    n, fac = x, {}
    for p in PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = e
            if n == 1:
                break
    if n > 1:
        factor(n, fac)
    s = 1
    for p, e in fac.items():
        s *= (p ** (e + 1) - 1) // (p - 1)
    return s


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache, lines = {}, []
    for x in nums[1:1 + nums[0]]:
        if x not in cache:
            cache[x] = sigma(x)
        lines.append(str(cache[x]))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
