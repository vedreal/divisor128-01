"""Sum of positive divisors sigma(X) for up to 128 integers X < 2^62.

Reads /input/<id>.in (the only file there) and writes /output/<id>.out;
falls back to stdin/stdout for local testing. Standard library only.

Method: trial division by primes below 1000, deterministic Miller-Rabin
for < 2^64 (bases 2, 325, 9375, 28178, 450775, 9780504, 1795265022),
Pollard's rho with Brent cycle search and batched gcd, perfect-square
shortcut via isqrt, then sigma from the prime factorisation. Fully
deterministic: rho restarts use a fixed constant sequence.
"""
import os
import sys
from math import gcd, isqrt

# Primes below 1000 (simple sieve at import; ~168 primes).
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:: _i] = b"\x00" * len(_sieve[_i * _i:: _i])
SMALL = [i for i in range(1000) if _sieve[i]]
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin, exact for n < 2^64.

    Caller has already trial-divided by SMALL, so n has no prime
    factor below 1000 (or is itself prime below 10^6).
    """
    if n < 2:
        return False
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
    """One nontrivial factor of composite n (Brent, batched gcd)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            q = 1
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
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
        c += 1  # this polynomial cycled without a factor; try next


def factor(n, out):
    """Add prime factors of n to dict out (prime -> exponent)."""
    stack = [n]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        for p in SMALL:
            if p * p > n:
                break
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                out[p] = out.get(p, 0) + e
                if n == 1:
                    break
        if n == 1:
            continue
        if is_prime(n):
            out[n] = out.get(n, 0) + 1
            continue
        r = isqrt(n)
        if r * r == n:
            sub = {}
            factor(r, sub)
            for p, e in sub.items():
                out[p] = out.get(p, 0) + 2 * e
            continue
        d = rho(n)
        stack.append(d)
        stack.append(n // d)


def sigma(n):
    if n == 1:
        return 1
    fac = {}
    factor(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_path = out_path = None
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            in_path = "/input/" + name
            out_path = "/output/" + name[:-3] + ".out"
            break
    if in_path:
        with open(in_path, "rb") as f:
            data = f.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    xs = nums[1:1 + nums[0]]
    cache = {}
    lines = []
    for x in xs:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    text = "\n".join(lines) + "\n"
    if out_path:
        with open(out_path, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
