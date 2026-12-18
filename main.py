# Divisor Sum Sprint
# Reads N then N integers (2 <= X < 2^62) and prints, for each X,
# the sum of all positive divisors of X, one per line.
# Factorisation: small-prime trial division, deterministic Miller-Rabin
# for 64-bit integers, and Brent's Pollard Rho for hard composites.
import os
import sys
from math import gcd, isqrt

# Deterministic Miller-Rabin base set for n < 2^64 (7 bases suffice,
# which keeps primality proofs on 62-bit inputs to 7 modular powers).
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, ok in enumerate(sieve) if ok]


_SMALL = _small_primes()


def is_prime(n):
    if n < 2:
        return False
    for p in _SMALL:
        if n % p == 0:
            return n == p
        if p * p > n:
            return True
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in _BASES:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard(n):
    """Return a nontrivial factor of composite n (Brent's variant)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    # Deterministic pseudo-random stream, reseeded per call from n so
    # repeated runs over the same input behave identically.
    seed = (n ^ 0x9E3779B97F4A7C15) & ((1 << 64) - 1)

    def rnd(mod):
        nonlocal seed
        seed = (seed * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        return seed % mod

    while True:
        y = rnd(n)
        c = rnd(n - 1) + 1
        m = 128
        g = 1
        r = 1
        q = 1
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
        if g != n:
            return g
        # else retry with fresh parameters


def _factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = _pollard(n)
    _factor(d, out)
    _factor(n // d, out)


_cache = {}


def sigma(x):
    """Sum of all positive divisors of x."""
    if x <= 1:
        return x
    cached = _cache.get(x)
    if cached is not None:
        return cached
    n = x
    result = 1
    for p in _SMALL:
        if p * p > n:
            break
        if n % p == 0:
            term = 1
            power = 1
            while n % p == 0:
                n //= p
                power *= p
                term += power
            result *= term
            if n == 1:
                break
    if n > 1:
        if is_prime(n):
            result *= n + 1
        else:
            factors = []
            _factor(n, factors)
            factors.sort()
            i = 0
            while i < len(factors):
                p = factors[i]
                term = 1
                power = 1
                while i < len(factors) and factors[i] == p:
                    i += 1
                    power *= p
                    term += power
                result *= term
    _cache[x] = result
    return result


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    # First number is the count when it matches the remaining values.
    if nums[0] == len(nums) - 1:
        nums = nums[1:]
    return ("\n".join(str(sigma(x)) for x in nums) + "\n").encode()


def main():
    # Grader file mode: /input/<id>.in -> /output/<id>.out
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open(os.path.join("/input", name), "rb") as fh:
                answer = solve(fh.read())
            with open(os.path.join("/output", name[:-3] + ".out"), "wb") as fh:
                fh.write(answer)
        return
    sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
