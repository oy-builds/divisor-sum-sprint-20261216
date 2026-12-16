import os
from math import gcd, isqrt

# Sieve primes up to 5000 once.  They serve three jobs: trial division
# (primes <= 1000, gated by one primorial gcd), and the Pollard p-1 stage
# exponent M = prod q**floor(log_q 5000) over primes q <= 5000.
_B = 5000
_sieve = bytearray(b"\x01") * (_B + 1)
_sieve[0:2] = b"\x00\x00"
for _i in range(2, isqrt(_B) + 1):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
PRIMES = [i for i in range(_B + 1) if _sieve[i]]
SMALL = [p for p in PRIMES if p <= 1000]
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p
P1_EXP = 1
for _q in PRIMES:
    _e = _q
    while _e * _q <= _B:
        _e *= _q
    P1_EXP *= _e
del _sieve, _i, _p, _q, _e


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64 (Sinclair's 7 bases)."""
    if n < 4294967296:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = ((d & -d).bit_length()) - 1
    d >>= s
    for a in bases:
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


def rho(n, c, y, r, rmax):
    """Brent's Pollard rho with batched gcd.

    Runs blocks of size r, 2r, ... while r <= rmax (rmax None = forever).
    Returns (factor, y, r): factor is None when the budget ran out, in
    which case (y, r) is the state to resume from.  A returned factor is
    a proper divisor of n, or n itself when this polynomial failed and
    the caller should retry with another constant.
    """
    _gcd = gcd
    while rmax is None or r <= rmax:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r:
            ys = y
            q = 1
            lim = 16 if r - k >= 16 else r - k
            for _ in range(lim):
                y = (y * y + c) % n
                q *= x - y
            g = _gcd(q, n)
            if g > 1:
                if g == n:
                    # Backtrack one step at a time to isolate the factor.
                    while True:
                        ys = (ys * ys + c) % n
                        g = _gcd(x - ys, n)
                        if g > 1:
                            break
                return g, y, r
            k += 16
        r <<= 1
    return None, y, r


def split(n):
    """Return a proper divisor of composite n (not a perfect square)."""
    # A short rho run first: it cheaply finds most factors up to ~2**20,
    # which the p-1 stage would otherwise be wasted on.  Keeping the
    # budget small gets hard semiprimes to the p-1 stage sooner; rho
    # resumes from its saved state afterwards, so nothing is repeated.
    c = 1 + (n % 997)
    g, y, r = rho(n, c, 2, 1, 512)
    if g is not None and g < n:
        return g
    if g is None:
        # Pollard p-1, stage 1 with B = 5000: one C-level pow.  It finds
        # a factor p whenever p - 1 is 5000-smooth, which for p near
        # 2**31 happens often enough to beat rho's Python loop.
        g = gcd(pow(2, P1_EXP, n) - 1, n)
        if 1 < g < n:
            return g
        if g == n:
            g = gcd(pow(3, P1_EXP, n) - 1, n)
            if 1 < g < n:
                return g
        g, y, r = rho(n, c, y, r, None)
        if g < n:
            return g
    # This polynomial closed its cycle without a factor; try others.
    for c in (1, 3, 5, 7, 11, 13):
        g, _, _ = rho(n, c, 2, 1, None)
        if g < n:
            return g
    raise ArithmeticError("factorisation failed")


def factor(n, out):
    """Add the prime factorisation of n into dict out {prime: exponent}."""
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
    d = split(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    """Sum of all positive divisors of x."""
    fac = {}
    m = x
    if gcd(m, PRIMORIAL) > 1:
        for p in SMALL:
            if p * p > m:
                break
            if m % p == 0:
                e = 0
                while m % p == 0:
                    m //= p
                    e += 1
                fac[p] = e
                if m == 1:
                    break
    if m > 1:
        factor(m, fac)
    total = 1
    for p, e in fac.items():
        if e == 1:
            total *= p + 1
        else:
            total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = []
    for token in data[1 : 1 + count]:
        x = int(token)
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        lines.append(str(ans))
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
