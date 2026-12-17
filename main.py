"""Factor batches of up to 128 integers below 2^62 into primes, fast.

Pipeline per number:
  1. Strip prime factors below 1000 with one gcd against their primorial
     (a single C-level gcd replaces 168 trial divisions).
  2. A remainder below 1000^2 with no small factor is prime outright.
  3. Larger remainders get a deterministic Miller-Rabin test whose base
     set shrinks with the size of the number (the seven-base set decides
     every integer below 2^64).
  4. Composites are split by Pollard's rho with Brent's cycle search and
     batched gcds (the product of differences is reduced modulo n only
     every fourth step).  Rho runs in budgeted chunks: between chunks a
     Pollard p-1 stage runs through the C-implemented pow() -- first with
     exponent lcm(1..2000), later extended to lcm(1..6000) -- because a
     factor p whose p-1 is smooth falls out of one pow() far cheaper
     than rho's sqrt(p) iterations.  Easy composites finish inside the
     first rho chunk and never pay for the p-1 stages.
  5. Perfect squares and cubes are recognised before splitting, so a
     squared prime near 2^31 costs an isqrt instead of a rho search.

Reads the single case file from $MAKEFUN_INPUT_DIR (default /input) and
writes the answers to $MAKEFUN_OUTPUT_DIR (default /output), one output
file per input case, factors in non-decreasing order.
"""

import os
from math import gcd, isqrt


def _primes_below(limit):
    """Sieve of Eratosthenes: every prime below `limit`."""
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit - 1) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    return [i for i in range(2, limit) if sieve[i]]


_SMALL_PRIMES = _primes_below(1000)
_PRIMORIAL = 1
for _p in _SMALL_PRIMES:
    _PRIMORIAL *= _p

# Pollard p-1 exponents, built lazily on first use: K1 = lcm(1..2000)
# and the ratio that extends it to lcm(1..6000).
_P_MINUS_1 = None


def _p_minus_1_exponents():
    global _P_MINUS_1
    if _P_MINUS_1 is None:
        k1 = 1
        ratio = 1
        for p in _primes_below(6000):
            power = p
            while power * p <= 2000:
                power *= p
            k1 *= power
            while power * p <= 6000:
                power *= p
                ratio *= p
        _P_MINUS_1 = (k1, ratio)
    return _P_MINUS_1


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62 (n odd, no factor < 1000)."""
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


class _BrentRho:
    """Pollard rho with Brent's cycle search, resumable in eval budgets.

    run(budget) advances at most about `budget` polynomial evaluations
    (checked at batch boundaries) and returns a nontrivial factor, or
    None when the budget ran out or this polynomial failed (failed=True).
    """

    __slots__ = ("n", "c", "y", "r", "x", "k", "advance_left", "failed")

    def __init__(self, n, c):
        self.n = n
        self.c = c
        self.y = 2
        self.r = 1
        self.x = 2
        self.k = 0
        self.advance_left = 1  # evaluations left in the advance phase
        self.failed = False

    def run(self, budget):
        n = self.n
        c = self.c
        y = self.y
        spent = 0
        while spent < budget:
            if self.advance_left:
                # Advance y by r steps away from the checkpoint x.
                steps = self.advance_left
                for _ in range(steps):
                    y = (y * y + c) % n
                spent += steps
                self.advance_left = 0
                self.k = 0
                continue
            # One batch of up to 128 steps, gcd of the difference product.
            x = self.x
            batch = self.r - self.k
            if batch > 128:
                batch = 128
            ys = y
            q = 1
            i = 0
            while i < batch:
                for _ in range(4 if batch - i >= 4 else batch - i):
                    y = (y * y + c) % n
                    q *= x - y
                    i += 1
                q %= n
            spent += batch
            self.k += batch
            g = gcd(q, n)
            if g != 1:
                self.y = y
                if g == n:
                    # The batch caught both factors (or a full collision):
                    # replay it step by step to isolate one factor.
                    g = 1
                    while g == 1:
                        ys = (ys * ys + c) % n
                        g = gcd(x - ys, n)
                    if g == n:
                        self.failed = True
                        return None
                return g
            if self.k >= self.r:
                self.x = y
                self.r <<= 1
                self.advance_left = self.r
        self.y = y
        return None


def _split(n):
    """Return a nontrivial factor of composite n (no prime factor < 1000)."""
    rho = _BrentRho(n, 1)
    # First chunk: easy composites (smallest factor up to ~2^20) finish
    # here and never pay for a p-1 stage.
    g = rho.run(2048)
    if g is not None:
        return g
    if n >= 1 << 44:
        k1, ratio = _p_minus_1_exponents()
        a = pow(2, k1, n)
        g = gcd(a - 1, n)
        if 1 < g < n:
            return g
        if g == n:
            # Both factors' p-1 are smooth: another base may split them.
            g = gcd(pow(3, k1, n) - 1, n)
            if 1 < g < n:
                return g
        else:
            # More rho before paying for the p-1 extension.
            g = rho.run(8192)
            if g is not None:
                return g
            if n >= 1 << 52:
                g = gcd(pow(a, ratio, n) - 1, n)
                if 1 < g < n:
                    return g
                if g == n:
                    g = gcd(pow(3, k1 * ratio, n) - 1, n)
                    if 1 < g < n:
                        return g
    # Rho to completion; a failed polynomial restarts with the next c.
    c = 1
    while True:
        g = rho.run(1 << 62)
        if g is not None:
            return g
        c += 1
        rho = _BrentRho(n, c)


def _factor_into(n, out):
    """Append the prime factors of n to `out` (unsorted)."""
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _SMALL_PRIMES:
            if p * p > g:
                break
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                g //= p
                if g == 1:
                    break
        if g > 1:
            # What is left of g is a single prime below 1000.
            while n % g == 0:
                out.append(g)
                n //= g
    if n == 1:
        return
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m < 1000000 or _is_prime(m):
            # m has no prime factor below 1000, so below 1000^2 it is prime.
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        c = round(m ** (1 / 3))
        for cand in (c - 1, c, c + 1):
            if cand > 1 and cand * cand * cand == m:
                stack.append(cand)
                stack.append(cand * cand)
                break
        else:
            d = _split(m)
            stack.append(d)
            stack.append(m // d)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        tokens = fh.read().split()
    count = int(tokens[0])
    cache = {}
    lines = []
    for token in tokens[1 : 1 + count]:
        n = int(token)
        line = cache.get(n)
        if line is None:
            factors = []
            _factor_into(n, factors)
            factors.sort()
            line = " ".join(map(str, factors))
            cache[n] = line
        lines.append(line)
    out_name = name.rsplit(".", 1)[0] + ".out" if "." in name else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
