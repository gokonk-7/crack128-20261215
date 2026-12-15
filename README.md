# Crack 128 Big Numbers — Primorial Gcd, p−1 Stages, Budgeted Brent Rho

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/gokonk-7/crack128-20261215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/gokonk-7/crack128-20261215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Prime factors of up to 128 integers below 2^62, in non-decreasing order,
in pure Python 3.13 (standard library only), least CPU time wins.

## How it works

1. **Primorial gcd strip.** One `gcd(n, product of the primes below 1000)`
   replaces 168 trial divisions; the gcd's own prime factors are then
   divided out of `n` with multiplicity. A remainder below 1000² with no
   small factor is prime outright, no primality test needed.
2. **Size-adaptive Miller–Rabin.** Deterministic base sets shrink with
   the number: (2, 7, 61) below 4.76·10⁹, five bases below 2.15·10¹²,
   six below 3.47·10¹², and the seven-base set that decides every
   integer below 2⁶⁴ above that — so strong pseudoprimes to small base
   sets and Carmichael numbers are still caught.
3. **Perfect powers first.** An `isqrt` check (and a cube-root check)
   splits squared and cubed primes before any search starts.
4. **Budgeted Brent rho with p−1 stages between chunks.** Composites are
   split by Pollard's rho with Brent's cycle search and batched gcds,
   the difference product reduced modulo n only every fourth step. Rho
   runs in evaluation budgets: after the first chunk (easy composites
   finish there and never pay more), a Pollard p−1 stage runs through
   the C-implemented `pow()` with exponent lcm(1..2000); after a longer
   rho chunk it extends to lcm(1..6000). A factor p whose p−1 is smooth
   falls out of one `pow()` far cheaper than rho's √p iterations, which
   is where the hard semiprimes are won.
5. **Duplicates are factored once** and cached by value.

Verified against all four public examples, plus synthetic mixes shaped
like the hidden tests (mostly primes, near 2⁶², small prime × large
prime, mid-sized products, prime powers, smooth numbers, uniform draws,
published strong pseudoprimes and Carmichael numbers), each answer
checked factor by factor: every factor prime, product equal to the
input, order non-decreasing.

## Run

```sh
mkdir -p /tmp/in /tmp/out
printf '3\n360\n999999937\n1000000016000000063\n' > /tmp/in/sample.in
MAKEFUN_INPUT_DIR=/tmp/in MAKEFUN_OUTPUT_DIR=/tmp/out python3 -P -s main.py
cat /tmp/out/sample.out
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

Without the environment variables it reads the single case file in
`/input` and writes the matching `.out` file in `/output`, as the
grader mounts them.

---

Built for a [make.fun](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) bounty. Join make.fun with my referral: https://make.fun/r/sqj6a0rx
