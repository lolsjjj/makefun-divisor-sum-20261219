# Divisor Sum Sprint — primorial-gcd stripping + teleport-Brent rho

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/lolsjjj/makefun-divisor-sum-20261219/rank.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/lolsjjj/makefun-divisor-sum-20261219/reward.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

`main.py` reads the only file in `/input` (`<id>.in`: N, then N integers
X with 2 ≤ X < 2^62) and writes σ(X), the exact sum of all positive
divisors of each X, one per line to `/output/<id>.out`. Python 3.13,
standard library only, single file. Duplicate inputs are memoised.

## Algorithm

σ is multiplicative, so each X is factored and σ(X) is the product over
prime powers p^e of (p^(e+1) − 1)/(p − 1), in exact Python integers.

1. **Small factors in one gcd.** A single `gcd(X, primorial)` against the
   product of the primes below 1000 reveals every small prime factor at
   once. The gcd is squarefree, so its factors are read off by
   trial-dividing the much smaller gcd (stopping at its square root), and
   each factor is divided out of X completely to get its exponent.
2. **Exact primality.** The leftover is tested with the deterministic
   Miller–Rabin base set {2, 325, 9375, 28178, 450775, 9780504,
   1795265022}, proven for all n < 2^64, so strong pseudoprimes and
   Carmichael numbers are judged correctly. Base 2 runs first, so most
   composites fall to one modular exponentiation.
3. **Perfect powers.** A composite leftover that is a perfect square
   (exact `isqrt`) or cube (float approximation, then exact adjustment)
   is factored through its root — prime squares and cubes never enter a
   rho walk.
4. **Teleport-Brent Pollard rho.** Anything else is split with Pollard's
   rho in Brent's teleport form: the anchor sits at the start of blocks
   of 1, 2, 4, … iterates and every iterate is compared against it
   through a batched product of differences, one gcd per 256 steps. There
   is no advance phase whose iterates are never compared, and the
   product is reduced mod n only every 8 steps (unrolled). If x² + c
   closes its cycle without a factor, the next constant c = 2, 3, … is
   tried deterministically, so numbers that defeat x² + 1 still factor.

## Measured choices (local VM, Python 3.12; grader runs 3.13)

- Primorial gcd vs trial division on 62-bit primes: gcd against
  primorial(<1000) ≈ 1.5 µs vs ≈ 15.7 µs for 168 trial divisions.
  Widening to primorial(<10000) was rejected: the gcd itself costs
  ≈ 12.8 µs, more than it saves.
- Pollard forms on 16 semiprimes with both factors near 2^31, counted
  deterministically: teleport Brent needs 68,991 polynomial evaluations
  per semiprime vs 76,094 for the textbook advance-then-compare form
  (~9% fewer), and deferring the product reduction to every 8 steps
  removes seven of every eight Python-level mod operations in the inner
  loop.
- Simulated hard test (128 numbers: 7 semiprimes with both factors
  > 2^28 near 2^31, 4 semiprimes with a ~2^25 factor, 40 primes near
  2^62, 20 smooth / small-factor×large-prime, 20 prime squares and
  cubes, 20 products of three primes 2^12–2^20, strong pseudoprimes and
  Carmichael numbers, uniform draws): ≈ 0.31–0.36 s in-process,
  ≈ 0.35 s end-to-end as a subprocess — well inside the 1.4 s cap, on a
  mix deliberately heavier than the hidden tests describe.

## Correctness checks run

Brute-force σ for all X in 2..599; 300 random X < 10^7 against trial
division; known values including 12 → 28, 2^61 − 1 and 2^62 − 57
(primes), (2^31 − 1)², 3^39, 561 and other Carmichael numbers, strong
pseudoprimes 2047, 3215031751, 341550071728321, 585226005592931977 and
3825123056546413051, the x² + 1 failure case 2789 × 1277, semiprimes of
two ~2^31 primes, prime cubes and squares of semiprimes; the public
7-number example through a grader-style `/input` → `/output` layout run
as `python3 -P -s main.py` from `/`; two runs byte-identical.
