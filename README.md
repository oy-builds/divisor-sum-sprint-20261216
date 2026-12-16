[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/oy-builds/divisor-sum-sprint-20261216/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/oy-builds/divisor-sum-sprint-20261216/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# Divisor Sum Sprint: Fastest Python

`main.py` reads the single `/input/<id>.in` file (N, then N integers
X with 2 <= X < 2^62; `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`
override the directories for local grading) and writes sigma(X), the
sum of all positive divisors of each X, one per line to
`/output/<id>.out`.

Factorisation, tuned for CPU time in pure Python 3.13:

- Small factors (primes <= 1000) are gated by a single gcd against
  their primorial, so prime and hard-semiprime inputs skip the trial
  division loop entirely.
- Perfect squares are split by `isqrt` before any primality test, so
  squares of large primes cost nothing.
- Primality is deterministic Miller-Rabin for < 2^64 (Sinclair's seven
  bases; the 2/7/61 set below 2^32), using C-level `pow`.
- Composites get a short Brent Pollard-rho run (batched gcd, product
  accumulated unreduced) that finds factors up to about 2^20, then a
  Pollard p-1 stage with B = 5000 as a single C-level `pow` — for a
  prime factor near 2^31, p - 1 is 5000-smooth often enough that this
  beats rho's Python loop — then rho resumes from its saved state
  with no work repeated. A polynomial that closes without a factor is
  replaced by another constant.
- sigma is the product of (p^(e+1) - 1) / (p - 1) in exact integers,
  and repeated inputs are cached.
