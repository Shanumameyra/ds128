# ds128

[![make.fun](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/c/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/Shanumameyra/ds128/rank.svg)](https://make.fun/c/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/Shanumameyra/ds128/reward.svg)](https://make.fun/c/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Sum of all positive divisors sigma(X) for up to 128 integers
`2 <= X <= 2^62 - 1`, in Python 3 standard library only.

Method: trial division by the primes below 1000, an exact integer
square-root split for perfect squares, a deterministic Miller-Rabin
test for 64-bit integers (bases 2, 325, 9375, 28178, 450775,
9780504, 1795265022), and Pollard's rho with Brent's cycle search
and batched gcd, restarting with a new constant when a cycle closes
without a factor. Sigma is the product of `(p^(e+1) - 1) / (p - 1)`
over the prime factorization, in exact integer arithmetic.

Run: `python3 -P -s main.py` reads the single `.in` file in
`$MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching
`.out` file in `$MAKEFUN_OUTPUT_DIR` (default `/output`), one
sigma value per line.

License: MIT (see `LICENSE`).
