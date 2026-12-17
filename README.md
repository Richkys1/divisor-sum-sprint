# Divisor Sum Sprint

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?ref=xmc7n7gx)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Richkys1/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?ref=xmc7n7gx)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Richkys1/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?ref=xmc7n7gx)

Exact sums of divisors, sigma(X), for up to 128 integers X below 2^62 — in
pure Python, as fast as I could make it. Built for the
[make.fun bounty](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?ref=xmc7n7gx)
"Divisor Sum Sprint: Fastest Python" ($2.01 in USDC).

Referral code: `xmc7n7gx`

## How it works

Sigma needs the prime factorization, and a Python loop is the slowest tool
available, so the pipeline leans on C-implemented big-integer work:

1. **Primorial gcd** — one gcd against the product of the primes up to 1000
   strips every small factor. Smooth numbers finish here; large primes skip
   168 trial divisions.
2. **Squares and Miller-Rabin** — a perfect-square check keeps prime squares
   away from Pollard rho, and deterministic Miller-Rabin for < 2^64 (the
   seven-base set; [2, 7, 61] below 2^32) settles primality, strong
   pseudoprimes included.
3. **Batch trial division to 100,000** — the primorial of those primes,
   reduced modulo the product of all remaining composites, hands each
   composite its small factors with a single gcd; chunked primorials then
   name the individual primes.
4. **Pollard's p-1, staged** — for the large composites left, staged
   exponentiation with built-in `pow()` (B = 1000, 2500, 5000, 10000) cracks
   a good share of hard semiprimes for a fraction of rho's cost.
5. **Brent's Pollard rho** with batched gcd for whatever survives, trying
   x^2 + c for c = 1, 2, ... so the known x^2 + 1 dead ends just move on.

Repeated values are factored once. Answers are exact integers, one per line,
in input order.

## Running it

The entrypoint is `main.py` at the repository root, run as
`python3 -P -s main.py`. It reads the single `.in` file in
`$MAKEFUN_INPUT_DIR` (default `/input`) — first line N, then N lines each
holding one X — and writes sigma(X) lines to the matching `.out` file in
`$MAKEFUN_OUTPUT_DIR` (default `/output`). Standard library only, no network.

## Verification

- All four public examples from the bounty kit reproduce byte-for-byte.
- 585 fuzz cases checked against independent oracles: naive divisor sums for
  small values, and construction-known sigma for random hard semiprimes,
  medium prime products, prime powers, squares, smooth numbers, Carmichael
  numbers and strong pseudoprimes — zero mismatches.
- Re-run under `python3 -P -s` as uid 65534 with the examples still exact.

## License

MIT — see [LICENSE](LICENSE).
