# divisor-sum-sprint

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/lasiyemprut-byte/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/lasiyemprut-byte/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fastest Python sigma(X) — sum of divisors — for up to 128 integers below
2^62. Small factors are stripped with one gcd against a primorial,
primality is decided by deterministic Miller-Rabin for < 2^64 using
built-in modular exponentiation, prime powers are caught by square/cube
root checks, close-prime products by a few Fermat steps, and the
remaining composites are split by Pollard-Brent rho run in batches:
one walk modulo the product of a small group of composites advances
every number in the group at once (CRT), with the modulus shrinking as
items are solved. Exact integer arithmetic throughout; fully
deterministic. See EXPERIMENTS.md for the measured design choices.

## Run it

```sh
python3 main.py
```

The program reads the case from `/input/<id>.in` and writes answers to
`/output/<id>.out`, one sigma(X) per line. With no `/input` directory it
falls back to standard input/output, e.g. `python3 main.py < case.in`.

Tests: `python3 tests/test_sigma.py`.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
