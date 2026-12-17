# Plan — Divisor Sum Sprint (REWARD, FREE_ONLY)

Metric: least CPU time (lower), all hidden tests must pass, 1.4 s wall cap per test.
Input: /input/<id>.in (N then N integers, 1<=N<=128, 2<=X<=2^62-1).
Output: /output/<id>.out, sigma(X) per line, exact, deterministic across two runs.

## Acceptance matrix
| Requirement | Proof |
|---|---|
| Public examples byte-identical | run main.py on kit examples (stdin fallback + /input mode), diff |
| Pseudoprimes / Carmichael / prime powers / squares correct | unit tests with known sigma values |
| General correctness | fuzz vs independent oracle (trial division + simple Pollard) on constructed numbers |
| Deterministic | run twice, byte-compare |
| Fast | timing vs plain Pollard-Brent baseline on practice+full examples and synthetic hard semiprimes |
| Repo branding | README badges + About/homepage/topics exactly per requirements JSON, LICENSE present |

## Algorithm sketch (written from scratch in this session)
1. Strip small prime factors with one gcd against a primorial (C-speed big-int),
   then divide out only the primes that actually appear.
2. Deterministic Miller-Rabin for <2^64 (7 known bases; [2,7,61] below 2^32),
   using built-in modular pow (C).
3. Perfect square / cube detection (isqrt, integer cube root check) so prime
   powers never reach Pollard rho.
4. Remaining composites: Pollard-Brent. Key optimisation to test: batch rho —
   iterate x^2+c modulo the product of all remaining composites at once
   (CRT projection), extracting factors with batched gcds, shrinking the
   modulus as items are solved. One big-int step advances every number.
5. Cache duplicate X values within a run.

Experiments (max 10): baseline vs batch; batch gcd size; trial-division bound;
stage caps; polynomial constant/start; inner-loop unrolling.
