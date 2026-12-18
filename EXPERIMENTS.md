# Experiments

Local machine: Python 3.12 (grader: 3.13), shared CPU so timings are
noisy; variant comparisons use interleaved/rotated repetitions and
medians of total time over the 4 public examples (in-process unless
noted). Absolute numbers will differ on the grader; ratios are the point.

## E1 — baseline v1: primorial-gcd strip (<1000) + deterministic MR + square/cube + individual Pollard-Brent (gcd every 128)
- Subprocess wall incl. startup, median of 15: ex1 58.9 ms, ex2 93.6 ms,
  p1 89.1 ms, p2 123.5 ms. All examples byte-identical.

## E2 — batch rho over ALL composites at once (CRT product modulus)
- Slower: ex1 99.7 / ex2 112.4 / p1 81.5 / p2 135.6 ms subprocess.
  Modulus reaches ~2909 bits on p2; big-int mulmod cost grows
  superlinearly (62-bit ~507 ns/iter, 248-bit ~1296, 496-bit ~3287,
  2480-bit tens of microseconds), swamping the parallelism.

## E3 — batch rho in small groups, sorted by size descending
- Interleaved medians (examples total): group1 280.6, group3 232.8,
  group4 228.6, group6 228.0, group8 227.3 ms. Groups of 4 chosen
  (near-best, smaller modulus, less waste when one item is hard).

## E4 — stage caps with regrouping between stages (fresh polynomial each stage)
- Caps starting 2048 (x8): 228.6 ms; starting 512: 197.8; starting 128:
  172.5 in one run, 222.2 in another (noise); starting 64: 198.5 vs
  128: 222.2 vs 256: 270.3 in the same interleaved run. Growth x4 and
  x6 were worse than x8. Chosen: caps 64, 512, 4096, 32768, ... (x8) —
  frequent early peeling/regrouping, geometric restart cost.

## E5 — batched-gcd block size m
- m=32/64/128/256 all within noise (~200-203 ms). Kept 128.

## E6 — classify variants
- Strip bound 100 / 1000 / 10000: within noise; kept 1000 (smooth
  numbers fully stripped, primorial gcd is one C call).
- MR-before-strip: slower (204.3 vs 197.8). No-cube-check: neutral;
  kept (prime cubes are named in the hidden mix).
- Fermat steps before queueing: 0 -> 197.8, 16 -> 190.8, 32 -> best on
  examples and synthetic mixed sets in rotated runs. Kept 32 steps:
  splits close-prime products that rho would grind on, ~free otherwise.

## E7 — synthetic sets (rotated medians)
- 128 large primes: ~14.3 ms. 128 smooth: ~1.2 ms.
- Mixed (7 hard semiprimes p~2^31 + primes + uniform): ~158-183 ms.
- Stress 128 hard semiprimes: ~2.6-2.9 s — above the 1.4 s cap, but the
  rules cap hard numbers at ~7 per test, so this case cannot occur.

## E8 — inner-loop unrolling x4 (advance + batch loops)
- Micro: 406 vs 416 ns/iter. Kept.

## Correctness findings
- Fuzz vs constructed factorisations caught a real bug: the same prime
  arriving in pieces (rho splitting p * p^e, e.g. 1013^5) was treated
  as distinct primes in sigma. Fixed by merging exponents; regression
  test added. After the fix: 987 constructed cases (primes, powers,
  smooth, Carmichael, strong pseudoprimes incl. 3825123056546413051,
  small range vs brute force) 0 mismatches; 256 uniform-random 62-bit
  vs an independent Floyd-rho oracle 0 mismatches; 485 further cases
  (exponents up to 6, close primes, p^2 q) 0 mismatches.
