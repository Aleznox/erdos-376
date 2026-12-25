# Erdős #376 — exact census to 10^150

Are there infinitely many `n` such that the central binomial coefficient
`C(2n,n)` is coprime to 105? This repository does **not** settle that.
It gives one exact finite census, extending the range published in the
erdosproblemaday.com working report of 28 July 2026
(`A(10^100) = 14,273`) by a factor of `10^50`.

## Result

Let `A(X) = #{1 <= n <= X : gcd(C(2n,n), 105) = 1}`. Then

```
A(10^150) = 428,799        (428,800 including n = 0)
```

Counts by decade (positive solutions):

| X | A(X) | | X | A(X) |
|---|---:|---|---|---:|
| 10^0 | 1 | | 10^80 | 4,833 |
| 10^10 | 14 | | 10^90 | 10,214 |
| 10^20 | 61 | | 10^100 | 14,273 |
| 10^30 | 134 | | 10^110 | 24,130 |
| 10^40 | 175 | | 10^120 | 95,860 |
| 10^50 | 357 | | 10^130 | 107,857 |
| 10^60 | 698 | | 10^140 | 216,019 |
| 10^70 | 1,373 | | 10^150 | 428,799 |

SHA-256 of the newline-separated decimal list of all 428,800 values
(including 0) up to `10^150`:

```
07c928fce4362fb905bb330d87fb50e479c4a1c10392c0bb913f268eaf90c078
```

The 414,526 values in `(10^100, 10^150]` hash to
`4189cc81a35f694dd6042bb752f2c61457f59a21dee3b1681ca1fbb8d68748bb`.
First value above `10^100`:
`18094697747096235766302058692996337413221732136981477790899093816219260589526431650221395326525412627`.
Largest value `<= 10^150`:
`1346738381066672416120615165699408339190019207702605896124891435960342271115750377126591264751565073027085799675725053806706038694501138520822844437`.

## Method

By Kummer's theorem, an odd prime `p` does not divide `C(2n,n)` iff
every base-`p` digit of `n` is at most `(p-1)/2`. So the solutions are
exactly the integers whose base-3 digits lie in `{0,1}`, base-5 digits
in `{0,1,2}` and base-7 digits in `{0,1,2,3}`.

Exhaustive search over digit-prefix cylinders: a node stores one
interval per base (all integers sharing an allowed digit prefix);
refining a cylinder by its allowed next digits partitions it, and a
child is pruned only when its intersection with the other two
cylinders (and `[0, 10^150]`) is empty. Every solution follows exactly
one child at each split, so the enumeration is complete and
duplicate-free. The search is run twice with two different refinement
rules (largest cylinder / largest child cylinder; 115.0M and 110.2M
nodes) and the two lists must agree byte for byte.

## Verify

```
python3 verify_erdos376.py
```

Python 3 standard library plus a C++ compiler (the search source is
embedded; OpenMP is used when available). It re-runs both searches,
checks every value against the digit definition, checks a sample by
Legendre's valuation formula, brute-forces `n <= 200,000` from the
valuation definition, and reproduces the published `10^100` count and
hash (`802a1053...`) as a control. PASS in about 50 seconds on our VM.

## Scope

A finite census only. It neither proves nor disproves infinitude;
Erdős #376 remains open. No count beyond `10^100` was located on the
problem page, in the working report, or in web/OEIS searches on
25 December 2026; no claim of absolute bibliographic novelty is made.

MIT license. Work done with AI assistance (Mega / Muse Spark 1.3 by
Meta), directed by Aleznox.
