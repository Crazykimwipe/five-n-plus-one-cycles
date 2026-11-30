# A lower bound on the odd period of a positive 5n+1 cycle

**Any positive integer cycle other than the three known ones has at least 21,306 odd terms and at least 70,777 steps of the ordinary map.** Whether any further cycle exists remains open.

[Archived release and citation (Zenodo DOI)](https://doi.org/10.5281/zenodo.24687733) · [Reproduce the computation](#reproduce)

奇数なら $5n+1$、偶数なら $n/2$ に進みます。既知の3周期以外があるとすれば、一周する間に少なくとも **21,306個の奇数**が現れます。大きな数に達した軌道についても、発散するという仮定は使いません。[日本語の証明](README.ja.md)

| Convention | What one step does | Lower bound on the least period of a further cycle |
|---|---|---:|
| Odd-to-odd | Apply $5n+1$ and divide out all powers of 2 | 21,306 |
| Shortcut | $(5n+1)/2$ for odd $n$, $n/2$ otherwise | 49,471 |
| Ordinary | $5n+1$ for odd $n$, $n/2$ otherwise | 70,777 |

The three known cycles, listed using only odd terms, are $(1,3)$, $(13,33,83)$ and $(17,43,27)$. All cycles considered here are positive, and we count a single least period.

## Why a short period forces a large average reciprocal

Write $x_0,\ldots,x_{k-1}$ for the odd terms. Put $2^{a_i}x_{i+1}=5x_i+1$ cyclically and $a=\sum_i a_i$. Multiplying gives $2^a=\prod_i(5+1/x_i)>5^k$. Thus $P=2^{\operatorname{bitlength}(5^k)}\le 2^a$. The elementary inequality $1-\prod(1-u_i)\le\sum u_i$ for $0\le u_i\le1$ gives

$$
\frac{P-5^k}{P}\le 1-\frac{5^k}{2^a}
=1-\prod_i\left(1-\frac{1}{5x_i+1}\right)
<\frac{1}{5}\sum_i\frac1{x_i}.
$$

For $K=21{,}305$, compute

$$
M=1+\max_{1\le k\le K}\left\lfloor\frac{kP}{5(P-5^k)}\right\rfloor
=48{,}821{,}971.
$$

The maximum occurs at $k=17{,}302$. The inequality implies that any cycle with $k\le K$ must have mean reciprocal **strictly greater than** $1/M$. This computation uses integers throughout. The step conversions above follow from $a>k\log_2 5$, checked at the endpoint by the bit length of $5^{21306}$. [Threshold calculator](bounds.py)

## Why an unknown short cycle cannot meet that average

Starting at an odd $x$, a block consists of the next $h\ge1$ odd terms including $x$. The length can depend on $x$. If every start on a cycle has a forward block satisfying $\sum 1/x_i\le h/M$, then the whole cycle has mean at most $1/M$. To see this, concatenate such blocks. Some block boundary must revisit a previous boundary on the finite cycle. The intervening blocks traverse a positive whole number of periods, each with the same total.

For $x\ge M$ one term suffices. Multiples of five cannot occur on a cycle, since $2^{a_i}x_{i+1}=5x_i+1$ is nonzero modulo five. It remains to check all **19,528,788** odd $x<M$ coprime to five. For each seed the C++ checker produces one of the following conclusions:

| Conclusion | Seeds |
|---|---:|
| Found a block with $\sum_i\lceil 256 M/x_i\rceil\le256h$ | 18,784,189 |
| No return to the seed within $K$ odd transitions | 707,723 |
| Reached one of the three known cycles | 36,876 |

The block test implies the required rational inequality by rounding upwards. A seed on a hypothetical further short cycle can give only the first conclusion. All its positions would therefore admit blocks, contradicting the necessary mean reciprocal. [C++ checker](average.cpp)

The block argument also has a Lean 4 proof. Take the cumulative sum of the integer costs $\lceil C M/x_i\rceil-C$, with $C=256$ in the C++ implementation. The change in that sum over a whole period is independent of the starting position. The lemma proves that this change is nonpositive if there is a nonempty block of nonpositive cost at every position. The integer orbit enumerations run separately in C++ and JavaScript. To check the lemma using Lean 4.19.0, run `cd formal && lean -DwarningAsError=true Blocks.lean`. [Formal proof](formal/Blocks.lean)

High values are kept exact. For the shortcut map $T$, writing $x=2^w q+r$ yields $T^w(x)=5^p q+T^w(r)$, where $p$ counts the odd inputs in the first $w$ shortcut steps from $r$. This follows by induction since the two starting values have the same parity at every one of these steps. The C++ checker takes $w=12$ and uses base-$2^{32}$ limbs. It batches reward calculations only when $x>2^w\,256M$: each of the next $w$ inputs then exceeds $256M$, so each odd input contributes exactly one rounded unit. The checker monitors returns to the starting odd state, including the possible even tail after a batch.

The independent JavaScript implementation computes $M$ again, uses a 64-unit scale, 16-step batches and built-in BigInt. Its cache propagates exclusions from seeds already proved outside all further short cycles. Its small-number divisions round the exact integer quotient down: if the positive numerator is below $2^{32}$, a nonintegral ratio with denominator $d$ differs from any integer by at least $1/d$, while the binary64 division error is less than $2^{-52}2^{32}/d$. The two implementations can use different blocks for the same seed. [JavaScript audit](audit.mjs)

## Independent excursion argument through 8,650 odd terms

For a cycle of minimum $m$, the same product identity gives $(P-5^k)/P\le k/(5m+1)$. For $k\le8{,}650$ the largest resulting integral bound on $m$ is **9,373,143**. Also $2^a\le6^k$, so the shortcut period is at most $H=\lfloor\log_2(6^{8650})\rfloor=22,359$. Starting from each admissible odd minimum, the checker reaches a previously certified state, detects the period of a repeated small state, or finds $H$ consecutive shortcut states strictly above the entire minimum bound. The last case excludes any period of at most $H$ containing such a minimum. Only after such a certificate is found does the program cache visited states. The run produced 550,218 long excursions and 1,197,908 cache hits. It uses no estimate of an infinite orbit's fate. [Direct excursion verifier](scan.mjs)

## Reproduce

The full bound needs Node.js 20 or later, with no packages, data files or GPU. The two optional shards independently check a common small prefix and partition all other seeds:

```sh
node audit.mjs 0 2
node audit.mjs 1 2
```

For a separate implementation on Linux or WSL, use Python 3 and GCC with C++17 support:

```sh
g++ -std=c++17 -O3 -fopenmp average.cpp -o average
M=$(python3 bounds.py 21305)
OMP_NUM_THREADS=4 ./average 21305 "$M"
```

The C++ scan took about 55 seconds on six CPU threads in the original run. To reproduce the separate excursion proof use `node scan.mjs 8650`. A smaller example is `node scan.mjs 643`. [Public CI](https://github.com/Crazykimwipe/five-n-plus-one-cycles/actions)

## Sources and scope

Simons uses the same shortcut map. His Section 4.1 assumes the minimum exceeds $10^6$. Corollary 10 already gives **21,306 odd terms for 22 to 61 local minima**, stronger bounds for fewer local minima, and smaller bounds for 62 to 447 local minima. Lemma 16 separately discusses at most seven local minima. The present finite exclusion establishes 21,306 for every number of local minima, including cycles that would pass through small starting values. The cycle product and the use of rational approximations to logarithms have classical antecedents. [Simons, Section 4](https://www.impan.pl/shop/publication/transaction/download/product/82891?download.pdf=) · [Crandall, 1978](https://doi.org/10.1090/S0025-5718-1978-0480321-3)

The November 30, 2026 source search included the terms “5x+1”, “5n+1”, “positive cycles”, “lower bound”, “odd period”, Simons's work and the stochastic-model literature. The three known cycles are recorded independently in OEIS. A finite census of the basins of these cycles answers a different question. No earlier source for this unconditional numerical bound was located in this search; historical priority has not been established. [OEIS A393125](https://oeis.org/A393125) · [Kontorovich and Lagarias](https://arxiv.org/abs/0910.1944) · [2026 basin census](https://research.muzz.in/five-x-plus-one/)

Crazykimwipe directed and published this project. OpenAI Codex developed the local-block argument and implemented the checks. The project began with a private report of an exclusion through 643 odd terms. The calculations here start from the three explicitly displayed cycles and do not depend on that report or on unpublished code.
