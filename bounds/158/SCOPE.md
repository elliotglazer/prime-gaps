# Scope of the proposed bound

**PG158 · second edition.** The [paper](manuscript/prime-gaps.pdf), [source](manuscript/main.tex), [inventory](verification/CLAIMS.md) and [computational evidence](verification/COMPUTATIONS.md) specify the argument.

## Claim and hybrid estimate

Let $p_m$ be the $m$th prime. The claim is that for every real $B$ there is an integer $m\ge1$ with $p_m>B$ and $p_{m+1}-p_m\le158$. The proposed proof uses the [listed published results](verification/SOURCES.md) and the numerical assumptions recorded below. It imposes no additional hypothesis on the hybrid large sieve.

[Section 7](manuscript/chapters/hybrid.tex) uses the following estimate.

For each $A\ge1$ and $\varepsilon>0$ the constant may depend only on $A,\varepsilon$. Take $x\ge2$, an integer $1\le k_0\le x^A$ and real $1\le V,T,L\le x^A$. For arbitrary complex coefficients on positive coprime pairs with $uv\le L$, form the sum of $b_{u/v}(\xi\theta)(u)\overline{(\xi\theta)(v)}(u/v)^{it}$. Integrate its absolute square on $[-T,T]$ with measure $dt/T$. Sum over $V/2<r\le V$ coprime to $k_0$, primitive $\xi$ mod $r$ and all $\theta$ mod $k_0$. The required upper bound is a constant times

$$
x^\varepsilon (k_0 V^2+L/T)\sum_{u/v}|b_{u/v}|^2.
$$

Characters vanish on nonunits. There is no restriction to primitive characters at the fixed modulus. [Appendix D](manuscript/chapters/rational-1.tex) supplies the estimate with exactly this normalization. [S01](verification/YOUNG.md) records the earlier comparison with the published theorem.

## Objects, ranges and order of limits

- The [opening](manuscript/opening.tex) fixes 35 distinct shifts and their missing residues. Average over a single admissible class modulo the wheel in $(x,2x)$ with the smooth weight there. The scale is $x/(W B_0^{35})$ with $B_0=\varphi(W)\log(x)/W$. The signed excess is nonpositive pointwise with zero or one prime.
- [The trial](manuscript/specification.tex) uses real arrays on squarefree tuples prime to the wheel. The fragment cap is .148250. Set $Y=.286600$, $h=Y/3477$ and $X'=3189h$. Exact terminating decimals specify the input. Take left-closed shells and include the right endpoint only in the last shell. Apply the full-tuple test before erasure. Keep the ordinary multiplier on unrestricted inputs.
- The P row reaches .525858. The 81 S rows reach .532481 and five C rows reach .541220 on their designated factorizations. O is a separate positive estimate on [.573204,.573210]. These ranges make no assertion about all moduli at those exponents.
- The [appendix](manuscript/chapters/data.tex) encodes the signed coefficients, mixture, piecewise linear profiles and prefix shares. The [price chapter](manuscript/chapters/prices.tex) fixes the integer roundings. Use the same profiles and one common choice of smooth approximations. Choose the power losses small enough for every strict margin, then let $x$ grow. [The conclusion](manuscript/conclusion.tex) spends 100 millionths on approximation.

## Reproduce from this directory

Use Linux x86-64 and a writable scratch directory with at least 2 GiB free. The paper check uses a populated Tectonic resource cache. On a new machine first populate the cache with `(cd manuscript && tectonic --untrusted --outdir "$TMPDIR" main.tex)` after setting the absolute scratch path. The commands below leave their intermediates in scratch. Use separate fresh scratch for another run.

```bash
export TMPDIR="$(mktemp -d)"
export OMP_NUM_THREADS=2 PYTHONOPTIMIZE=0 PYTHONDONTWRITEBYTECODE=1
sha256sum -c --quiet SHA256SUMS
bash scripts/paper.sh
bash scripts/replay.sh
sha256sum -c --quiet SHA256SUMS
```

The [computation records](verification/COMPUTATIONS.md) identify the tools, numerical assumptions and consumer of each output. A new PDF may contain a different build identifier. Compare page text and decoded mathematics, and verify the distributed bytes separately.

## Scope of the copy

This directory contains the manuscript, the inputs and programs needed to reproduce the computations, and the verification record. The [release record](verification/RELEASE.md) describes the scope of the checks under [Protocol A](https://github.com/elliotglazer/protocols/blob/9d4be56ed4955ad66a82db6ed1acdbaf4f4144cb/Protocol_A.md). The original journal and book pages are available from their publishers. No third-party article is included. The computations rely on the [software and numerical assumptions](verification/COMPUTATIONS.md#what-is-trusted). Historical comparisons do not supply a bound or establish priority.
