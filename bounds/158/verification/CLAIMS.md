# Claim inventory

**PG158.** Theorem 1.1 of the [paper](../manuscript/prime-gaps.pdf) proposes that arbitrarily far out in the sequence of primes there are consecutive gaps of at most 158. The [project brief](../SCOPE.md) states the quantifiers. The proof starts at A and closes at Z. W supplies the estimate that was a hypothesis of the first edition. The [source comparison](YOUNG.md) is separate from that argument.

The review state recorded here is **Argued** for PG158, every unit below, the source applications, the repairs and their computational inputs. [Internal review](RELEASE.md) describes additional model checks of this edition and their limits.

[External applications](SOURCES.md) · [Finite computations](COMPUTATIONS.md) · [Findings and scope decisions](FINDINGS.md) · [Release](RELEASE.md)

## Map of the argument

The last column identifies the portions to recheck when the indicated step changes. The distribution estimate called L in the paper is in O. The letter L here denotes the local calculation.

| ID | Argument | Check | Consumers |
|---|---|---|---|
| A | [opening](../manuscript/opening.tex) | Admissibility, root definitions, trade functional and the two squares | R, V, M, U, G, Z |
| D | [specification](../manuscript/specification.tex), [data](../manuscript/chapters/data.tex) | One trial, boundary convention, inputs and row domains | R, B, L, O, T, S, K, M, P, V, I, U, X, Y, G, Z, C01–C12 |
| R | [arithmetic](../manuscript/chapters/arithmetic.tex) | Exact erasure, sampling and cap, allocation, restoration, common CRT choices | B, L, O, T, S, K, M, P, V, U, X, Y, Z |
| L | [local](../manuscript/chapters/local.tex) | Exceptional centres, sheaf induction, two periods and incidence bound | B, O, T |
| B | [bilinear](../manuscript/chapters/bilinear.tex) | Small characters, frequency fibres, simultaneous period witnesses and tight exponents | R, S, T |
| O | [smooth](../manuscript/chapters/smooth.tex) | Long and short free factors and positive majorants | R, S, K |
| W | [Appendix D](../manuscript/chapters/rational-1.tex), [steps D1–D9](#the-rational-large-sieve) | Rational large sieve over the full time interval, all fixed characters and primitive varying characters | H, Z, C13 |
| H | [hybrid](../manuscript/chapters/hybrid.tex) | Shared character and time, reduction to rational height, angular saving | T |
| T | [ternary](../manuscript/chapters/ternary.tex) | Complementary divisor switch, exceptional conductors, restoration and last eight rows | R, S |
| S | [signed](../manuscript/chapters/signed.tex) | Signed replacement only on the permitted disjoint shells | K, M |
| K | [costs](../manuscript/chapters/costs.tex) | Exterior domination and survivor price, including zero-volume bins | M, P |
| M | [comparison](../manuscript/chapters/comparison.tex) | Inner equality, common prefix, terminal projection exactly once | P, Z |
| P | [prices](../manuscript/chapters/prices.tex) | Directed integer recurrence and three operator bounds | U, Y, Z |
| V | [probes](../manuscript/chapters/probes.tex) | Order of inversion, projection and smooth limits on unrestricted arrays | I, U, G, Z |
| I | [kernel](../manuscript/chapters/kernel.tex) | Signed kernels, coincident lines and Fourier pairing | U, X, Y, G |
| U | [unmarked](../manuscript/chapters/unmarked.tex) | Background density, weighted integrals and tail radii | X, Y, G, Z |
| X | [slabs](../manuscript/chapters/slabs.tex) | First-failure cover and tiny cuts for the same event | Y, Z |
| Y | [virtual](../manuscript/chapters/virtual.tex) | Adjoint and exempt-site counting in the linear loss | Z |
| G | [marked](../manuscript/chapters/marked.tex) | Signed contraction and accumulated absolute error | Z |
| Z | [conclusion](../manuscript/conclusion.tex) | Common approximations, normalization, final positive excess and quantifiers | R02 |

## The rational large sieve

1. [D1 · Norm and two implications](../manuscript/chapters/rational-1.tex)
2. [D2 · Enlargement and character pairs](../manuscript/chapters/rational-2.tex)
3. [D3 · Functional equation and time kernel](../manuscript/chapters/rational-3.tex)
4. [D4 · Mellin integrals and the common residue](../manuscript/chapters/rational-4.tex)
5. [D5 · Shifted integrals](../manuscript/chapters/rational-5.tex)
6. [D6 · Enlargement and low conductors](../manuscript/chapters/rational-6.tex)
7. [D7 · Divisor switch and residue comparison](../manuscript/chapters/rational-7.tex)
8. [D8 · Switched remainder](../manuscript/chapters/rational-8.tex)
9. [D9 · Iteration and application to §7](../manuscript/chapters/rational-9.tex)

**W to H.** D2–D5 give the implication from $\mathcal A$ to $\mathcal B$. D6–D8 give the reverse step with an improved exponent, keeping the Möbius divisor in the cutoff. The common residue is compared before the remainders are estimated. Starting at exponent 2, alternate the two implications. The next exponent after $1+1/j$ is $1+1/(j+1)$. Choose one finite even index for each prescribed loss. In D9 set $(Q,k,T,N)=(V,k_0,T,L)$ and divide by $T$. This gives (7.5) for the character and coefficient ranges required in H.

## Where the implications meet

**A, D to R.** C05 checks the listed missing residues and the two square identities. The wheel eliminates the small prime obstructions. A larger prime has more classes than the 35 shifts. Keep the sign in the prime term and use a nonnegative majorant in the ordinary term. Both use the same arrays. Mask the full list, then sum over the erased coordinate. Only this order gives the retained support used in the rectangular decomposition. The last U knot is .262231135502821, the inner endpoint is 3189h, and .262920 is the looser comparison bound.

**R to L, B, O and T, then back to R.** The first part of R constructs divisors and CRT classes before invoking any distribution estimate. Check arithmetic:padding, arithmetic:packing, arithmetic:split and arithmetic:allocation separately. Splitting selects compatible divisors of one squarefree modulus. Count simultaneous choices with their original exclusions. R uses the distribution propositions only after this preparation. For strips at a corner the integer multiple bound applies before restricting to the simplex, even for bins of zero limiting volume. The bounded number of slots permits one logarithmic saving throughout. The mask proof treats the one-sided .007 limit, empty tails and positive multiples of .0005.

**L to B, O and T.** In the fourfold estimate, distinguish coincident centres before applying generic cancellation. Use the trivial bound for excluded configurations together with the incidence count. S02–S04 check trace normalization, geometric inertia and the coefficient argument. In B both period constraints apply to the same fibre. The sixth tight exponent has integer numerator 1 on S18 and S79. C05 records all minima. Choose the small losses after these finite comparisons. O treats long and short free factors separately.

**H to T.** The two character arguments can both vanish when their common factor has a prime in the conductor. Reducing first would lose that zero. Remove the gcd mask by inversion with the conductor restriction intact. Keep the same time and characters in the trace, group reduced ratios by product height, and apply (7.5). C05 checks that the direct estimates fall short on precisely S74–S81. T uses the fourth moment there.

**R, S and K to M.** Use the exact law for the inner square. On separated rectangles the subtracted tests have zero main term, while a residual can have either sign. Complete the square where the majorant is positive, defining the quotient as zero on the common zero set. In the nested prefixes use one common inner piece and count its terminal projection once. The price on a bin with zero volume requires no division by its volume.

**M and P to U and Y.** C06 derives five integer ceilings from the surviving lists. C01 propagates them through the directed recurrence. Each additional exterior layer has at most one newly charged inner layer. C03 uses density 3300 for the annuli. Keep the two diagonal maxima with their own directions of rounding. The prime-only terminal price and the component correction have different consumers.

**V and I to U, X, Y and G.** Invert the smooth probes before projecting on capped lists. At a prime above the cap a selected cross term is present before inversion. Probe support makes it vanish afterward. Band counts with rational endpoints and the totals generate the list law. The mixed-term estimate in Z needs just the unrestricted norms. For the kernel, preserve indexed choices even on coincident lines. C05 checks the homogeneous identity including singular measures. Dropping those measures fails the same tests.

**U, X, Y and G to Z.** X covers the first failure of the same full-list test that defines the erased arrays. The virtual estimate counts the exceptional site only on the allowed side. G uses the signed contraction with absolute error enclosures. For mixed terms use the finite-x squares with coefficients 13 and 25 before taking limits. This supplies the two fractions in Q without inferring convergence of a mixed term from separate norm bounds.

## Final calculation and quantifiers

The [closing calculation](../manuscript/conclusion.tex) uses the same trial throughout. In millionths the prime comparison contributes more than −8867, the multiplier more than 9600 and the remaining loss is less than

    96.390 + 13.159 + 14.216(10.77) + 1.50(10.891) + 27.05(7.704)
    = 487.38502 < 487.386.

Thus 9600 − 8867 − 487.386 = 245.614. Choose one approximation with loss below 100 millionths while retaining all strict supports. The lower limit of the normalized excess is positive. At every sufficiently large scale some integer in the support has two prime translates, since otherwise each summand is nonpositive. Among the primes in the resulting closed interval are consecutive primes at distance at most 158. Taking the scale above any prescribed cutoff gives PG158.

The author checked these connections against the assembled edition. Historical comparisons in the introduction are context only.
