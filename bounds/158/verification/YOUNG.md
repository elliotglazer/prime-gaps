# S01 · Eight questions about Young’s published proof

The proposed edition proves (7.5) independently in Appendix D. These notes preserve questions about the source argument and give the locations of the corresponding checks in the manuscript. They establish no counterexample to the theorem and claim no correction to the journal.

## Statement checked

M. P. Young, [The large sieve for self-dual Eisenstein series of varying levels](https://doi.org/10.4064/aa230213-1-1), Acta Arithmetica 214 (2024), 39–88. We compared the rendered journal pp. 40–41, (1.3), Theorem 1.1 and (1.6) with [arXiv v2, p. 2](https://arxiv.org/pdf/2208.03358v2#page=2). The published formula has a bar over the character in the denominator. Plain-text extraction can lose it. The diagonal on multiplication of the two ratios also requires it. A character of order four mod 5 already separates conjugation from multiplication on a nonreal value.

The earlier conditional edition used the following comparison with the **statement**. The comparison retains all characters of the fixed modulus and primitive characters of coprime varying modulus, including the modulus-one convention. Use product height on positive coprime pairs. A block of products has upper endpoint $N\le L$. Translate $s=t+3T$ and replace the coefficient by $b_{u/v}(u/v)^{-3iT}$. The phase cancels and the squared norm stays unchanged. The interval maps exactly to $[2T,4T]$ for time parameter $4T$. After division by $T$ the principal terms are $4Q^2k_0+N/T$. The additional logarithmic block count and a sufficiently small fixed power of the input parameters fit inside $x^\varepsilon$. The proof in H also removes nonunit obstructions before reducing products of fractions.

The trace in H consumes (7.5). T uses the fourth moment on S74–S81. The current [Lemma 7.2](../manuscript/chapters/hybrid.tex) uses [rat:result](../manuscript/chapters/rational-9.tex), which sums over the full symmetric time range with the required coefficient and character conventions.

## Questions about the proof of the source theorem

Each page number below refers to the journal. The source-specific calculations are separate from the proof in Appendix D. The local alternatives sketched here do not serve as premises there.

**Y1 · pp. 50–52, Lemmas 2.1 and 2.2.** Take $Q=N=T=1$ and let $k$ contain every prime through $2P$. For large $P$, the original norm is positive at the pair $(1,1)$ and $q=1$. For any prime $p$ in $[P,2P]$, products or varying moduli in $(p/2,p]$ all have a factor in $k$. Enlarging either range this way can make the new norm zero. Here is a version allowing a wider range. Write $X=2QkTN$. For $P\ge C\log X$ with large absolute $C$, consider primes in $[P,32P]$ prime to $k$. There are $\gg P/\log P$ by the Chebyshev bounds and deletion of at most $\log k/\log P$ primes. Any individual $ab\le N$ or $q\le Q$ is divisible by at most a $1/32$ fraction of the remaining primes, by increasing $C$.

Let $A$ be the operator in (1.3), $L_p$ the input projection to $p\nmid ab$ and $R_p$ the output projection to $p\nmid q$. For a norm-attaining unit input $v$ the root mean square over these primes of $\|Av-R_p A L_p v\|$ is at most
\[
 (\mathbb E\|(1-R_p)Av\|^2)^{1/2}
 +\|A\|(\mathbb E\|(1-L_p)v\|^2)^{1/2}
 \le 2\|A\|/\sqrt{32}.
\]
The input space is finite dimensional. An empty space gives zero. For some $p$ the restricted operator keeps at least half the norm. It embeds at height $pN$ by $(a,b)\mapsto(pa,b)$, which supplies a unit phase on each retained output. It also embeds at scale $pQ$ by twisting the varying primitive character by a nonprincipal character mod $p$ and absorbing the inverse phase in the retained inputs. The fixed character stays unchanged. The squared-norm cost is at most four. This gives a selected endpoint, with logarithmic loss in scale for $P\asymp\log X$. It gives no monotonicity at arbitrary larger endpoints.

**Y2 · pp. 55–56, Lemma 4.2 and Corollary 4.4.** Length-$U$ intervals with indices differing by two can contain pairs with difference in $[U,2U]$ on a set of positive measure. For example take positions $.75U$ and $2.25U$ relative to a common origin. Include those offsets and translate consistently from the $T/2$ origin, also in the reverse decomposition of the polar term.

**Y3 · pp. 57–58, Lemma 4.5 and (4.13).** In an average over lifts, nonunits contribute zero but count toward the printed denominator. For the principal character mod 3 the detector gives $1-2/3=1/3$, whereas primitivity requires zero. Instead average on the kernel of the surjective map of unit groups modulo $q$ to those modulo $q/d$. Its size is $\varphi(q)/\varphi(q/d)$. Orthogonality tests descent to the smaller modulus, and divisor inversion then tests primitivity.

**Y4 · pp. 64–68, (4.40) and the split before (4.43).** For a prime occurring in both moduli with unequal exponents, the quotient of primitive local characters has the larger conductor exponent. Multiplying the two displayed factors that include both smaller powers counts an extra $q_1^-q_2^-$. For example 9 and 15 give conductor 45, while their product is 135. A possible split uses $q_i' q_i^+\sqrt{r'k'}$ in the conductor alone. The smaller powers must still be tracked in the character families. Write $A_i=q_i^+$ and $B_i=q_i^-$. Then $B_{3-i}\mid A_i$, $R=r'r_0r_1$ and $q_i=q_i' A_i B_i R$. In (4.46) the scale denominator lacks $r_1$ as compared with (4.19), (4.32) and (4.38). Retaining that factor gives varying scale $V_i=Q/(A_iB_i R)$ and fixed modulus $L_i=A_i B_i r'k'$. For $U\le T$ set $P_0=Q^2 r' k' U/(B_1B_2 R^2)$. Then $fU\asymp P_0$ and $V_i^2 L_i U=P_0 B_{3-i}/A_i\le P_0$. This comparison leaves the polar terms and error summation to check.

**Y5 · p. 71, Lemma 5.1, (5.1)–(5.2).** Write $z=p^{-s}$. At $p\mid c$ the local series is $(1-z)^{-1}$ regardless of divisibility of $d$. At $p\mid d$, $p\nmid c$, it is 1. Otherwise it is $1+(1-1/p)^{-1}z/(1-z)$. Thus the adjustment for $d$ should omit primes already in $c$. The reciprocal inside the last series also matters. For $c=1,d=2,s=2$ removing the unrestricted factor at 2 requires $3/5$, while the printed expression gives $6/7$.

## Scope and external status

None of these intermediate displays is used as a lemma. The comparison with the stated theorem is recorded under S01 in applications.txt. Corrections to other sources are indexed in editions.txt.

A bibliographic check by title, DOI and arXiv identifier found no later indexed correction, retraction or substantive public challenge to the theorem in the [journal listing](https://www.impan.pl/get/doi/10.4064/aa230213-1-1), [author’s publication list](https://sites.math.rutgers.edu/~mpy4/research.html), [arXiv version history](https://arxiv.org/abs/2208.03358) or related search results. The preprint v2 already records corrections during refereeing. The search cannot establish absence of unindexed objections or resolve a proof question.

## Further source questions on uniformity

**Y6 · pp. 73–74.** Grouping the fixed characters by conductor $h\mid k$ is legitimate with the common nonunit mask. A size hypothesis at $Q^2 kT$ does not automatically hold at $Q^2 hT$. For $Q=T=1,N=k,h=1$ the ratio of the latter to $N$ is $1/k$. A uniform transfer is possible **assuming (5.9)**. For conductor $h$ take $U=kT/h$ and absorb the common mask $\mathbf 1_{(ab,k)=1}$ into the coefficients. Their norm does not increase. Since $(q,k)=1$, the product of the two primitive characters mod $q$ and mod $h$ is primitive mod $qh$ and determines the pair. Translate time by $U-T$ with the inverse coefficient twist $(a/b)^{-i(U-T)}$. The translated interval $[U-T/2,U]$ lies in $[U/2,U]$. Enlarging by positivity bounds the group by $\Delta_2(Q,h,U,N)$ times the original squared norm.

Here $Q^2hU=Q^2kT$ and $QhU=QkT$. The transformed scale $N/(QhU)$ stays unchanged. The inner modulus in (1.8) varies freely, and the family-size bound is unchanged. In (1.9) multiplying each enlarged time at $h$ by $h/k$ preserves its product with the corresponding modulus and gives precisely the range at $k$. The right side of (5.9) is thus common to all groups. Summation costs at most $\tau(k)$, absorbed by an arbitrarily small power. There is still a question about the proof of (5.9).

**Y7 · pp. 57, 68, 74, 84–85.** At $Q^2 kT=N$ the literal choices in (4.48) and (5.37) give ratios of cutoff to upper scale equal to $(QkTN)^\epsilon$, above the earlier $1/100$ restrictions. The two losses from (5.31) and (5.32) must also be counted together. In (5.39) the last lower endpoint needs checking at equality. With all divisor parameters one and integral $Y$, the term $q'=Y$ can be counted twice. A disjoint partition needs a strict endpoint on one side.

**Y8 · pp. 55–56, (4.4)–(4.8).** A constant independent of the imaginary part of $s$ is impossible in (4.8) even for the first derivative. Put $s=1/2+iy$ and $r=y^4$, with $y\to+\infty$. The gamma quotient has modulus one. For $\Psi=\Gamma'/\Gamma$,
\[
 \gamma'_s(r)/\gamma_s(r)=i\{\Re\Psi(1/4+i(r+y)/2)-\Re\Psi(1/4+i(r-y)/2)\}.
\]
By [the digamma expansion](https://dlmf.nist.gov/5.11.E2), $r|\gamma_s'(r)|=2y+O(y^3/r^2+1/r)$. The same obstruction applies inside a nonzero cutoff at a fixed fraction of its scale.

For fixed $\sigma>0$ and $|r|>2(1+|y|)$, differentiated Stirling along the segment from $1-s\pm ir$ to $s\pm ir$ gives logarithmic derivatives of order $j\ge1$ bounded by $O_{\sigma,j}((1+|y|)|r|^{-j})$. The gamma product has magnitude $O_\sigma(|r|^{2\sigma-1})$. At smaller $r$ the exponential factors cancel in the product, leaving polynomial dependence on $1+|y|$ for each derivative. On a scale $U\ge1$ with $|r|\asymp U$ and ordinary smooth cutoffs this gives a derivative bound $(1+|y|)^{C_j}U^{2\sigma-1-j}$ up to constants. After Fourier separation, these polynomial losses are compatible with rapid Mellin decay. This requires carrying the dependence on $s$ through the contour shift or separating after the shift. The central interval in Definition 4.1 can have width of order $T^\epsilon$ and requires separate bookkeeping.

## Where Appendix D addresses the same risks

Y1. D.2, rat:lift selects a prime after excluding divisors of the fixed modulus. It lifts only the height. D.8 increases time by positivity.
Y2. D.3 and D.5 retain every interval pair meeting the annulus, with bounded multiplicity, then translate the two intervals independently.
Y3. D.2, rat:detect averages on the kernel in the unit group and normalizes by its order.
Y4. D.2, rat:cond and rat:family separate the actual conductor from the two row families. The smaller powers enter the row moduli. D.5 uses the product for the conductor and the full omitted-prime quotient.
Y5. D.6, rat:euler derives all local factors from their defining series. The nonzero terms have (s,L₀)=1. D.7, rat:overlap handles shared primes before the two norms are applied.
Y6. D.6 enlarges time by k/h and keeps the mask before enlarging the family. F and QkT stay fixed.
Y7. D.4 uses 2F<N<F² and the disjoint cuts at Y. D.6–D.8 work at F≥4N, include equality at rsD=J exactly once, and restore general parameters by increasing time. D.9 has a finite iteration for each loss.
Y8. D.3, rat:time permits polynomial growth in the imaginary part and uses a fixed central interval. D.5 separates only on specified lines with rapid Mellin decay.

The new proof requires independent review of these steps and of both remainder estimates. The source questions remain part of the historical record.
