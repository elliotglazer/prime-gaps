# Prime gaps of at most 158

**Proposed unconditional proof · Internally reviewed.** We propose that infinitely many pairs of consecutive primes differ by at most 158. The gap can vary from pair to pair.

[Read the paper · 146 pages](manuscript/prime-gaps.pdf) · [TeX](manuscript/main.tex) · [Proof map](verification/CLAIMS.md) · [Checks and limitations](verification/RELEASE.md)

The proof uses 35 shifts in an interval of length 158. It assigns a signed score to a prime hit. A separate sum of squares bounds the score of a single hit. That separation improves the comparison on the side averaged over all integers. The final lower bound for the normalized excess is 245.614 millionths before an arbitrarily small approximation loss. A positive excess forces two primes among the shifts.

## What changed

The [earlier edition](https://github.com/elliotglazer/astra-6-3-math/tree/prime-gaps-v1.0.0/prime-gaps) assumed the hybrid large sieve estimate (7.5). It enters the last eight ternary rows, S74–S81. [Appendix D](manuscript/chapters/rational-1.tex) now gives a proof following [Young’s method](https://doi.org/10.4064/aa230213-1-1). The [last step](manuscript/chapters/rational-9.tex) supplies the full estimate used in [§7](manuscript/chapters/hybrid.tex). See [the eight questions about the source argument](verification/YOUNG.md) and [the published results used](verification/SOURCES.md).

## Other public claims

[Zhao Song and Song Yue](https://hexagonmath.org/2612.01611v1) report an upper bound of 168, improving their [earlier 176](https://arxiv.org/abs/2612.03693). [Xinrui Li](https://hexagonmath.org/pdf/2612.01881v1) also reports 168. Li’s [Lean statement](https://github.com/Clrs17/PrimeGaps168) takes seven analytic inputs and 60 integral inequalities as hypotheses. These comparisons supplement the bibliography of the reviewed paper. They do not enter its proof or establish priority.

## Review and reproduction

The proposed proof has received internal review by GPT-6.3 Astra and Claude Fable 5.2. One reviewer belongs to the author’s model family. The new review used mathematical restatements of the published inputs. The unchanged steps retain the limits of earlier checks. The recorded state is **Argued**. Human expert review and formal verification remain open.

- [Exact claim, assumptions and commands](SCOPE.md)
- [Findings and responses](verification/FINDINGS.md)
- [Computations](verification/COMPUTATIONS.md), [replay output](verification/REPLAY.txt) and [file hashes](SHA256SUMS)

## AI usage

GPT-6.3 Astra produced the proposed argument, manuscript and computations. Codex assisted with revisions and verification, including the proof in Appendix D. Elliot Glazer directed the project and claims no mathematical credit. GPT-6.3 Astra (same family) and Claude Fable 5.2 commented on earlier drafts. These model checks do not constitute human expert review.

## Contributions

We welcome corrections, independent checks and improvements. Open an issue to flag a problem or a pull request to propose a change. For a correction, point to the exact passage and explain what needs to change.

For a new bound, state the claim precisely and include a complete proof, instructions for reproducing any computations, and the published results you rely on. Cite earlier announcements and preprints covering the same case and describe any AI assistance. We credit those earlier results and claim no priority over them.

We read submissions by hand for now. We are developing automated review by two model families. That system is inactive in this public copy. We cannot promise a turnaround time or a paid review.

## Licence

The paper, its TeX sources and the accompanying documentation are licensed under [Creative Commons Attribution 4.0 International](LICENSE-CC-BY-4.0). The code and computational data are licensed under the [MIT License](LICENSE). Contributions are accepted under the same terms. References to third-party publications do not change their licences.
