# Bounded gaps between primes

The [second edition](bounds/158/README.md) proposes an unconditional proof that infinitely many pairs of consecutive primes differ by at most **158**. The gap may vary from pair to pair.

[Read the paper · 146 pages](bounds/158/manuscript/prime-gaps.pdf) · [TeX](bounds/158/manuscript/main.tex) · [Proof map](bounds/158/verification/CLAIMS.md) · [Checks and limitations](bounds/158/verification/RELEASE.md)

## Record table

Write $p_n$ for the $n$th prime. Each row gives an upper bound on $H_1 = \liminf_{n\to\infty}(p_{n+1}-p_n)$ and the status of its supporting argument.

| Bound | Regime | Source | Status |
| ---: | --- | --- | --- |
| **158** | Unconditional | [This project · second edition](bounds/158/manuscript/prime-gaps.pdf) | [Internally reviewed](bounds/158/verification/RELEASE.md) |
| 168 | Unconditional | [Zhao Song and Song Yue](https://hexagonmath.org/2612.01611v1) | Preprint claim |
| 168 | Seven analytic inputs and 60 integral inequalities | [Xinrui Li](https://hexagonmath.org/2612.01881v1) | [Conditional Lean result](https://github.com/Clrs17/PrimeGaps168) |
| 176 | Unconditional | [Zhao Song and Song Yue](https://arxiv.org/abs/2612.03693) | Earlier preprint claim |
| 246 | Unconditional | [D. H. J. Polymath · Polymath8b](https://link.springer.com/article/10.1186/s40687-014-0012-7) | Published benchmark |

For this project, **Proposed** means a proof has been submitted. **Internally reviewed** requires a recorded review of the exact edition. **Externally refereed** requires an external referee report. **Formalized** requires a machine-checked proof with explicit assumptions. The table gives selected comparisons and makes no priority claim.

## The 158 edition

The [cumulative research guide](https://github.com/elliotglazer/astra-6-3-math/blob/7f7d61aeedf3d201b7f13b9c028fdc8cf52cf064/research/prime-gaps/RESEARCH.md) traces the conditional first edition and the proposed proof in the second. Its [edited mathematical extracts](https://github.com/elliotglazer/astra-6-3-math/tree/7f7d61aeedf3d201b7f13b9c028fdc8cf52cf064/research/prime-gaps/notes) include early attempts, corrections and a record of the material available for publication.

The [release of record](https://github.com/elliotglazer/astra-6-3-math/tree/prime-gaps-v2.0.0/prime-gaps) is the tag `prime-gaps-v2.0.0` in `elliotglazer/astra-6-3-math`. The 147 files under `bounds/158/` match that edition byte for byte.

The [first edition](https://github.com/elliotglazer/astra-6-3-math/tree/prime-gaps-v1.0.0/prime-gaps) assumed a hybrid large sieve estimate. [Appendix D](bounds/158/manuscript/chapters/rational-1.tex) supplies a proof following Young’s method. See [the estimate and its role](bounds/158/SCOPE.md), [the eight source questions](bounds/158/verification/YOUNG.md) and [the findings](bounds/158/verification/FINDINGS.md).

GPT-6.3 Astra and Claude Fable 5.2 accepted the proof in the internal review. One reviewer shared the author’s model family. The review used transcriptions of external results. The argument remains **Argued**. Human expert review and formal verification remain open.

## Reproduction

From the repository root on Linux, check the distribution and the original edition.

```bash
sha256sum -c --quiet SHA256SUMS
(cd bounds/158 && sha256sum -c --quiet SHA256SUMS)
```

For the paper rebuild and full numerical replay, follow [the environment and commands](bounds/158/SCOPE.md#reproduce-from-this-directory) and [the computation notes](bounds/158/verification/COMPUTATIONS.md).

## Contributions

We welcome corrections, independent checks and improvements. Open an issue to flag a problem or a pull request to propose a change. For a correction, point to the exact passage and explain what needs to change.

For a new bound, state the claim precisely and include a complete proof, instructions for reproducing any computations, and the published results you rely on. Cite earlier announcements and preprints covering the same case and describe any AI assistance. We credit those earlier results and claim no priority over them.

We read submissions by hand for now. We are developing automated review by two model families. That system is inactive in this public copy. We cannot promise a turnaround time or a paid review.

## AI usage

GPT-6.3 Astra produced the proposed argument, manuscript and computations. Codex assisted with revisions and verification, including the proof in Appendix D. Elliot Glazer directed the project and claims no mathematical credit. GPT-6.3 Astra (same family) and Claude Fable 5.2 commented on earlier drafts. These model checks do not constitute human expert review.

## Licence

The paper, its TeX sources and the accompanying documentation are licensed under [Creative Commons Attribution 4.0 International](LICENSE-CC-BY-4.0). The code and computational data are licensed under the [MIT License](LICENSE). Contributions are accepted under the same terms. References to third-party publications do not change their licences.
