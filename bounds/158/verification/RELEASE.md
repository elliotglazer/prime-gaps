# R02 · Prime gaps of at most 158

**Second edition, v2.0.0 · Internally reviewed.** The manuscript proposes an unconditional proof. The original [conditional edition](https://github.com/elliotglazer/astra-6-3-math/tree/prime-gaps-v1.0.0/prime-gaps) remains available at its own tag. The two editions have different claims.

| Item | Record |
|---|---|
| Paper | [146-page PDF](../manuscript/prime-gaps.pdf) and [TeX](../manuscript/main.tex) |
| PDF SHA-256 | 3bab6257e5770a7263170ec5f84d1931275147f61c37a8f4ad4fba0a3f881a26 |
| Scope | [Theorem, parameters and commands](../SCOPE.md) |
| Inventory | [Claims](CLAIMS.md), [published inputs](SOURCES.md), [computations](COMPUTATIONS.md) and [findings](FINDINGS.md) |
| Evidence | [Full manifest](../SHA256SUMS), [manuscript files](../manuscript/manifest.sha256), [calculation inputs](INPUTS.sha256), [transcript](REPLAY.txt) |

## Reviewed version

The private archive tag prime-gaps-158-v2.0.0 points to merge c460f0861c5bff397d4be06f2ecd45516f4ff0a9. The tag predates the separate README status update. The two votes covered the same TeX and PDF distributed here. The table identifies the archived records by run and SHA-256. It contains no reviewer payloads.

| Step | Run | Decision | Record SHA-256 |
|---|---|---|---|
| Joint reading | 49369799436.1 | Both accepted the proof. The application index needed 12 distinct locations. | 530ebd0f11d27f21af7eceaaa2d96ad743377c3681e39bb05b93d746f996ae1c |
| Index check | 49375917064.1 | All eight obligations satisfied. The two votes were replayed and the proof was accepted. | 59db44948f7bed82b73a3a96c128f54b09bc0220bf76aa3e79804dcac7a69e18 |

The reviewed commit is 5c8b1c943813799b6026072baba2f6ae5f187be1. Its direct child 72f6303fa75ace23bd3efe46dc60ca431d17b3b3 changed only the two index files and the checksums. No reviewer judgment was overridden. The merge has the same tree as that child. The review material stays in the archive. The bibliography here gives references, short descriptions and an index of uses. Check the statements against the cited editions.

## What changed

Appendix D supplies the estimate assumed in the first edition. The [inventory](CLAIMS.md#the-rational-large-sieve) gives the route through the two improvements of the exponent. The eight [questions about Young](YOUNG.md) are retained for comparison. The paper relies on the separately listed published results. The finite trial, shifts and final numerical margin have not changed.

## Verification and limitations

This record uses [Protocol_A tracked author verification](https://github.com/elliotglazer/protocols/blob/9d4be56ed4955ad66a82db6ed1acdbaf4f4144cb/Protocol_A.md). The review state of the argument, its load-bearing units and its dependencies is **Argued**. Automated internal review is recorded separately. There is no claim of human refereeing, formalization or priority.

GPT-6.3 Astra and Claude Fable 5.2 each reconstructed the dependencies from the TeX before comparison to the inventory. Each examined Appendix D, the eight related risks and the interfaces with the existing argument. The two final readings assessed the assembly, the source list, the reproduction record and all 31 earlier items. Both accepted. One reviewer belongs to the same model family as the author. Earlier incomplete and unfavorable readings are summarized in [the register](FINDINGS.md).

The readers had transcriptions of the external results. They worked from the TeX and the recorded reproduction evidence. The programs checked the rendered PDF and the printed data. The review carried forward earlier work on unchanged estimates and calculations within its original scope. It does not establish correctness of each external proof, and an arithmetic replay does not establish the analytic estimates. The [source list](SOURCES.md) identifies the 15 statements and 263 published-use locations. The readers each assessed the 261 listed locations on the reviewed manuscript. Additional locations recorded by either reviewer were appended to the index before merge. The proof, computation files and source statements remained unchanged. The [numerical record](COMPUTATIONS.md) describes the remaining software and floating-point assumptions.

## Reproduction from this directory

Two disposable copies of the 130 manuscript and calculation inputs reproduced the checks without network access. The paper route took 454.13 seconds. The native route took 1312.13 seconds. Each left the inputs unchanged. Times depend on the machine.

All 146 rebuilt pages matched in extracted text and RGB at 144 dpi. The checker verified 774 internal destinations, recovered 3,477 price pairs and rejected 58 altered cases. The native run regenerated 296 cells. The digest of the ordered bounds and frequency log is 31fb6551583ee1c11558ab2019dfd1937443688333ddaca47c8dcc25d3229529. The normalized excess exceeded 245.614 millionths before approximation loss.

The numerical programs preserve the original input layout where needed. Two generated shell scripts differ from the review copies only in comments and a relative path for locating the inputs. The verifier checks all 15 generated programs and drivers by digest. The TeX files and the distributed PDF are identical to the internally reviewed ones. The release manifest covers the full directory except itself.

The recorded checks used the original directory name for the numerical files. In this distribution the same 65 files live under computations/. The path adaptation was checked against all generated drivers, with the affected path digest recomputed. The numerical programs, data, TeX and PDF are unchanged.

## AI usage

GPT-6.3 Astra produced the proposed argument, manuscript and computations. Codex assisted with revisions and verification, including the proof in Appendix D. Elliot Glazer directed the project and claims no mathematical credit. GPT-6.3 Astra (same family) and Claude Fable 5.2 commented on earlier drafts. These model checks do not constitute human expert review.
