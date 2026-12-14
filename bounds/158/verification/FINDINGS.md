# Findings and responses

[Argument](CLAIMS.md) · [Published results](SOURCES.md) · [Computations](COMPUTATIONS.md) · [Review and release scope](RELEASE.md)

This register groups related observations. The [first edition’s register](HISTORY.md) preserves the earlier author responses, including objections to mathematical steps, missing source pages and checks interrupted before completion. Those dispositions concern the conditional claim. No earlier vote automatically carries over to the unconditional conclusion.

## Earlier conditional proof

| ID | Question | Assessment and follow-up |
|---|---|---|
| R1a | What exactly was checked in the later conditional review? | The proof checked at that point assumed (7.5). The two readers examined the implication, including its final assembly. Their conclusions apply to the conditional version. |
| R1b | Does the historical calculation’s target field establish an unconditional result? | The value 158 identifies the target of the calculation. It says nothing about analytic assumptions. The claim attached to a set of computations must be read in the corresponding theorem. |
| R1c | Did the derivations supply the bounds used in Z, beyond the arithmetic of adding them? | The follow-up separated the first-failure and small-cut argument, the adjoints, the ordinary term and the marked contraction. See [the interfaces](CLAIMS.md#where-the-implications-meet) and [the numerical checks](COMPUTATIONS.md). The earlier arithmetic alone did not close this question. |
| R1d | Was the local reciprocal on p. 71 of Young legible? | The published display was checked. [Y5](YOUNG.md) records the distinction between the factors in the definition and the series. The conditional proof left (7.5) as a premise. |

## Moving to the unconditional claim

An earlier wording change proposed to drop the condition by appealing directly to Young’s Theorem 1.1. The limited review did not approve that change. The cited statement and reduction were examined separately. The present manuscript has a different proof route.

| ID | Objection | Change and check |
|---|---|---|
| U1 | An earlier conditional review cannot establish the unconditional theorem. The title, summary, credits and status overstated that review. | [Theorem 1.1](../manuscript/opening.tex), the [abstract](../manuscript/main.tex), the [conclusion](../manuscript/conclusion.tex) and the [scope statement](../SCOPE.md) refer to the same proof. The status distinguishes internal model review from human expert review. |
| U2 | The deduction still read “Under (7.5)” while the theorem dropped that assumption. The moment estimate actually needs it. | The deduction now invokes a proved intermediate estimate. The [last step of Appendix D](../manuscript/chapters/rational-9.tex) gives the full range needed in [H](../manuscript/chapters/hybrid.tex). The common character, nonunit mask, product height and time normalization enter before [T](../manuscript/chapters/ternary.tex) uses the estimate on S74–S81. |
| U3 | The published proof raised unresolved questions about enlargement, conductor changes, omissions, residues, switching and uniformity. Some editions omitted the questions or left them inconsistent with the claim. | [Y1–Y8](YOUNG.md) retain the questions and map each to Appendix D. The argument uses the method of Young and avoids relying on the disputed proof. C13 tests small cases, including a negative control. The analytic estimates require a mathematical argument. |
| U4 | A partial comparison omitted the specification, data, PDF and ledger. Earlier result fields and differing PDF versions obscured which statement was reviewed. | The new review used the complete TeX, checks of the PDF’s identity and reproduction, and an inventory of the proof and its dependencies. The PDF digest for this edition is <code>3bab6257e5770a7263170ec5f84d1931275147f61c37a8f4ad4fba0a3f881a26</code>. The model readers worked from text and recorded checks. |
| U5 | Some geometry citations were online comparisons, and the specialization step needed support. | [L](../manuscript/chapters/local.tex) includes the specialization argument. See S04K, S04P and S04d in the [source index](SOURCES.md) and the [coefficient checks](supplement.txt). |

## Review of the new proof

| ID | Observation | Result |
|---|---|---|
| D01 | A first inventory recorded a limitation on decoding numerical data in a field for missing files. | The initial check stopped. A fresh inventory for that reader separated what was read from what was independently recomputed. The other complete inventory was retained. The limitation remains part of the review scope. |
| D02 | The S08c list omitted applications, including a product integral before the definition labelled virtual:def and the limiting argument following kernel:check. | The product and convergence arguments were already in [Y](../manuscript/chapters/virtual.tex) and [I](../manuscript/chapters/kernel.tex). [S08c](SOURCES.md#s08c) listed 40 uses after the first correction. The final inventory includes the small-cut cases as well. The expanded index identifies the other places relying on the same measure-theoretic results. |
| D03 | A locator for Montgomery and Vaughan’s Theorem 9.18 was wrong. The chapter has errata. | [S07](SOURCES.md#s07) points to §9.2, p. 287 and §9.4, p. 307. The [edition checks](editions.txt) distinguish the corrections concerning units and conjugation from the invoked statements. |
| D04 | A review form did not distinguish a correction elsewhere in the work from a correction to the cited statement. As a result, an affirmative report conflicted with its recorded notice. | The earlier round remained blocked. The next check separated unrelated errata from corrections affecting the statement used. Both readers assessed the complete argument and the corrected record again. Neither earlier assembly supplied a vote. |
| D05 | The source review identified eight more unindexed locations. The vote objecting to these omissions blocked that edition. | The additions cover the Mertens consequences in R and K under [S06b](SOURCES.md#s06b), the Gauss transform at the end of T under [S07](SOURCES.md#s07), small-cut factorizations in X and Y under [S08c](SOURCES.md#s08c) and Legendre majorants in I, U and X under [S09b](SOURCES.md#s09b). The expanded [application notes](applications.txt) also give the reductions and elementary background. |

For the fresh reading, a checked, valid use omitted from the index created an obligation to add its location before acceptance of the edition. A missing specialized input, invalid use, unverified inference or unresolved objection still blocked acceptance. The final index includes 2 additional published-use locations and 10 elementary locations required by those reports.

The final two readings each covered 31 earlier items and 261 indexed uses of 15 published statements. The source corrections did not alter any of the 31 TeX files, the PDF or the calculations. Details of what the readers did and the scope of their access are in the [review record](RELEASE.md). Residual limitations include reliance on the listed published statements, manual reasoning about the estimates, and the numerical and software assumptions in [the computational record](COMPUTATIONS.md#what-is-trusted).

## Reading note for [Appendix D7](../manuscript/chapters/rational-7.tex)

The sentence after `rat:B` calls $z'$ the Mellin inversion variable for $w_2$. With that convention the substitution is $v=-z'$, since $w_2(x)=x^2w(x)$ shifts the transform by two. The substitution $v=2-z'$ uses the variable for $w$ instead. Both conventions give the displayed integrand and the same residue at $v=1$. The reviewed TeX and PDF preserve the original sentence.

Claude Fable 5.2 flagged this notation and recommended independent expert scrutiny of D4–D5 and D7–D8. The two model readings provide internal evidence only.
