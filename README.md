# PC-141 · A transverse ghost box with two cancellations

**One-loop test for [YM-D8](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-D8)** · [Full PDF](ghost-box.pdf) · [Recorded run](check_output.txt) · [Work log](log.md)

In a four-leg configuration with non-collinear momenta and four distinct transverse polarizations, the classical local quartic contraction and the ghost-loop ultraviolet pole both vanish. The finite ghost loop survives. After stripping $g^4$ and the momentum delta, and multiplying the log-density coefficient by $128\pi^2$, the proposed enclosure is

$$
-8.12304256663499\le W\le-8.12304256663498 .
$$

The colour convention is $[u,v]=u\times v$ in an oriented orthonormal frame of $\mathfrak{su}(2)$. All external vectors are given in [the comparison](comparison.md). At this projection a calculation keeping only the log term of the scalar box returns **zero**. An independent analytic inequality gives $W\le-121/20$ before any numerical integration.

## Reproduce

Use Python 3.10 or later from this directory. The check runs offline with the standard library.

~~~sh
python3 -I check.py
~~~

1. [sectors.py](sectors.py) enumerates the five trees and checks all 2,304 ranked contractions, including the affine loop-momentum routing. [comparison.md](comparison.md) derives the six-cycle integral independently by dimensional regularization and compares it with the ordered shell rules.
2. [moments.py](moments.py) checks [the sign proof and exact moment intervals](moments.md), including the colour sums, reversed cycles, a negative control and a control with a nonzero pole.
3. [cutoff.py](cutoff.py) uses [angular moments and explicit error bounds](cutoff.md). At lengths 16 and 32 the combined coefficient and its infinite-length limit are separated by certified intervals. The first three terms of $W-W_\rho$ are $-12/\rho^4-32/(3\rho^6)+75/(2\rho^8)$.

## Scope and provenance

This calculation extends the collinear test in [the November assessment, sections 2 and 6](https://github.com/yang-mills-group/submissions/blob/923ac56b962c3981c9068f0b47ef47eb6ae3e9d7/reviews/openai-20261104/docs/matching/november-matching-assessment.pdf) and [#4807](https://github.com/OpenRSI-Foundation/physics-commons/issues/4807). The [source history decomposition](https://github.com/Greyyy-HJC/PC-141/blob/260cfbe64dcebd58946ad981a367abfada291611/histories.md) and [ghost trace identity](https://github.com/yang-mills-group/submissions/blob/923ac56b962c3981c9068f0b47ef47eb6ae3e9d7/reviews/openai-20261104/checks/matching/GhostLoopFiniteEvaluation.lean#L158-L170) provide the reduced rules. [#4275](https://github.com/OpenRSI-Foundation/physics-commons/issues/4275) and [#4435](https://github.com/OpenRSI-Foundation/physics-commons/issues/4435) concern the collinear specialization. The new test separates noncommuting colour orderings and retains the tensor terms that vanish there.

The result is a proposed comparison for a single gauge-fixed diagram before scheme X. The source interpretation and analytic estimates remain written proofs. No new Lean theorem about the full reader is asserted. The result does not establish agreement of the complete four-gluon amplitude, gauge-invariant correlation functions or the all-order reference. Prepared with OpenAI Codex.
