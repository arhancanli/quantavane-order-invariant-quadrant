# A short proof that a Poisson sprinkling of the quadrant carries no order-invariant measure

**Arhan Canli** (Quantavane). Preprint, version 1.1, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

This note gives a short proof of a theorem first proved by Benoit Vignali ([doi:10.5281/zenodo.25382129](https://doi.org/10.5281/zenodo.25382129), 18 December 2026).

Let X be a Poisson process of intensity one in the quadrant (0,∞)², ordered by coordinates. This is a random sprinkling of the future of a point in 1+1 dimensional Minkowski space. A stem is a finite down-set.

**Theorem.** Almost surely, for each minimal element x of X, the largest probability that x is the first element of a uniform linear extension of a stem with m elements tends to zero as m → ∞.

**Corollary.** Almost surely X carries no order-invariant measure in the sense of Brightwell and Luczak.

These are the answers to Problems 3 and 4 in Section 11 of [arXiv:0901.0242](https://arxiv.org/abs/0901.0242); Vignali gave them first.

## Who proved it first
**The result is not new.** It was first proved by Benoit Vignali, *Who is born first? Limit shapes for uniform linear extensions of sprinkled causal sets*, Zenodo, 18 December 2026, [doi:10.5281/zenodo.25382129](https://doi.org/10.5281/zenodo.25382129). That paper also treats light cones of every dimension and gives rates for the quadrant. Our proof was written on 23 December 2026, five days after the first version of that paper was public. Our first searches did not show that paper. We found it on the same day in a second search, after the proof was written, and the proof does not use it. We have read the introduction and the statements of that paper, not its proofs.

What this note offers is a short proof for the quadrant only.

## The idea
1. Give the elements of a stem random times instead of labels. The density at time zero of the time of a minimal element can only grow if one adds elements that are below none of the old ones, or if one removes other elements from the bottom. This follows from the FKG inequality.
2. The law of X is invariant under Lorentz boosts. The average over many boosts shows that at small scale the first element has no preferred place, provided that the early part of the stem lies near the light rays.
3. That it does so follows from a variational principle for the shape of a uniform linear extension and one explicit barrier for its Euler equation. The barrier is built from the heat kernel in the boost direction.

## What it means
Suppose that a universe grows one event at a time and only the relation of cause and effect may matter, not the labels of birth. Then its complete outcome cannot be a typical random sprinkling of the future of a point in 1+1 dimensions. There is no fair way to choose the first event, since the choice runs away along the light rays.

## Limits
- Complete, infinite sprinklings only. For each finite sprinkling the uniform measure is order-invariant.
- Typical sprinklings only: a set of probability one that is not described.
- No rate is proved here. Rates are in Vignali's paper.
- Nothing about causal sets that only resemble a sprinkling, about regions away from the light rays (there such measures exist), or about quantum growth.
- For higher dimensions see Vignali's paper.
- It is not evidence against causal sets as such.

## Programs
The proof does not depend on them. Python 3.9 or newer; the second one needs numpy. Each needs about a second and ends with one line `RESULT ALL CHECKS PASSED`. Details are in `programs/README.txt`.

| Program | What it tests |
|---|---|
| `check_mono.py` | the monotonicity of step 1 for the first element, the restriction identity (2) and the monotonicity in the size of the stem, exactly, on 160 random posets with 7 elements |
| `check_barrier.py` | the identity for the Euler equation, and the signs and constants of the barrier of Lemma 9, in floating point arithmetic at sample points |

## Status
Not peer reviewed, and nobody outside the project has checked it. The proof has not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proof, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
