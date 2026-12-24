# Proof guide

The [paper](../submission/PC-8547-Final-Technical-Note.pdf) contains all arguments. The [LaTeX source](../submission/PC-8547-Final-Technical-Note.tex) and [bibliography](../submission/references.bib) are the authoritative editable text. This guide locates the steps where a sign, endpoint or quantifier matters.

## A · Exclusion

In Sections 2–3 check reflected index order, the identity coefficient twelve and the removal of null descendants. Section 4 explains the external-dimension paths and the polynomial tests on compactified rays. Its interval table specifies which witness covers each endpoint. Section 5 handles the final path. The negative raw level-twelve value in SS is intentional. Only the prefix through level ten and one distribution at level twelve enter the signed branch. The ordinary test on this band is redundant.

Compare [the direct calculation](../certificates/work/exact.py), [Fourier reconstruction](../certificates/work/independent.py) and [the band check](../certificates/work/band.py). Both implementations use the same crossing conventions.

## B · Finite derivatives

The weights in [P13](../certificates/work/primal/P13.json) are initial rational values. Section 6 bounds the full correction by a contraction on a cube after accounting for the infinite remainder. Compare [the primary kernel](../certificates/work/primal/check.py), [the alternate kernel](../certificates/work/primal/multi.py) and [the correction test](../verification/outward.py). The modular determinant in [the separate rank test](../verification/hostile.py) concerns the preconditioner only.

## C · Uniformity

Section 7 proves spanning on the strictly coupled generalized free towers. The first proof varies spin and dimension together and adjusts finitely many weights. The second fixes spin, computes the large-dimension limit and applies weak separation. Both require a compact subset of the open long-scalar interval. The positive margin may depend on derivative order. Neither argument imposes fixed current coefficients or extra neutral gaps.

## D · Signed sums

Sections 8–10 give the moment equalities, boundary terms and weighted remainder bound. Sections 11–12 give an independent scalar application and a fixed-sample comparison. Section 13 spells out weak duality. A reduction in retained depth alone does not imply a reduction in verification time.
