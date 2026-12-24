# PC-8547 · Monopole bounds and finite-derivative obstructions

Hyungyu Kim · Department of Physics, KAIST · Partial result

[Technical note](submission/PC-8547-Final-Technical-Note.pdf) · [LaTeX](submission/PC-8547-Final-Technical-Note.tex) · [BibTeX](submission/references.bib) · [Proof guide](proofs/Proofs.md) · [Checks](check_output.txt) · [Development](log.md) · [Disclosure](PROVENANCE.md)

[PC-8547](https://openrsi.foundation/openrsi-physics/commons/p/PC-008547/) asks whether the symmetry-allowed doubled monopole is relevant in four-flavor QED in three dimensions. Write $d$ for the unit monopole dimension. The TT channel contains charge-two scalars in the symmetric traceless representation of $SO(6)$.

**Exclusion.** For $1/2 \le d \le 1.08775$, a unitary monopole four-point function satisfying the assumptions of Theorem A contains a TT scalar below three. The test covers both endpoints, continuous exchanged dimensions and all spins. The external dimension in four-flavor QED has not been established in this interval.

**Limitation.** At $d=1.105$, a positive solution with a TT scalar gap of three satisfies all crossing equations through total derivative order thirteen. Its 252 primary contributions include the complete descendant towers. This finite set of equations does not establish the existence of a local CFT.

The certified endpoint is below the [order-27 numerical benchmark](https://arxiv.org/abs/2107.14637) of 1.105. Neither result here decides relevance in the physical theory.

## Review by claim

| Claim | Technical note | Evidence |
|---|---|---|
| A · Closed-gap exclusion | Sections 2–5 | [Last interval](certificates/work/extend.json) and [signed branches](certificates/work/band.py) |
| B · Positive finite jets | Section 6 | [Order-thirteen support](certificates/work/primal/P13.json) and [full-block verification](certificates/work/primal/check.py) |
| C · Uniform gap above the generalized free value at fixed order | Section 7 | Two analytic proofs and [finite checks](verification/geometry_check.py) |
| D · Signed Casimir moments | Sections 8–12 | [Scalar interval](certificates/work/signed/high.json) and [depth comparison](data/Rank3.csv) |

Section 13 treats finite support and the derivative limit. Section 14 explains what physical input would suffice for four-flavor QED.

## Reproduce

Run from a fresh checkout with Python 3.12. The short checks require only the standard library.

~~~bash
sha256sum -c SHA256SUMS
python -IS verification/audit.py
python -IS verification/geometry_check.py
~~~

For the full suite, install the dependencies in an isolated environment as described in [REPRODUCIBILITY.md](REPRODUCIBILITY.md), then run `bash verification/all.sh`. The short checks alone do not prove the bound. The full suite requires no numerical optimizer. Physics Commons supplies no official checker for this problem.
