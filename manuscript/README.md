# Flores–Peltola Conjecture 1.2: the (2,2,2) counterexample

The note addresses Conjecture 1.2 of Flores and Peltola,
[arXiv:1811.12364v2, p. 8](https://arxiv.org/abs/1811.12364v2).
For q = exp(pi i/6), the two projected boundary generators and the corner
unit do not generate the Jones–Wenzl algebra with valences (2,2,2).
The same failure holds whenever the order of q squared is six.

## Contents

- `note.tex`, `matrices.tex`: the main text and the five explicit matrices.
- `certificate.json`: exact rational-pair matrices and successive row vectors,
  with omega squared equal to 3.
- `verify.py`: rational checks of every matrix and separating-vector identity.
- `verify_diagrams.py`: enumeration of all 132 planar diagram basis elements,
  exact corner and generated-algebra ranks, and the separating element.
- `verify_siblings.py`: adjacent-pair polynomial spans, the hyperplane decomposition
  on all 132 compressed diagrams, and the valenced-diagram multiplicities.
- `verification.json`, `diagram-verification.json`, `sibling-verification.json`:
  expected finite-check output.
- `metadata.json`: authors, license, statement, source locator and formal statement.

## Build the PDF

Use Tectonic 0.17.0:

```sh
tectonic --untrusted note.tex
```

Alternatively, use a standard LaTeX installation containing the packages named
in `note.tex`:

```sh
pdflatex -no-shell-escape -interaction=nonstopmode note.tex
pdflatex -no-shell-escape -interaction=nonstopmode note.tex
```

The bibliography is embedded in the TeX source; BibTeX is unnecessary.

## Reproduce the finite identities

Python 3.10 or later is sufficient; all three programs use the standard library.
No network connection is needed for the arithmetic checks.

```sh
python3 verify.py > matrix-output.json
python3 verify_diagrams.py > diagram-output.json
python3 verify_siblings.py > sibling-output.json
diff -u verification.json matrix-output.json
diff -u diagram-verification.json diagram-output.json
diff -u sibling-verification.json sibling-output.json
```

The matrix output has five quadratic, eight ordered adjacent, and twelve ordered
distant relations, two compressed-generator eigenvector identities, and seven
successive row identities. The separating coordinate, numbered 6 from zero,
is the rational pair `["0", "-2/3"]`, meaning minus two omega over three.
The diagram output gives generated-corner dimension 14, full-corner dimension 15,
and full-corner dimension 15 after adjoining the witness. The ambient-unital
generated algebra also has dimension 15, but is a different subspace from the
corner: it contains the ambient unit and excludes the witness.

The diagram convention uses cyclic boundary labels: top points 0 through 5
from left to right, then bottom points 6 through 11 from right to left.
Each tuple records a point's partner. Diagram multiplication stacks the first
diagram above the second and assigns a factor minus omega to each closed loop.
The recursive enumeration pairs the first point with every admissible odd-offset
partner, then recurses independently inside and outside that pair. This enumerates
every noncrossing matching exactly once. Exact elimination spans all P D P and
closes the generated span under multiplication by each boundary generator.

## Scope of the mathematics

The full row-space separation argument is written in the note. The finite
matrix identities and diagram dimensions are checked by the two Python programs.
The pinned
[JonesWenzlGenerationRefutation.lean](https://github.com/the-omega-institute/trureturing/blob/3bedf2870aacc6e7f17353444aadaa49fb73157c/D5/S3/Quantum/Algebra/JonesWenzlGenerationRefutation.lean)
contains `D5.S3.Quantum.Algebra.JonesWenzlGenerationRefutation.result`, proving
the negation of `claim`, the universal ambient-unital generation assertion.
The sign/inversion corollary and the equivalent valenced-algebra statement are
written deductions. The 14/15 dimension comparison is a separate finite calculation.
The adjacent-two-box obstruction, the hyperplane characterization and the sharpness
statements are written corollaries, rather than additional assertions of `result`.
Each adjacent-pair algebra is three-dimensional and generated polynomially by its
boundary element. Their combined generated algebra has dimension 14. In particular,
the alternative three-vertex family has the same obstruction. Its maximum-valence
extension is not posed in the source; the obstruction is a further consequence.
For the row functional
f(a) = (ell rho(a))_6, the generated algebra equals ker(f) within the corner;
F(a) = -sqrt(3) f(a)/2 gives a = (a-F(a)Z)+F(a)Z with the first term in that algebra.

The precise covered expectations are Conjecture 1.2 on p. 8 of
arXiv:1811.12364v2, the paragraph after (B.7) on p. 82 of
arXiv:1801.10003v2, its Conjecture 2.11 on p. 28, and pp. 9 and 35 of
arXiv:2008.06038v1.
The source-coverage table distinguishes these from the sparse-valence presentation
expectation on p. 9 of arXiv:1811.12364v2 and from quantum Schur–Weyl duality.

The note also cites Fendley–Krushkal's 2008 chromatic/BMW nonsurjectivity
assertion (arXiv:0806.3484v1, Remark 4.4) and Evans–Pugh's generic-parameter
surjectivity correction (arXiv:1804.07714v3, Proposition 6.1). The order-six
result concerns the full specialized Jones–Wenzl corner.

## Authors and license

Haobo Ma — ChronoAI Pte Ltd, Singapore.

Wenlin Zhang — National University of Singapore; ChronoAI Pte Ltd, Singapore.

Copyright 2026 Haobo Ma and Wenlin Zhang. Licensed under
[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/)
(CC BY 4.0; `cc-by-4.0`).
