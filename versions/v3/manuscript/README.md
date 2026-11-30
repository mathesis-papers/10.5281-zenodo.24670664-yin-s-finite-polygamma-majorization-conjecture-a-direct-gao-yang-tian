# Yin's finite polygamma majorization conjecture

Li Yin's Conjecture 4.1, *Journal of Mathematical Inequalities* 16(3) (2022),
915–921, p. 920, DOI `10.7153/jmi-2022-16-62`, gives the posing statement.
The general failure of monotonicity is a specialization of Yang–Tian (2023),
Theorem 5(ii), Lemma 10 and Remark 11; the two-factor case follows from Gao
(2010), Theorem 1.2(2)(a), and Gao (2019), Theorem 1.1(2)(a), together with
finite-sum strictness and the endpoint at zero. The note gives the exact
finite image, tail and iterated limits, separate two- and four-factor
witnesses, and a strict lower bound by Yang's 2025 Theorem 2. It also proves
the cutoff-one two-factor shape and gives a sharp minimum in closed form.

## Build and check

The bibliography is embedded; no other TeX inputs are needed. With Tectonic
0.17.0, use:

```sh
SOURCE_DATE_EPOCH=1795996800 tectonic note.tex
python3 verify.py --output verification.json
python3 verify_shape.py > shape-checks.json
```

Alternatively, run `pdflatex note.tex` twice. `verify.py` uses the Python
standard library. `verify_shape.py` uses `python-flint` 0.9.0 for exact
rational polynomial arithmetic. Each checker is independent of the PDF build.

## Mathematical coverage

The [pinned Lean source](https://github.com/the-omega-institute/trureturing/blob/c15bee0e5b7c49861cea51efc810a606dcceadf5/D5/S3/Analytic/SeriesInequalities/YinPolygammaMajorizationRefutation.lean)
contains `family_failure`, which proves both failures of weak monotonicity in
the neighboring-order family for finite `p >= 1`, `k > 0`, `m >= 2` and
lengths `l+2`. The declaration `result` proves the negation of Yin's full
finite conjecture. The note specifies the derivative and moment lemmas and
their limits. The arbitrary-majorization image, strict lower bound, weighted
extension, tail, iterated limits, derivative-limit correction, cutoff-one
shape and digamma image have written proofs.

`verification.json` describes finite rational checks of moment, scaling,
Taylor and digamma identities, the two-factor witness, and quadratic-field
identities for the sharp minimum. `shape-checks.json` gives the rational
four-factor evaluations and exact Sturm counts for all admissible two-factor
tuples up to the stated order bound at each of five cutoffs. The quotient's
shape for arbitrary finite cutoff and arbitrary tuple length is open here.

## Authors and license

Haobo Ma (ChronoAI Pte Ltd, Singapore), followed by Wenlin Zhang (National
University of Singapore; ChronoAI Pte Ltd, Singapore).

[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/)
(`cc-by-4.0`).
