# Trace information and Wasserstein transport in growing rank

Paper 20 by omoriray. Preprint v1.0.0, December 29, 2026.

[Manuscript](paper/main.pdf) | [Submission edition](paper/tlms-submission.pdf)

## Results and scope

- **Theorem A** measures the worst Wasserstein distance of the expected
  empirical spectrum in turns. For common unnormalized trace error eta, let
  s be matrix size after removing the compulsory eigenvalue in odd SO, and
  a = min(1, eta/s). The bulk scale is the larger of 1/M and
  a min(p, 1 + log(1/a)), with zero noise term at a = 0. For odd SO and
  USp the theorem also gives the edge term and the logarithm at p = 3/2.
  For errors eta k^beta with beta > 0, the sharp infinity-order scale is
  the maximum of 1/M, a^(1/(1+beta)) and, in the edge cases,
  (a/r^2)^(1/(3+beta)). General unequal errors have upper bounds only.
- **Theorem B** shows that character tests cannot identify the full law.
  A torus representative of Haar passes even exact tests. For matrix size d
  and Frobenius distance divided by sqrt(d), the worst case for orders
  1 through 2 lies between sqrt(2)(1 - 1/sqrt(d)) and sqrt(2).
- **Theorem C** gives the exact unitary trace count ceil((M+1)/n) at
  zero error. On SU(n) for n >= 3, one node suffices for M < n.
  For M >= n the upper bound is ceil(2^15 M/n), with a matching order
  lower bound. On SU(2) the exact-rule growth is cubic in M.
- **Theorem D** computes the expected squared quadratic distance of the
  spectrum of a Haar unitary power from uniform measure. It also gives
  finite-order probability bounds.
- **Theorem E** uses tensor degree, counting defining and dual factors
  together. Exact character rules have order M raised to the real group
  dimension for fixed n. The constants are explicit. The general positive
  tolerance bounds need not match.
- The hyperelliptic application includes a point-count and squarefree
  averaging argument. The odd-rank Kloosterman application uses Katz's
  external monodromy and character estimate.

The paper distinguishes an expected one-point measure, a joint spectrum,
and a matrix law. The rate for one of these objects cannot be used for
another without further information. The document is a research preprint.
The calculations below do not establish novelty or replace proof review.

## Reproduction

Run from the project root with Python 3.10 or newer, Node.js 18 or newer
and Tectonic. No third-party Python packages or npm packages are needed.
The build uses cached TeX resources. On a fresh installation, first run
Tectonic without --only-cached to populate its cache.

~~~text
python scripts/verify_certificates.py
node .github/check.mjs
~~~

The exact suite reports 26635 checks including 504 rejected mutations.
It uses matrix units and dual bases, Laurent products for Haar integrals,
interlacing patterns, cyclotomic division and rational inequalities.
It also compares circular quantile costs with the Fourier formula,
checks signed character expansions, and enumerates squarefree cubics
and quintics over F_3 with point counts over F_3 and F_9. Mutations
are deliberately altered values or formulas in finite test cases.

The Node checker verifies ASCII, metadata, cross-references, byte equality
of the sources and the exact suite. It builds both editions with Tectonic,
rejects diagnostic warnings and bad boxes, and checks for 21 pages each.
On Windows the checker selects paper/fonts.conf for Fontconfig. The
source of record is paper/main.tex. After editing, copy it byte for byte
to paper/tlms-submission.tex before checking.

The MIT license covers the files distributed here. Citation metadata
is supplied in CITATION.cff and .zenodo.json.
