# Trace information and Wasserstein transport in growing rank

Paper 20 by omoriray. Preprint v2.0.0, December 30, 2026.

[Manuscript](paper/main.pdf) | [Submission edition](paper/tlms-submission.pdf)

## Results and scope

- **Theorem A** measures the worst Wasserstein distance of the expected
  empirical spectrum in turns. For common unnormalized trace error eta, let
  s be matrix size after removing the compulsory eigenvalue in odd SO, and
  a = min(1, eta/s). The bulk scale is the larger of 1/M and
  a min(p, 1 + log(1/a)), with zero noise term at a = 0. For odd SO and
  USp the theorem also gives the edge term and the logarithm at p = 3/2.
  With a = r^(-(1+gamma)), gamma > 0, and 1/M = o(a), the edge overtakes
  the bulk at orders above 3(1+gamma)/(2 gamma). At p = 3/2 the bulk wins.
  Proposition 4.1 treats even measures with reference density comparable
  to min(1, (r z)^alpha) at the reflection endpoints. The edge width is
  (a/r^alpha)^(1/(alpha+1)) and the critical order is 1+1/alpha.
  For errors eta k^beta with beta > 0, Corollary 4.3 gives sharp
  infinity-order bounds. General unequal errors have upper bounds only.
- **Theorem B** bounds worst-case full-group transport under character
  tests between sqrt(2)(1 - 1/sqrt(d)) and sqrt(2) exp(p/(8D)), where
  D is real group dimension and distance is Frobenius norm divided by
  sqrt(d). The limit is sqrt(2) whenever p = o(D), even for exact tests.
- **Theorem C** gives a zero-error trace lower bound ceil((M+1)/n)
  for both unitary groups, attained on U(n). On SU(n) for n >= 3 the
  order is max(1, M/n), with one node for M < n. On SU(2) it is M^3.
- **Proposition D** computes the expected squared quadratic distance of
  the spectrum of a Haar unitary power from uniform measure.
- **Theorem E** gives order M^D for character rules on U(n) and SU(n)
  with fixed n >= 2 and rank k. This holds through absolute errors
  c'_n M^(-(D+k)/2). Tensor degree counts defining and dual factors
  together. The optimal dependence on larger errors remains open.
- **Theorem F** gives 1/(32 pi q g) <= W_p <= C/g for the expected
  spectrum in the monic squarefree degree 2g+1 hyperelliptic family
  over odd F_q, g >= 4, uniformly from order one to infinity.
- **Corollary 9.1** uses Katz's Theorem 13.5.3 and hook characters.
  For odd n >= 3 in odd characteristic, Kloosterman mean spectra
  satisfy W_infinity = O_n(q^(-1/(2n))). With X = q^(1/(2n)) >= 32
  the bound is O(1/(n X)) with an absolute constant.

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

The exact suite reports 59845 checks including 1370 rejected mutations.
It includes 3956 hook dimension comparisons against Weyl products,
Casimir and exponential moment normalizations, exact Toeplitz pivots,
character error bounds, edge exponents and frequency-dependent sums.
It compares circular quantile costs with the Fourier identity and
enumerates squarefree monic cubics, quintics and degree-nine polynomials
over F_3 with point counts over F_3 and F_9. Mutations are deliberately
altered formulas or values in finite test cases.

The Node checker verifies ASCII, metadata, cross-references, byte equality
of the sources and the exact suite. It builds both editions with Tectonic,
rejects diagnostic warnings and bad boxes, and checks for 20 pages each.
The checker sets SOURCE_DATE_EPOCH to midnight UTC on the release date.
On Windows it creates and removes a temporary Fontconfig file. The
source of record is paper/main.tex. After editing, copy it byte for byte
to paper/tlms-submission.tex before checking.

The MIT license covers the files distributed here. Citation metadata
is supplied in CITATION.cff and .zenodo.json.
