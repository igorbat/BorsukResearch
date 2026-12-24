# Asymptotic upper bound for Borsuk's partition number

[Borsuk Research](../README.md) · [Manuscript (version 2, PDF)](main_asymptotic_bound.pdf) · [LaTeX source](main_asymptotic_bound.tex)

Igor Batmanov, *A Hessian inequality for the exponential bound on Borsuk's partition number*.

Let $b(n)$ be the least number of parts of strictly smaller diameter
sufficient to partition every bounded set of positive diameter in
$\mathbb{R}^n$. Theorem 1 gives

$$
\limsup_{n\to\infty} b(n)^{1/n}<1.16544.
$$

Version 1 gave the bound $1.16572$. This revision strengthens the
Hessian estimate and updates the rational certificate. Both versions
use the same reduction to a common cone and the same Gaussian transport.
For individual dimensions and the separate illumination problem, see
[Upper Bounds for Borsuk Numbers in Dimensions 9 to 32](../upper_bounds/README.md).

## Argument

Let $J$ be a contractive Hessian, let $J_1,J_3$ be its first and third
Gaussian Hermite components, and put $S=\mathbb E[J_1^2]$. Lemma 1 gives

$$
\frac32\operatorname{tr} S\le \operatorname{rank} S+\mathbb E\|J_3\|_{\mathrm{HS}}^2.
$$

The proof works one column at a time in an eigenbasis of $S$. Weighting
each nonzero column by the reciprocal of its eigenvalue in the squared
norm makes Bessel's inequality applicable to the normalised tensor slices.
For the cone reflection, this gives the linear constraint
$3a_2-4a_4\le1$ on its normalised Hermite energies.

Sections 2 and 3 apply the lemma to the reflection associated with a
self-dual cone shared by all vertices in one radial shell. The Gaussian
transport argument builds on [the note curated by Andriy Prymak](https://prymak.net/aiomn/2610-02v1.pdf).
Section 4 gives exact rational parameters and checks the exponential base.

## Verify the calculations

Run these commands from `asymptotic/` with Python 3.10 or later.
All four scripts use only the standard library.

```sh
python3 -B scripts/verify.py
python3 -B scripts/crosscheck.py
python3 -B scripts/tensors.py
python3 -B scripts/fields.py
```

- [verify.py](scripts/verify.py) reads the seven parameters from the LaTeX source and checks the low-degree coefficients, the uniform tail bound and the final strict inequality using rational arithmetic.
- [crosscheck.py](scripts/crosscheck.py) uses a separate copy of the parameters, expands the coefficients and checks the final bound again using logarithms. It prints intervals rounded outwards.
- [tensors.py](scripts/tensors.py) tests the column identities, Bessel bound and reciprocal weights on 100 symmetric tensor examples in dimensions 2 through 6, including singular matrices.
- [fields.py](scripts/fields.py) uses exact Gaussian moments for 28 two-dimensional matrix fields. It computes the weights from the Moore–Penrose inverse of $S$ in the original coordinates.

The last two scripts test finite examples. The general proof is in Section 1.

## Build the PDF

Run pdfLaTeX twice from `asymptotic/` to resolve cross-references.

```sh
pdflatex -interaction=nonstopmode -halt-on-error main_asymptotic_bound.tex
pdflatex -interaction=nonstopmode -halt-on-error main_asymptotic_bound.tex
```
