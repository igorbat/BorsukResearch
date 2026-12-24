# Asymptotic upper bound for Borsuk's partition number

[Borsuk Research](../README.md) · [Manuscript (PDF)](main_asymptotic_bound.pdf) · [LaTeX source](main_asymptotic_bound.tex)

Igor Batmanov, *A Hessian inequality for the exponential bound on Borsuk's partition number*.

Let $b(n)$ be the least number of parts of strictly smaller diameter
sufficient to partition every bounded set of positive diameter in
$\mathbb{R}^n$. Theorem 1 gives

$$
\limsup_{n\to\infty} b(n)^{1/n}<1.16572.
$$

This improves the exponential base of $2^{1/4}$ in Section 8 of
[Upper Bounds for Borsuk Numbers in Dimensions 9 to 32](../upper_bounds/README.md).
The improvement applies to the partition problem. The earlier manuscript
also treats illumination and gives explicit bounds for individual dimensions.

## Argument

Lemma 1 relates the first and third Hermite components of a contractive
Hessian. The proof keeps the quadratic component of a matrix product
and writes the gap in the inequality as a sum of nonnegative terms.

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

- [verify.py](scripts/verify.py) reads the eight parameters from the LaTeX source and checks the low-degree coefficients, the uniform tail bound and the final strict inequality using rational arithmetic.
- [crosscheck.py](scripts/crosscheck.py) uses a separate copy of the parameters, expands the coefficients and checks the final bound again using logarithms. It prints intervals rounded outwards.
- [tensors.py](scripts/tensors.py) checks the tensor contractions in Lemma 1 on 50 integer examples in dimensions 2 through 6.
- [fields.py](scripts/fields.py) checks the projections, the cancellation in equation (3) and the sum of squares on 28 two-dimensional matrix fields using exact Gaussian moments.

The last two scripts test finite examples. The general proof is in Section 1.

## Build the PDF

Run pdfLaTeX twice from `asymptotic/` to resolve cross-references.

```sh
pdflatex -interaction=nonstopmode -halt-on-error main_asymptotic_bound.tex
pdflatex -interaction=nonstopmode -halt-on-error main_asymptotic_bound.tex
```
