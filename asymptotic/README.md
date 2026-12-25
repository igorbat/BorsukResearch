# Asymptotic upper bound for Borsuk's partition number

[Borsuk Research](../README.md) · [Manuscript (version 2, PDF)](main_asymptotic_bound.pdf) · [LaTeX source](main_asymptotic_bound.tex)

Igor Batmanov, *A Hessian inequality for the exponential bound on Borsuk's partition number*.

Let $b(n)$ be the least number of parts of strictly smaller diameter
sufficient to partition every bounded set of positive diameter in
$\mathbb{R}^n$. Theorem 1 gives

$$
\limsup_{n\to\infty} b(n)^{1/n}<1.165102.
$$

The first version gave $1.16572$. Version 2 retains the fourth Hermite
projection in the Hessian estimate and uses a fourth-moment bound for
the Jacobian of the Gaussian transport. The certificate in Section 5
gives the slightly sharper bound $C_*<1.1651014$.

For individual dimensions and the separate illumination problem, see
[Upper Bounds for Borsuk Numbers in Dimensions 9 to 32](../upper_bounds/README.md).

## Argument

Let $J$ be a contractive Hessian, let $J_k$ denote its Gaussian Hermite
component of degree $k$, and put $S=\mathbb E[J_1^2]$. Lemma 1 gives

$$
1.49686\,\operatorname{tr} S \le \operatorname{rank} S
+ \frac34\mathbb E\|J_3\|_{\mathrm{HS}}^2
+ \frac13\mathbb E\|J_5\|_{\mathrm{HS}}^2.
$$

The proof normalises the nonzero columns of $J_1$ in an eigenbasis
of $S$. The fourth projection of $JJ_1$ receives contributions from
$J_3$ and $J_5$. Full symmetry of the seven indices of the tensor of
$J_5$ limits how much cancellation can occur between them.

Section 2 applies the lemma to reflection in a self-dual cone. The
normalised Hermite energies of the reflection satisfy

$$
2.99372a_2-3a_4-2a_6\le1.
$$

Sections 3 and 4 use Gaussian transport and the fourth moment of the
smoothed Hessian. The construction and the moment estimate build on
[Sections 2, 5 and 8 of the note curated by Andriy Prymak](https://prymak.net/aiomn/2610-02v1.pdf).
Section 5 combines the energy constraint with a uniform bound on the
remaining degrees to obtain the stated base.

## Verify the calculations

Run these commands from `asymptotic/` with Python 3.10 or later.
All four scripts use only the standard library.

```sh
python3 -B scripts/verify.py
python3 -B scripts/crosscheck.py
python3 -B scripts/tensors.py
python3 -B scripts/fields.py
```

- [verify.py](scripts/verify.py) reads the seven parameters from the LaTeX source. It checks the discriminant in Lemma 1, the first three coefficients, the uniform tail bound and the strict squared margin in Section 5 using rational arithmetic.
- [crosscheck.py](scripts/crosscheck.py) uses a separate copy of the parameters. It computes the kernels by a differential recurrence, expands the coefficients and bounds the base using rational intervals for logarithms.
- [tensors.py](scripts/tensors.py) tests the quadratic projection and reciprocal weights on 100 symmetric tensor examples in dimensions 2 through 6.
- [fields.py](scripts/fields.py) computes exact Gaussian moments for 28 two-dimensional matrix fields. It tests the fourth projection bound and the final Hessian estimate on the 14 fields with full tensor symmetry through degree five.

The last two scripts test finite examples. The general proof is in Section 1.

## Build the PDF

Run pdfLaTeX twice from `asymptotic/` to resolve cross-references.

```sh
pdflatex -interaction=nonstopmode -halt-on-error main_asymptotic_bound.tex
pdflatex -interaction=nonstopmode -halt-on-error main_asymptotic_bound.tex
```
