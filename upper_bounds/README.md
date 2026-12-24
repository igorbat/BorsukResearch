# Upper Bounds for Borsuk Numbers in Dimensions 9 to 32

[Borsuk Research](../README.md) · [Version 2 (PDF)](main_upper_bounds_borsuk_v2.pdf) · [LaTeX source](main_upper_bounds_borsuk_v2.tex) · [Bounds by method](bounds_v2.csv)

Igor Batmanov, *Upper Bounds for Borsuk Numbers in Dimensions 9 to 32*.

The manuscript gives upper bounds for partitions of arbitrary bounded
sets of positive diameter into parts of strictly smaller diameter. These
include $b(9)\le 80$ and $b(16)\le 5305$.

Theorem 1 lists all 24 bounds. Sections 2 and 3 construct nonobtuse
covers using parity and weights modulo three. Section 4 proves that eight
sets are necessary on the ordinary sphere. Sections 5 and 6 give the
fixed-angle polar estimate and the covering argument for partitions and
illumination. Section 7 contains the numerical certificate for dimensions
16 through 32 and compares the results with earlier constructions.
Section 8 gives the asymptotic consequences.

The [separate manuscript on the asymptotic bound](../asymptotic/README.md)
improves the exponential base for partitions from $2^{1/4}$ in Section 8
to below $1.16572$.

## Check the numerical results

Run the examples from `upper_bounds/`. The verification scripts use
Python 3.10 or later with the standard library.

```sh
python3 -B scripts/v2/check.py
```

[check.py](scripts/v2/check.py) checks the numerical certificates against
the manuscript, recomputes products of covers, compares the tables in
Theorem 1 and Section 7, and regenerates [bounds_v2.csv](bounds_v2.csv).
Here `k` is the transverse dimension `n-2`. The last column is the smaller
of the available bounds from the two methods.

- [cover12.py](scripts/v2/cover12.py) verifies both families of exceptional sign words in Section 3.5 by interval arithmetic.
- [audit.py](scripts/v2/audit.py) checks the scalar inequalities and counts for dimensions 12, 13 and 14 and repeats the interval check on a different grid.
- [verify_spectral.py](scripts/v2/verify_spectral.py) verifies the polar and residual bounds by a positive series and upward rounding.
- [crosscheck.py](scripts/v2/crosscheck.py) reads the certificate from the v2 source and checks it using integration by parts and the reciprocal probability series.

The numerical checks do not establish the geometric arguments or the priority of the results. Independent review is pending.

## Build the PDF

The LaTeX source includes its own bibliography. Run pdfLaTeX twice to
resolve cross-references.

```sh
pdflatex -interaction=nonstopmode -halt-on-error main_upper_bounds_borsuk_v2.tex
pdflatex -interaction=nonstopmode -halt-on-error main_upper_bounds_borsuk_v2.tex
```
