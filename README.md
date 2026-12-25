# Borsuk Research

How many parts of strictly smaller diameter are needed to partition a bounded
set of positive diameter in Euclidean space? The Borsuk number $b(n)$ is the
least number that works for every such set in dimension $n$.

## Research projects

| Project | Main result | Materials |
| --- | --- | --- |
| [Boolean cube and constant-weight slices](boolean/README.md) | At most $n+1$ parts for subsets of the Boolean cube in dimensions 10 and 11. At most $n$ parts for subsets of a constant-weight slice through dimension 11. | [Code](boolean/) · [Tables](boolean/RESULTS.md) · [Data](boolean/data/) |
| [Ternary cube](ternary/README.md) | At most $n+1$ parts for subsets of the ternary cube through dimension 8. | [Code](ternary/) · [Tables](ternary/RESULTS.md) · [Colouring certificates](ternary/certs/) |
| [Upper bounds in dimensions 9–32](upper_bounds/README.md) | Bounds on $b(n)$ in 24 dimensions, including $b(9)\le 80$ and $b(16)\le 5305$. | [Manuscript](upper_bounds/main_upper_bounds_borsuk_v2.pdf) · [Table](upper_bounds/bounds_v2.csv) · [Verification scripts](upper_bounds/scripts/v2/) |
| [Asymptotic upper bound](asymptotic/README.md) | $\limsup_{n\to\infty} b(n)^{1/n}<1.165102$ via a Hessian inequality and a fourth-moment bound for Gaussian transport. | [Manuscript](asymptotic/main_asymptotic_bound.pdf) · [LaTeX](asymptotic/main_asymptotic_bound.tex) · [Verification scripts](asymptotic/scripts/) |

## Papers

- Igor Batmanov and Vsevolod Voronov, [The Borsuk Problem for Subsets of the Vertices of the Boolean Cube in Dimensions 10 and 11](https://arxiv.org/abs/2504.01233).
- Igor Batmanov, [The Borsuk Problem for Subsets of the Vertices of the {-1, 0, 1}-Cube in Dimensions 7 and 8](https://arxiv.org/abs/2612.29020).
- Igor Batmanov, [Upper Bounds for Borsuk Numbers in Dimensions 9 to 32](upper_bounds/main_upper_bounds_borsuk_v2.pdf) (manuscript, version 2).
- Igor Batmanov, [A Hessian inequality for the exponential bound on Borsuk's partition number](asymptotic/main_asymptotic_bound.pdf) (manuscript, version 2).

## Reproducing the results

Each project has its own instructions. From the repository root, run the
following checks with Python 3.10 or later and the standard library.
They verify the 235 ternary root certificates, the bounds in dimensions
9–32 and the rational certificate for the asymptotic bound, respectively.
The second command also regenerates the CSV table.

```sh
python3 -I ternary/verify_certs.py ternary/certs
python3 -B upper_bounds/scripts/v2/check.py
python3 -B asymptotic/scripts/verify.py
```

To build all C++ programs in `build/`, run `./build.sh` with a C++17 compiler
(`g++` by default, or set `CXX`). To build just one project, run `./build.sh`
inside `boolean/` or `ternary/`. Each local build writes to its own `build/`
directory. The SAT experiments call [Kissat](https://github.com/arminbiere/kissat)
as an external executable.

For users of earlier releases, `cube/`, `slices/`, `data/` and `RESULTS.md`
now live under [boolean/](boolean/). The repository-wide build keeps the
original executable names and paths.

## License

[Apache License 2.0](LICENSE).
