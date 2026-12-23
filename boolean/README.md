# Boolean cube and constant-weight slices

[Borsuk Research](../README.md) · [Paper on arXiv](https://arxiv.org/abs/2504.01233) · [Results](RESULTS.md) · [Data](data/)

Igor Batmanov and Vsevolod Voronov, *The Borsuk Problem for Subsets of
the Vertices of the Boolean Cube in Dimensions 10 and 11*.

This project studies two partition problems for sets of at least two vertices.

- **Boolean cube.** In dimensions $n=10$ and $11$, every subset of
  $\{0,1\}^n$ admits a partition into at most $n+1$ parts of strictly
  smaller diameter. The result was previously known through dimension 9.
- **Larman's problem.** A constant-weight slice consists of the vertices
  with exactly $k$ ones. Through dimension 11, every subset of such a
  slice admits a partition into at most $n$ parts of strictly smaller diameter.

On the Boolean cube, Hamming distance equals squared Euclidean distance.
For a fixed diameter, the programs construct a finite family of supersets
that covers all relevant subsets up to isometry. The search starts with a
pair at the diameter and restricts candidates to the intersection of the
two balls centred at its endpoints. A SAT solver colours the graph joining
vertices at the target distance. Restricting a colouring to a covered subset
gives the required partition.

## Build and run

Run the examples from `boolean/`. The build requires Bash and a C++17
compiler (`g++` by default, or set `CXX=clang++`). To run the experiments,
replace `/path/to/kissat` with the path to a compiled
[Kissat](https://github.com/arminbiere/kissat) executable.

```bash
./build.sh
mkdir -p work/cube
./build/v2_n10k2 /path/to/kissat work/cube
```

This builds 19 cube programs and three slice programs in `build/`, then
runs the first row of Table 1. Look for `1002: 1` under `results`.

Every program takes the solver path and an existing working directory
for temporary files and results. Pass both arguments to override the
machine-specific defaults. Use paths without spaces and separate working
directories for concurrent runs.

To compile individual programs, use commands like these.

```bash
mkdir -p build
g++ -std=c++17 -O2 -Icube/include -o build/v2_n10k6_5 \
    cube/experiments/v2_n10k6_5.cpp cube/src/helpers.cpp
g++ -std=c++17 -O2 -Islices -pthread -o build/larman_perebor \
    slices/larman_perebor.cpp slices/sat.cpp
```

## Boolean cube experiments

Each file in [cube/experiments/](cube/experiments/) corresponds to one
row in Tables 1 and 2 of [RESULTS.md](RESULTS.md). In the executable names,
`n` is the dimension and `k` is the Hamming diameter. Cases with $k=6$
are grouped by the largest clique in the diameter graph, up to isometry.

| Case | Dimension 10 | Dimension 11 |
| --- | --- | --- |
| $k=2,4,8$ | `v2_n10k2`, `v2_n10k4`, `v2_n10k8` | `v2_n11k2`, `v2_n11k4`, `v2_n11k8` |
| $k=6$, $K_2$ or $K_3$ | `v2_n10k6_2`, `v2_n10k6_3` | `v2_n11k6_2`, `v2_n11k6_3` |
| $k=6$, $K_4$ | `v2_n10k6_4_1`, `v2_n10k6_4_2` | `v2_n11k6_4_1`, `v2_n11k6_4_2`, `v2_n11k6_4_3` |
| $k=6$, $K_5$ | `v2_n10k6_5` | `v2_n11k6_5_1`, `v2_n11k6_5_2`, `v2_n11k6_5_3` |

Each source file fixes the dimension, diameter, starting clique (`S`),
forbidden configurations (`Fbd`), initial chunk size (`M₁`) and solver
time limit. [bruteforce.h](cube/include/bruteforce.h) implements the
search and pruning. [helpers.h](cube/include/helpers.h) and
[helpers.cpp](cube/src/helpers.cpp) implement the cube geometry.

### Reading the output

The tables use `depth:count`. For a starting clique of size $r$, convert
the output as follows.

| Output | Meaning | Table entry |
| --- | --- | --- |
| `1000 + s: c` under `results` | A colouring of `base ∪ chunk ∪ tail` closed the subtree. | `TLeaves` at depth $s$, count $c$ |
| `s: c` under `results` | The solver found no colouring in the allotted time or proved the graph uncolourable. The search branched. | `OLeaves` at depth $s$, count $c$ |
| `a: c` under `already seen` | The search skipped configurations isometric to earlier ones. | `Skipped` at depth $a+r$, count $c$ |

For example, `v2_n10k4` starts from an edge, so `1: 98` under `already seen`
corresponds to `3:98` in Table 1. The printed `queue` retains processed
entries. Check the counts against the tables and look for any
`FAILED TO FINISH WITHIN A BLOCK` message, which signals an incomplete run.

## Constant-weight slices

Here $k$ is the weight and $d$ is the Hamming diameter. The sweep covers
even $d$ with $0<d\le 2\min(k,n-k)$. Run both stages in the same working
directory so the second stage can read the first stage's output.

```bash
mkdir -p work/sweep
./build/larman_sweep /path/to/kissat work/sweep
./build/larman_ncolors /path/to/kissat work/sweep
```

1. [larman_sweep.cpp](slices/larman_sweep.cpp) tests 125 triples $(n,k,d)$
   through dimension 11 with $n-1$ colours. The recorded
   [results.tsv](data/results.tsv) contains 93 colourings, one degenerate
   case at $n=2$ and 31 cases for the next stage.
2. [larman_ncolors.cpp](slices/larman_ncolors.cpp) tests those 31 cases with
   $n$ colours. In [results_ncolors.tsv](data/results_ncolors.tsv), 24
   have colourings and seven time out, all at $d=6$. The program also
   tests dimensions 12 and 13 and includes them in the same file.

Both files use `n k d verts edges colors status` as tab-separated columns.
`SAT` means a colouring exists, `UNSAT` means the tested graph admits
no such colouring, and `TIMEOUT` leaves the question open. The trivial
case in the first sweep is marked `DEGENERATE`.

### Reproducing Table 3

[larman_perebor.cpp](slices/larman_perebor.cpp) reads every `TIMEOUT` row
and identifies complementary weights $k$ and $n-k$. To reproduce the four
cases in Table 3 from the supplied data, select dimensions through 11.

```bash
mkdir -p work/table3
awk 'NR == 1 || $1 <= 11' data/results_ncolors.tsv > work/table3/results_ncolors.tsv
./build/larman_perebor /path/to/kissat work/table3
```

The resulting pairs $(n,k)$ at $d=6$ are $(10,4)$, $(10,5)$, $(11,4)$
and $(11,5)$. [larman_cnc.h](slices/larman_cnc.h) coordinates the workers.
[larman_dedup.h](slices/larman_dedup.h) uses the stabiliser of the starting
edge to identify equivalent configurations.

## Reproduction notes

[RESULTS.md](RESULTS.md) preserves the original tables with Russian
captions. On the reference machine the cube runs took about two hours on
one 3 GHz core, the slice sweep about an hour and the four enumerations in
Table 3 about eight minutes.

A solver timeout leaves a branch open. Only a successful colouring closes
it by the colouring test. A slower machine or a different solver version
may therefore increase the size of the search tree and change the counts
and timings.
