# Ternary cube

[Borsuk Research](../README.md) · [Paper on arXiv](https://arxiv.org/abs/2612.29020) · [Results](RESULTS.md) · [Technical details](DETAILS.md) · [Data](data/)

Igor Batmanov, *The Borsuk Problem for Subsets of the Vertices of the
$\{-1,0,1\}$-Cube in Dimensions 7 and 8*.

**Every subset of $\{-1,0,1\}^n$ with at least two vertices admits a
partition into at most $n+1$ parts of strictly smaller diameter for
$n\le 8$.** Goldstein proved the result through dimension 6 in 2012.
This project verifies dimension 6 again and establishes dimensions 7 and 8.

The paper describes the covering construction, the reduction to minimal
counterexamples, the parity restriction, edge types, the exclusion lemma
and the cube-and-conquer enumeration. Each pair $(d,k^2)$ specifies the
minimum number of zero coordinates of a vertex and the squared diameter.

| Material | Contents |
| --- | --- |
| [Sequential enumeration](seq/) | All hard pairs in dimensions 6 and 7 and ten in dimension 8 |
| [Cube-and-conquer](cnc/) | The remaining 20 hard pairs in dimension 8, split into 59 edge-type subproblems |
| [Results](RESULTS.md) | Tables of hard pairs, sequential runs, edge-type subproblems and the first version of the program |
| [Technical details](DETAILS.md) | Parameters, development of the three versions, the colouring oracle, optimisation measurements, the first kernel candidate, invariance under the edge stabiliser and a further reduction |
| [Certificates](certs/) | 235 nine-colourings of whole candidate sets found in the root phase for dimension 8 |
| [Subproblem data](data/results.tsv) | All 286 subproblems of 134 pairs in the final run |
| [Root phase data](data/root.tsv) | All 340 calls in the root phase of that run |

## Checking the certificates

Run all examples from `ternary/`. The [independent checker](verify_certs.py)
uses only the Python standard library.

```bash
python3 -I verify_certs.py certs
```

The expected last line is `checked 235, invalid 0`. The check takes a few
minutes. For each certificate, the script reconstructs the candidate set
from the start vertex, edge type, lens, parity restriction and exclusions.
It checks that the certificate colours exactly that set, uses only colours
$1,\dots,n+1$ and has no monochromatic pair at the diameter. These
certificates cover the cases solved in the root phase. The remaining
51 subproblems required search trees.

## Building the programs

Run `./build.sh` with Bash and a C++17 compiler (`g++` by default, or set
`CXX=clang++`). The 11 executables go to `build/`. For the experiments,
replace `/path/to/kissat` with the path to a compiled
[Kissat](https://github.com/arminbiere/kissat) executable.

### Sequential enumeration

Each source file in [seq/experiments/](seq/experiments/) fixes the
dimension, pairs, time limits and chunk size. Pass the solver path and
an existing working directory to override the machine-specific defaults.

```bash
mkdir -p work/seq
./build/v3_n7_deep /path/to/kissat work/seq
```

| Program | Task |
| --- | --- |
| `v3_n6_local`, `v3_n7_local`, `v3_n8_local` | Try to colour the whole lens of each pair within five seconds. The remaining pairs are called hard. |
| `v3_n6_deep` | Solve the eight hard pairs in dimension 6 (Table 2). |
| `v3_n7_deep`, `v3_n7_deep_dedup`, `v3_n7_deep_2` | Together solve all 20 hard pairs in dimension 7. Table 2 reports the first successful run for each pair. |
| `v3_n8_deep_dedup`, `v3_n8_deep_dedup_2`, `v3_n8_deep_dedup_4` | Together solve the ten pairs in Table 3. The other 20 pairs required cube-and-conquer. |

### Cube-and-conquer

Preview all 134 pairs in dimension 8 without starting the solver.

```bash
./build/hell_driver --dry --pairs cnc/pairs_n8_all.txt --run-dir work/plan
```

To run the enumeration with the final parameters, use the following command.
The 20 hard pairs alone take several days on a laptop. The four largest
trees in Table 4 account for most of that time.

```bash
mkdir -p work/n8
./build/hell_driver --kissat /path/to/kissat --pairs cnc/pairs_n8_all.txt \
    --run-dir work/n8 --cores 7
```

[pairs_n8_all.txt](cnc/pairs_n8_all.txt) lists every pair whose lens
contains an edge at the specified distance. [pairs_n8_hell.txt](cnc/pairs_n8_hell.txt)
selects the 20 pairs of Table 4. Section 5 of [DETAILS.md](DETAILS.md)
describes the defaults.

| Option | Effect |
| --- | --- |
| `--dry` | Print subproblems, candidate sets and exclusions. |
| `--resume` | Continue a stopped run. |
| `--check-types` | Compare edge types with stabiliser orbits computed by brute force. |
| `--ls-ms 0 --no-excl2` | Use the settings of version 2, with Kissat alone and the weaker exclusion rule. |
| `--help` | List all options. |

The driver prints progress and writes `results.tsv`, `root.tsv`, `certs/`
and checkpoints to the run directory. It records any kernel candidates
in `kernels.txt`. A timeout can increase the search tree. Each member of
the covering family still requires a successful colouring.

The [driver](cnc/experiments/hell_driver.cpp) iterates over pairs and
edge types. [cnc101.h](cnc/cnc101.h) implements the root phase, chunking,
tree search, canonical form and worker pool. [core.h](cnc/core.h) defines
the geometry, lenses, edge types and exclusions. [col_ls.h](cnc/col_ls.h)
performs local search, [col_check.h](cnc/col_check.h) checks colourings
from scratch and [sat.cpp](cnc/sat.cpp) encodes the SAT instances and
calls Kissat.

## Certificate format

Each certificate starts with a header like this one.

```text
# 9-colouring certificate (hell_driver v2 root probe)
# n=8 d=0 k2=10 type=(0,2,2) excl=none forbidden=0 parity=1 U=668 edges=32894
# lines: vertex colour; vertex = sum (x_i+1)*3^i, x_i in {-1,0,1}; first lines = base (start, type vertex)
```

Each subsequent line gives a vertex and its colour. The `excl` field
lists earlier types for the pair, `excl2=1` marks the strengthened
exclusion of Lemma 6 and `parity=1` restricts the number of zeros to a
single parity class.

The program puts the zero coordinates of the start vertex first,
$s=(0^d,(-1)^{n-d})$. The paper writes $s_d=((-1)^{n-d},0^d)$. These
conventions differ by a permutation of coordinates and give the same
edge type $(z_1,a_0,a_1)$.

## Raw data

The final run began with version 2 and continued with version 3. It
included pairs with odd $k^2$ and pairs outside the hard cases as a
cross-check.

### [Subproblems](data/results.tsv)

Each row contains the following columns followed by `key=value` fields.

```text
n d k2 z1 a0 a1 verdict lens chunk stab nodes pruned dedup_skipped sat_calls anomalies seconds
```

- `lens` counts candidates excluding the mandatory vertices $s$ and $t$.
  `chunk` and `stab` give the chunk size $c$ and stabiliser order $|G_0|$.
  `nodes`, `pruned` and `dedup_skipped` record search tree counts.
- `excl` lists earlier types and `forbidden` counts candidates removed
  by exclusion. `excl2=1` marks the 30 cases closed by version 3.
- `root_cert` gives the certificate path and `round` the root phase
  round in which the colouring was found.

All 286 verdicts are `colorable`. The 235 cases solved in the root phase
have `chunk=0` and a `root_cert` field. The kernel candidate count
(`anomalies`) is zero throughout.

### [Root phase](data/root.tsv)

Each row describes one solver call. The 340 calls returned 235 `SAT`,
22 `UNSAT` and 83 `UNKNOWN` verdicts.

```text
n d k2 z1 a0 a1 round tl seed verdict seconds U edges
```

Here `tl` is the time limit in seconds, `U` counts vertices including
$s$ and $t$, and `edges` counts pairs at the diameter.
