# Borsuk problem for subsets of the ternary cube $\{-1,0,1\}^n$

Companion material to the paper *The Borsuk Problem for Subsets of the Vertices of the
$\{-1,0,1\}$-Cube in Dimensions 7 and 8* (I. Batmanov, V. Voronov):

* **every subset $V \subset \{-1,0,1\}^n$, $|V| \ge 2$, with $n \le 8$ can be partitioned
  into $n+1$ parts of smaller diameter** (for $n \le 6$ this was shown by Goldstein, 2012;
  $n = 6$ is verified again, $n = 7$ and $n = 8$ are new).

The paper contains the mathematical part of the construction (lenses, minimal
counterexamples, the parity class, edge types, the exclusion lemma, the cube-and-conquer
enumeration with a canonical form) and a summary of the results by pair. Here are the
programs that produced the results and everything that was moved out of the paper.

| file | content |
|---|---|
| `seq/` | sequential enumeration (the method of the Boolean cube): all hard pairs of $n = 6, 7$ and ten of $n = 8$ |
| `cnc/` | cube-and-conquer driver for the remaining 20 pairs of $n = 8$ (59 edge-type subproblems) |
| [RESULTS.md](RESULTS.md) | all tables: the hard pairs of $n = 8$, the sequential runs for $n = 6, 7$ and for ten pairs of $n = 8$, all 59 edge-type subproblems of $n = 8$, the first version of the program |
| [DETAILS.md](DETAILS.md) | technical details: parameters, the three versions of the program and the chronology of the $n = 8$ computation, the colouring oracle, measurements of the optimisations, the kernel candidate of the first version, why the exclusion must be invariant under the stabiliser of the starting edge, a further reduction not used in the computation |
| `certs/` | the 235 certificates of the root phase for $n = 8$: 9-colourings of whole candidate sets, one file per subproblem |
| `verify_certs.py` | independent check of the certificates (standard library only) |
| `data/results.tsv` | verdict of every subproblem of the final $n = 8$ run (286 subproblems of 134 pairs) |
| `data/root.tsv` | every call of the root phase of that run (round, time limit, seed, answer, time, size) |

## Programs

Build everything from the repository root with `./build.sh` (a C++17 compiler is
enough); the binaries go to `build/`. The solver
[kissat](https://github.com/arminbiere/kissat) is called as an external binary.

**Sequential enumeration** (`seq/`). As for the Boolean cube, the scientific parameters
of every program (dimension, list of pairs, time limits, portion size) are fixed in its
source. Each program takes `[path to kissat] [work dir]`; the work dir must exist, and
without arguments the author's paths are used.

| program | what it does |
|---|---|
| `v3_n6_local`, `v3_n7_local`, `v3_n8_local` | colours the whole lens of every pair $(d, k^2)$ with a limit of 5 s; the pairs that fail are the hard pairs |
| `v3_n6_deep` | the 8 hard pairs of $n = 6$ (Table 2) |
| `v3_n7_deep`, `v3_n7_deep_dedup`, `v3_n7_deep_2` | runs on the hard pairs of $n = 7$; together they close all 20 (Table 2 takes each pair from the first run that closed it) |
| `v3_n8_deep_dedup`, `v3_n8_deep_dedup_2`, `v3_n8_deep_dedup_4` | runs on the hard pairs of $n = 8$; together they close the ten pairs of Table 3, the other 20 did not finish and are treated by `cnc/` |

```bash
mkdir -p work
./build/v3_n7_deep /path/to/kissat work
```

**Cube-and-conquer** (`cnc/`): `cnc101.h` (the enumeration: root phase, chunk, nodes,
canonical form, pool of worker processes), `core.h` (geometry, edge types, lenses,
exclusion of earlier types), `col_ls.h` (local search), `col_check.h` (check of a
colouring from scratch), `sat.*` (CNF encoding and calls of kissat),
`experiments/hell_driver.cpp` (the driver over pairs and edge types). The final run:

```bash
mkdir -p work/n8
./build/hell_driver --kissat /path/to/kissat --pairs ternary/cnc/pairs_n8_all.txt \
    --run-dir work/n8 --cores 7
```

`pairs_n8_all.txt` lists all 134 pairs of $n = 8$ whose lens has a pair at the given
distance, `pairs_n8_hell.txt` only the 20 pairs of Table 4. The defaults of the options
are the parameters of the final run (DETAILS.md, Section 5); `--ls-ms 0 --no-excl2` gives
version 2 of the program (kissat only, the weak exclusion). Further options:
`--check-types` compares the list of edge types with the orbits of the stabiliser computed
by brute force, `--dry` prints the plan (subproblems, candidate sets, exclusions) without
solving anything, `--resume` continues a stopped run, `--help` lists the rest. The run
directory receives `results.tsv` and `root.tsv` (format below), `certs/`, checkpoints,
and kernel candidates, if any, in `kernels.txt`; the progress goes to stdout. The 20
pairs take several days on a laptop, most of it in the four large trees of Table 4.

As for the Boolean cube, a solver timeout counts as "not coloured". On a slower machine
this can only make the trees larger; it cannot produce a false proof, since every
element of the covering system needs a colouring that was actually found.

## Checking the certificates

```bash
python3 -I verify_certs.py certs
```

For each certificate the script rebuilds the candidate set of the subproblem from the
definitions (start vertex, edge type, lens, parity restriction, exclusion of earlier
types), without the code of the program, and checks that the certificate colours exactly
this set, uses colours $1, \dots, n+1$ and has no monochromatic pair at the diameter.
Expected last line: `checked 235, invalid 0`. It takes a few minutes.

A certificate file starts with comment lines, e.g.

```
# 9-colouring certificate (hell_driver v2 root probe)
# n=8 d=0 k2=10 type=(0,2,2) excl=none forbidden=0 parity=1 U=668 edges=32894
# lines: vertex colour; vertex = sum (x_i+1)*3^i, x_i in {-1,0,1}; first lines = base (start, type vertex)
```

followed by lines `vertex colour`. `excl` lists the earlier types of the pair, `excl2=1`
marks the strengthened exclusion (Lemma 6 of the paper), `parity=1` the restriction to
one parity class of the number of zeros.

**Coordinates.** The program puts the zero coordinates of the start vertex first,
$s = (0^d, (-1)^{n-d})$, while the paper writes $s_d = ((-1)^{n-d}, 0^d)$; the two
differ by a permutation of the coordinates. The edge type $(z_1, a_0, a_1)$ is the same.

## Raw data

`data/results.tsv`: one line per subproblem,
`n d k2 z1 a0 a1 verdict lens chunk stab nodes pruned dedup_skipped sat_calls anomalies seconds`
followed by `key=value` fields. `lens` is the size of the candidate set (without $s$ and
$t$), `chunk`, `stab`, `nodes`, `pruned`, `dedup_skipped` are $c$, $|G_0|$ and the counts of
the search tree, `excl` lists the earlier types, `forbidden` is the number of candidates
removed by the exclusion, `root_cert` names the certificate and `round` the round of the
root phase in which it was found, and `excl2=1` marks the 30 subproblems closed by the
third version of the program. The verdict is `colorable` for all 286 subproblems; the 235
with `chunk = 0` and a `root_cert` were closed in the root phase, the others by a tree.
`anomalies` (kernel candidates) is 0 everywhere.

`data/root.tsv`: one line per call of the root phase (340 calls: 235 `SAT`, 22 `UNSAT`,
83 `UNKNOWN`), `n d k2 z1 a0 a1 round tl seed verdict seconds U edges` (`tl` — time limit
in seconds, `U` — number of vertices including $s$ and $t$, `edges` — number of pairs at
the diameter).

These two files are the final run (the second version of the program continued by the
third, see DETAILS.md); the subproblems with odd $k^2$ and the pairs that are not hard
were included as a cross-check.
