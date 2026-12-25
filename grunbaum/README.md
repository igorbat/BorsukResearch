# Grünbaum's covering problem on the Boolean and ternary cubes

[Borsuk Research](../README.md) · [Manuscript (PDF)](main_grunbaum_cubes.pdf) · [LaTeX source](main_grunbaum_cubes.tex) · [Results](RESULTS.md) · [Certificates](certs/)

Igor Batmanov, *Grünbaum's Covering Problem for Subsets of the Boolean and
Ternary Cubes*.

**The weight-three layer and the Hamming ball of radius three have the same
covering number** for open balls from $n=24$ and for closed balls from $n=32$.
For $a=\lfloor n/2\rfloor$ and $b=\lceil n/2\rceil$ the answer is

$$
\left\lceil a(a-1)/4\right\rceil+\left\lceil b(b-1)/4\right\rceil .
$$

The fractional covering number of the layer is $\binom n3/(2n-5)$ in these
ranges. Section 3.4 gives a proof without enumeration for $n\ge91$.

Every subset of $\{0,1\}^n$ with $n\le10$ and of $\{-1,0,1\}^n$ with
$n\le7$ is covered by $n+1$ open balls of its own diameter. Every subset of
$\{0,1\}^{11}$ is covered by 12 closed balls of its own diameter. The set of
all $0/1$-vectors with exactly three ones is not covered by $n+1$ open balls
for any $n\ge13$, nor by $n+1$ closed balls for any $n\ge15$.

| Cube | Balls | $n+1$ suffice, Goldstein 2012 | $n+1$ suffice, here | $n+1$ do not suffice, here |
| --- | --- | --- | --- | --- |
| $\{0,1\}^n$ | open | $n\le7$ | $n\le10$ | $n\ge13$ |
| $\{0,1\}^n$ | closed | $n\le9$ | $n\le11$ | $n\ge15$ |
| $\{-1,0,1\}^n$ | open | $n\le4$ | $n\le7$ | $n\ge13$ |
| $\{-1,0,1\}^n$ | closed | $n\le5$ | $n\le7$ | $n\ge15$ |

The dimensions in between are undecided here, see
[Open cases](RESULTS.md#open-cases). A finite part of an open ball of
diameter $d$ has diameter less than $d$. A cover by $n+1$ open balls
therefore also gives a Borsuk partition into $n+1$ parts.

| Material | Contents |
| --- | --- |
| [Certificates](certs/) | Five archives in Git, plus the parity tree in the full supplement |
| [cubes/](cubes/) | Search programs, verifiers and tests for the two cubes |
| [triples/](triples/) | Certificates and programs for vectors with three ones |
| [Results](RESULTS.md) | Sizes of the trees, the largest roots, covers of the vectors with three ones, open cases |

## Checking the certificates

Run these commands from `grunbaum/`. The short checks use Python 3.10+
and its standard library only.

```sh
python3 -I triples/check_v2.py
python3 -I triples/check_fifteen.py
```

The first command reads both lists of centres from the TeX file, verifies
the rational witnesses and the finite steps of Theorems 1 and 2, and ends
with `ALL TRIPLE CHECKS PASSED`. The two surviving closed profiles are
excluded by hand in Section 4.5. The second command checks the independent
[supplement on fifteen balls](triples/fifteen.md).

The full supplement includes `certs/open_n10_k7.tar.xz`. Run all checks
with Bash, tar, xz, Python, NumPy and a C++17 compiler. The argument sets
the number of worker processes or threads.

```sh
./check_v2.sh 6
```

The final line is `ALL V2 CHECKS PASSED`. In a Git checkout without the
large parity certificate use `./check_v2.sh 6 --without-parity` or
regenerate it as described below. The shorter command explicitly excludes
the Boolean case $n=10$, $k=7$ and ends with `BUNDLED V2 CHECKS PASSED`
and a scope reminder. The original `check.sh` is retained for the tree
checks and earlier layer bounds. Verifier descriptions are in
[verify_tree.py](cubes/verify_tree.py), [verify_tern.py](cubes/verify_tern.py),
[verify_iso.py](cubes/verify_iso.py) and [check_layer.py](triples/check_layer.py).

### Open balls of diameter $\sqrt7$ in dimension 10

This certificate is omitted from Git because its compressed size exceeds 100 MB. The next commands compute it again and check it. They need an
ARM processor. The original computation was done in several sessions and took
about 80 minutes with seven threads on the same computer. The last three
arguments are time limits in seconds for one root.

```sh
./build.sh
cubes/parity_full.sh ../work/open_n10_k7 10 7 5 6 dict/n10_k7_open.txt 7200 3600 7200
tail -1 work/open_n10_k7/full.log
```

The log ends with `PROVED: 11 open balls cover every V in {0,1}^10 of Hamming
diameter 7`. An interrupted run continues with the same command. The check
alone can also be run after building `check_sub`.

```sh
cubes/parity.sh check ../work/open_n10_k7 10 7 5 6 11 7
```

The argument is explained at the top of
[verify_parity.py](cubes/verify_parity.py). The program
[check_sub.cpp](cubes/check_sub.cpp) checks every clause that the solver
learned by unit propagation, so the solver need not be trusted.

### Partial result for the ternary cube in dimension 8

```sh
tar -xJf certs/tern8_closed.tar.xz -C work
python3 cubes/verify_iso.py work/tern8_closed 8 9 closed jobs=7 check=cubes/build/check_tern
```

The verdict is `NOT PROVED`, because 34 of the 3132 roots are open. The other
3098 pass the check, which takes about eight minutes.

## Search

`./build.sh` compiles all programs into `cubes/build/`. It uses `g++`, or the
compiler in `CXX`. The search programs `gbool` and `gtern` use NEON
instructions and need an ARM processor. The verifiers do not. Run the
following examples from `cubes/`.

```sh
mkdir -p ../work
./build/gbool ../work/bool8 8 9 open threads=7 quiet
python3 -I verify_tree.py ../work/bool8 8 9 open
./build/gtern ../work/tern5 5 6 open order=max threads=7 quiet
python3 -I verify_tern.py ../work/tern5 5 6 open
```

The arguments are a directory for the certificate, the dimension, the number
of balls and their kind. The same command continues an interrupted run. The
large trees need isomorph rejection and lists of large sets that lie in one
ball. These lists are in [dict/](cubes/dict/) and were made by
`ball_types.cpp` and `half_types.py`. For example, the largest root in
dimension 9 is computed as follows.

```sh
./build/gbool ../work/bool9 9 10 open k=6 m=6 threads=7 iso=5 full=1 look=4 \
    learn=3000 rpolish=0 rmin=1 pre=300 prepool=8 ring=3000 ext=10 wb=20 \
    effort=0.1 dict=dict/n9_k6_open.txt quiet
```

The certificates in `certs/` were computed by successive versions of these
programs, and the search depends on timing. A new run gives different trees.

## Vectors with three ones

| File | Contents |
| --- | --- |
| [n14_w3_open.json](triples/n14_w3_open.json), [n15_w3_closed.json](triples/n15_w3_closed.json) | Forbidden sets of triples with their distributions |
| [check_v2.py](triples/check_v2.py) | Verify the ten rational covers and both printed lists, then run the template and profile checks |
| [triple_ideals.py](triples/triple_ideals.py) | Check all witnesses on the first 13 or 14 coordinates and reconstruct the templates and their boundary triples |
| [check_open13.py](triples/check_open13.py), [check_closed14.py](triples/check_closed14.py) | Enumerate the vertex profiles from Section 4 |
| [check_fifteen.py](triples/check_fifteen.py) | Two restricted cases of 15 closed balls, with [proof](triples/fifteen.md) |
| [check_layer.py](triples/check_layer.py) | Verifier of these two files |
| [bad_families.py](triples/bad_families.py) | Search for forbidden sets |
| [families.py](triples/families.py), [lcover.cpp](triples/lcover.cpp) | Maximal families of triples in one ball and the local search for covers |
| [covers.json](triples/covers.json), [covers.py](triples/covers.py) | The covers found, with rational centres, and their check |

## Tests

The tests are in [cubes/](cubes/). `test_gmax.py` compares the search with a
complete enumeration in small dimensions. `test_verify_iso.py` and
`naive_tern.py` compare the verifiers with direct implementations of the
definitions, also on damaged certificates. `test_check_sub.py` and
`test_check_tern.py` compare the two C++ checkers with brute force.
`follow.py`, `follow_parity.py` and `assemble_parity.py` carry random sets
through the trees. The enumeration calls
[Kissat](https://github.com/arminbiere/kissat), whose path is given in the
environment variable `KISSAT`.

## Build the PDF

```sh
pdflatex main_grunbaum_cubes.tex
pdflatex main_grunbaum_cubes.tex
```
