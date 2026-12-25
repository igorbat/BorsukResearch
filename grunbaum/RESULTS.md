# Results for Grünbaum's problem on the two cubes

[Overview](README.md) · [Manuscript (PDF)](main_grunbaum_cubes.pdf) · [Certificates](certs/)

A *root* fixes the squared diameter $k$ of a maximal set, the least squared
eccentricity $m$ of its points and, for the ternary cube, the number $z$ of
zeros of the chosen point. Every subset of the cube reduces to one of the
roots. For each root there is a finite tree of covers. The node counts below
are those of the verifiers.

## Trees of covers

All balls have the diameter of the set, and their number is $n+1$.

| Boolean cube, $n$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Roots | 1 | 3 | 5 | 8 | 11 | 15 | 19 | 24 | 29 | 35 | 41 |
| Nodes, open balls | 1 | 3 | 5 | 9 | 12 | 17 | 26 | 59 | 111247 | 17512 for $k\ne7$, see below for $k=7$ | not proved |
| Nodes, closed balls | 1 | 3 | 5 | 8 | 11 | 16 | 25 | 39 | 85 | 588 | 371453 |

| Ternary cube, $n$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Roots | 10 | 54 | 172 | 400 | 774 | 1330 | 2104 |
| Empty roots without a file, not counted as nodes | 5 | 22 | 48 | 98 | 181 | 306 | 482 |
| Nodes, open balls | 6 | 37 | 140 | 358 | 745 | 1611 | 272175 |
| Nodes, closed balls | 5 | 34 | 131 | 326 | 675 | 1419 | follows from open balls |

## Largest trees

The numbers are records in the certificate files. A node that the rules close
without a cover has no record, so the sums are slightly smaller than the
numbers of nodes above. Boolean roots with at most one record in every column
are omitted.

| $(k,m)$ | Open, $n=9$ | Open, $n=10$ | Closed, $n=9$ | Closed, $n=10$ | Closed, $n=11$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| (2,2) | 2 | 2 | 2 | 2 | 2 |
| (3,3) | 2 | 2 | 2 | 2 | 2 |
| (4,3) | 2 | 3 | 4 | 3 | 3 |
| (4,4) | 15 | 6 | 15 | 12 | 9 |
| (5,3) | 1 | 2 | 1 | 2 | 2 |
| (5,4) | 13 | 9 | 4 | 6 | 8 |
| (5,5) | 33 | 15 | 18 | 26 | 14 |
| (6,4) | 1 | 22 | 1 | 71 | 111 |
| (6,5) | 10831 | 1960 | 9 | 35 | 528 |
| (6,6) | 99707 | 14690 | 7 | 312 | 391 |
| (7,5) | 1 | see below | 1 | 2 | 50 |
| (7,6) | 1 | see below | 1 | 24 | 2109 |
| (7,7) | 1 | see below | 1 | 42 | 358326 |

For the ternary cube with $n=7$ and open balls, two roots contain 87% of the
records.

| $(k,m,z)$ | Records |
| --- | ---: |
| (14,5,7) | 168824 |
| (15,6,7) | 65260 |
| (12,5,7) | 8925 |
| (13,5,7) | 8572 |
| (12,6,7) | 3658 |
| (15,7,7) | 3126 |
| (13,6,7) | 1672 |
| (14,7,7) | 1447 |
| (14,6,7) | 1175 |

## Open balls of diameter $\sqrt7$ in dimension 10

All sets of this diameter are treated at once by splitting them into points
of even and of odd weight. The statements (B), (J), (A) and (W) are defined
in Section 7 of the paper.

| Tree | Nodes | Depth | Subtrees closed by one propositional contradiction |
| --- | ---: | ---: | ---: |
| (B), least eccentricity 2 | 1 | 0 | 0 |
| (B), least eccentricity 4 | 100 | 5 | 60 |
| (B), least eccentricity 6 | 5934 | 11 | 5257 |
| (A), partner of weight 1 | 4639 | 8 | 4403 |
| (A), partner of weight 3 | 5099 | 7 | 4770 |
| (A), partner of weight 5 | 1483 | 6 | 1294 |
| (A), partner of weight 7 | 2 | 1 | 0 |
| (A), no partner | 3 | 1 | 0 |

The trees for (B) use 25 types of special sets. Their sizes are 26, 28, 29,
30 (five times), 31 (five times), 32 (four times), 33 (twice), 36, 40
(twice), 43, 46 and 61. Statement (J) splits into 118 problems, and (W) is
one problem. The trees for (A) leave five exceptional sets with 32 points,
and there are $5\cdot31=155$ covers by six balls of these sets without one
point.

## Vectors with exactly three ones

For $T_n$ (weight three) and $D_n$ (weights zero to three), Theorem 1 gives
the same optimum $\lceil a(a-1)/4\rceil+\lceil b(b-1)/4\rceil$ for open
balls at $n\ge24$ and closed balls at $n\ge32$, with $a=\lfloor n/2\rfloor$
and $b=\lceil n/2\rceil$. The one-ball computation uses just the two
rational witness files below. Their generators and support all fit in the
first 13 or 14 coordinates, respectively.

| Case | Witnesses | Ideals | Maximal | Profiles | Excluded by pairs | By incoming edges | By hand |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Open, $n=13$ | 41 | 228 | 19 | 18,888 | 18,883 | 5 | 0 |
| Closed, $n=14$ | 44 | 362 | 17 | 5,493 | 5,491 | 0 | 2 |

Consequently $15\le g(T_{13})\le16$ and $15\le\bar g(T_{14})\le16$.
For the upper bounds the printed lists in Section 4.6 have maximum squared
distances $10/7$ and $3/2$. The independent [supplement](triples/fifteen.md)
excludes two compositions of 15 closed balls in dimension 14.

At least 16 open balls are needed for $n=14$ and at least 17 closed balls for
$n=15$. The certificates are
[n14_w3_open.json](triples/n14_w3_open.json) and
[n15_w3_closed.json](triples/n15_w3_closed.json).

The next table shows what the local search `lcover` found. The covers are in
[covers.json](triples/covers.json) with exact rational centres. The numbers of
uncovered vectors describe the best attempt with one ball fewer. They are not
lower bounds.

| $n$ | $n+1$ | Open balls in the cover | One ball fewer leaves | Closed balls in the cover | One ball fewer leaves |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 12 | 10 | 2 | 7 | 5 |
| 12 | 13 | 13 | 2 | 10 | 2 |
| 13 | 14 | 16 | 4 | 13 | 2 |
| 14 | 15 | 20 | 3 | 16 | 5 |
| 15 | 16 | 24 | 2 | 20 | 4 |

The printed lists and the local search file give different centres for the same two bounds of 16.

## Open cases

| Cube | Balls | It is undecided here whether $n+1$ balls suffice |
| --- | --- | --- |
| Boolean | open | $n=11,12$ |
| Boolean | closed | $n=12,13,14$ |
| Ternary | open | $8\le n\le12$ |
| Ternary | closed | $8\le n\le14$ |

For the ternary cube with $n=8$ and nine closed balls, 3098 of the 3132 roots
are closed and verified. This is not a theorem about dimension 8. The
following 34 roots are open.

| $k$ | $(m,z)$ |
| ---: | --- |
| 10 | (4,8) |
| 11 | (5,8), (6,8) |
| 12 | (5,7), (5,8), (6,7), (6,8), (7,8) |
| 13 | (5,8), (6,7), (6,8), (7,8) |
| 14 | (5,8), (6,7), (6,8), (7,7), (7,8), (8,8) |
| 15 | (6,7), (6,8), (7,7), (7,8), (8,8) |
| 16 | (6,8), (7,8), (8,8) |
| 17 | (6,8), (7,8), (8,8) |
| 18 | (6,8), (7,8), (8,8) |
| 19 | (7,8), (8,8) |
