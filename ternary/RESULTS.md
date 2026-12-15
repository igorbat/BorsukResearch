# Ternary cube $\{-1,0,1\}^n$: the complete tables

The tables behind the summary given in the paper. Notation as in the paper: a *pair*
$(d, k^2)$ consists of the number $d$ of zero coordinates of a most corner-like vertex and
the squared diameter $k^2$; $L = L_{d,k^2}$ is the lens of the start vertex $s_d$
(including $s_d$); $\tau = (z_1, a_0, a_1)$ is an edge type; $\Lambda_0$ is the edge lens
without the two mandatory vertices $s$ and $t_\tau$. Counts are given in the format
`depth:count`, as in the tables of the Boolean cube ([RESULTS.md](../RESULTS.md) at the
top of the repository); the depth is the number of mandatory vertices including $s_d$.
All times are wall-clock times on a laptop with an Apple M4 Pro processor.

## Table 1. Hard pairs for n = 8

The 30 pairs whose lens $L$ is not 9-coloured by a single solver call with a limit of
5 s (41 of the 71 pairs with even $k^2$ and at least one edge are). "direct": closed by
the sequential enumeration (Table 3); "edge types (m)": split into $m$ edge-type
subproblems (Table 4).

| Pair (d, k²) | \|L\| | Method |
|---|---|---|
| (0,6) | 479 | direct |
| (0,8) | 1 076 | direct |
| (0,10) | 1 888 | direct |
| (0,12) | 2 932 | edge types (2) |
| (0,14) | 3 968 | edge types (2) |
| (0,16) | 4 878 | edge types (2) |
| (0,18) | 5 634 | edge types (1) |
| (1,4) | 232 | direct |
| (1,6) | 603 | direct |
| (1,8) | 1 376 | edge types (4) |
| (1,10) | 2 244 | edge types (4) |
| (1,12) | 3 448 | edge types (3) |
| (1,14) | 4 351 | edge types (3) |
| (1,16) | 5 261 | edge types (3) |
| (1,18) | 5 751 | edge types (2) |
| (2,4) | 287 | direct |
| (2,8) | 1 585 | edge types (5) |
| (2,10) | 2 485 | edge types (4) |
| (2,12) | 3 564 | edge types (4) |
| (2,14) | 4 284 | edge types (3) |
| (2,16) | 4 879 | edge types (3) |
| (3,4) | 306 | direct |
| (3,8) | 1 528 | direct |
| (3,12) | 2 918 | edge types (3) |
| (3,14) | 3 268 | edge types (3) |
| (4,4) | 276 | direct |
| (4,8) | 1 126 | edge types (4) |
| (4,12) | 1 660 | edge types (2) |
| (5,4) | 201 | direct |
| (5,8) | 543 | edge types (2) |

## Table 2. Sequential enumeration, n = 6 and n = 7

The 8 hard pairs of $n = 6$ and the 20 of $n = 7$, closed by the enumeration of the
Boolean paper with the single mandatory vertex $s_d$. `c` — size of the first portion of
vertices (the branching set); `|Stab(s_d)|` — order of the group used by the symmetry
cache ("—": cache off); TLeaves — terminal leaves (Attempt 2 succeeded); Pruned — nodes
pruned by Attempt 1; Skipped — configurations skipped by the symmetry cache. The counts
include all stages. In no run did an uncoloured configuration remain.

| n | Pair | \|L\| | c | \|Stab(s_d)\| | TLeaves | Pruned | Skipped |
|---|---|---|---|---|---|---|---|
| 6 | (0,8) | 265 | 13 | — | 1:1, 2:2 | 2:11, 3:8 | 0 |
| 6 | (1,4) | 86 | 31 | — | 1:1, 2:1 | 2:30 | 0 |
| 6 | (1,8) | 324 | 76 | — | 1:1, 2:1 | 2:75 | 0 |
| 6 | (2,4) | 100 | 23 | — | 1:1, 2:1 | 2:22 | 0 |
| 6 | (2,6) | 196 | 36 | — | 1:1, 2:1 | 2:35 | 0 |
| 6 | (2,8) | 318 | 74 | — | 1:1, 2:1 | 2:73 | 0 |
| 6 | (3,4) | 89 | 34 | — | 1:1, 2:1 | 2:33 | 0 |
| 6 | (3,8) | 211 | 6 | — | 1:1, 2:1 | 2:5 | 0 |
| 7 | (0,4) | 106 | 6 | — | 1:1, 2:1 | 2:5 | 0 |
| 7 | (0,6) | 281 | 47 | — | 0 | 1:1 | 0 |
| 7 | (0,8) | 548 | 26 | — | 1:1, 2:6 | 2:20, 3:52 | 0 |
| 7 | (0,10) | 912 | 239 | — | 2:80, 3:59, 4:2 | 1:1, 2:159, 3:5423, 4:500 | 0 |
| 7 | (0,12) | 1 262 | 253 | — | 1:1, 2:52, 3:52, 4:6 | 2:201, 3:3296, 4:468 | 0 |
| 7 | (0,16) | 1 843 | 9 | — | 1:1, 2:1 | 2:8 | 0 |
| 7 | (1,4) | 145 | 70 | — | 1:1, 2:1 | 2:69 | 0 |
| 7 | (1,8) | 691 | 282 | — | 1:1, 2:79, 3:74, 4:5 | 2:203, 3:3582, 4:1025 | 0 |
| 7 | (1,10) | 1 039 | 288 | — | 1:1, 2:65, 3:34, 4:1 | 2:223, 3:6770, 4:260 | 0 |
| 7 | (1,12) | 1 434 | 402 | 1 440 | 2:5, 3:17, 4:3 | 1:1, 2:1, 3:109, 4:479, 5:29 | 1:396, 2:827, 3:942, 4:85 |
| 7 | (2,4) | 176 | 92 | 960 | 1:1, 2:2 | 2:7, 3:11 | 1:166, 2:26 |
| 7 | (2,6) | 391 | 47 | 960 | 0 | 1:1 | 0 |
| 7 | (2,8) | 750 | 365 | 960 | 1:1, 2:4, 3:5 | 2:2, 3:115, 4:183 | 1:359, 2:397, 3:321 |
| 7 | (2,10) | 1 050 | 265 | 960 | 1:1, 2:2, 3:2 | 2:6, 3:60, 4:140 | 1:522, 2:195, 3:40 |
| 7 | (2,12) | 1 350 | 291 | 960 | 1:1, 2:3, 3:39, 4:189, 5:105, 6:18, 7:1 | 2:1, 3:52, 4:2221, 5:15745, 6:6400, 7:1167 | 1:287, 2:407, 3:2477, 4:4117, 5:765, 6:162 |
| 7 | (2,14) | 1 500 | 105 | 960 | 1:1 | 2:3 | 1:102 |
| 7 | (3,4) | 176 | 78 | 1 152 | 1:1, 2:1, 3:1 | 2:2, 3:6, 4:7 | 1:75, 2:24, 3:13 |
| 7 | (3,8) | 628 | 225 | 1 152 | 1:1, 2:2, 3:30, 4:86, 5:36, 6:1 | 2:2, 3:18, 4:591, 5:2984, 6:1140, 7:27 | 1:221, 2:141, 3:1339, 4:2186, 5:598, 6:35 |
| 7 | (4,4) | 139 | 64 | 2 304 | 1:1, 2:1 | 3:5 | 1:63, 2:27 |
| 7 | (4,8) | 351 | 50 | 2 304 | 1:1, 3:2, 4:1 | 2:1, 3:4, 4:5, 5:2 | 1:49, 2:59, 3:21, 4:9 |

## Table 3. Sequential enumeration, the ten direct pairs of n = 8

Notation as in Table 2. † — time limit 1 s, margin 50; the symmetry cache additionally
uses the isometries that map the configuration to a configuration containing $s_d$.

| Pair | \|L\| | c | \|Stab(s_d)\| | TLeaves | Pruned | Skipped |
|---|---|---|---|---|---|---|
| (0,6) | 479 | 125 | 40 320 | 1:1 | 2:2 | 1:123 |
| (0,8) | 1 076 | 542 | 40 320 | 1:1, 2:2, 3:2, 6:1, 7:1 | 2:10, 3:15, 4:42, 5:87, 6:134, 7:98, 8:40 | 1:1063, 2:374, 3:274, 4:385, 5:276, 6:269, 7:57 |
| (0,10) | 1 888 | 936 | 40 320 | 1:1, 2:6, 3:15, 4:4 | 2:1, 3:131, 4:708, 5:114 | 1:929, 2:1613, 3:2045, 4:282 |
| (1,4) | 232 | 113 | 10 080 | 1:1, 2:1 | 2:2, 3:2 | 1:110, 2:40 |
| (1,6) | 603 | 278 | 10 080 | 1:1 | 2:5 | 1:273 |
| (2,4) | 287 | 148 | 5 760 | 1:1, 2:3 | 2:6, 3:14 | 1:277, 2:89 |
| (3,4) | 306 | 157 | 5 760 | 1:1, 2:2, 3:3, 4:1 | 2:7, 3:21, 4:31, 5:12 | 1:296, 2:108, 3:90, 4:40 |
| (3,8) | 1 528 | 768 | 5 760 | 1:1, 2:1, 3:68, 4:296, 5:272, 6:99, 7:22, 8:5 | 2:21, 3:148, 4:3491, 5:20715, 6:19497, 7:6432, 8:1009 | 1:1505, 2:1375, 3:9627, 4:16613, 5:9787, 6:1764, 7:613 |
| (4,4)† | 276 | 187 | 9 216 | 1:1, 2:1, 3:3, 4:1 | 2:1, 3:6, 4:21, 5:9 | 1:185, 2:56, 3:83, 4:13 |
| (5,4)† | 201 | 149 | 23 040 | 1:1, 2:1, 3:3 | 2:1, 3:5, 4:21 | 1:147, 2:56, 3:92 |

## Table 4. Edge-type subproblems of the remaining 20 pairs of n = 8

All 59 subproblems; pairs in the order of processing, the types of a pair ordered by the
size of the edge lens.

* `|Λ₀|` — candidate set before the exclusion of earlier types;
* Excl. — candidates removed by the exclusion of earlier types in the version that closed
  the subproblem ($|F_j|$ in version 2, $|\Lambda_0 \setminus \Lambda_j|$ in version 3);
* Root call — answer of the root phase with the solver time: SAT — a certificate was found
  (`certs/`), UNSAT — the whole candidate set is not 9-colourable, unknown — no answer
  within 300 + 1800 s; † — answer of the second round; for the subproblems whose candidate
  set was reduced by version 3, the answer for the reduced set;
* `c`, `|G₀|`, Nodes, Pruned, Skipped, Time — for the subproblems passed to the tree
  search: the chunk size, the order of the setwise stabiliser of $\{s, t_\tau\}$, the nodes
  created, the nodes pruned by Attempt 1, the children skipped by the canonical form test
  and the time including the binary search for the chunk;
* Ver. — the version of the program that closed the subproblem ([DETAILS.md](DETAILS.md));
* Verdict — "certificate": closed in the root phase; "colourable": closed by the tree.

All 59 subproblems are closed, with no kernel candidate: 23 by certificates, 36 by trees.

| Pair | τ | \|Λ₀\| | Excl. | Root call | c | \|G₀\| | Nodes | Pruned | Skipped | Time | Ver. | Verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| (1,8) | (0,0,2) | 373 | 0 | UNSAT 303 s† | 225 | 960 | 52 | 49 | 425 | 2 m 21 s | 2 | colourable |
| (1,8) | (1,3,1) | 477 | 9 | UNSAT 136 s | 219 | 36 | 91 | 89 | 209 | 4 m 23 s | 2 | colourable |
| (1,8) | (0,4,1) | 614 | 212 | SAT 1 s | — | — | — | — | — | — | 2 | certificate |
| (1,8) | (1,7,0) | 743 | 406 | SAT 6 s | — | — | — | — | — | — | 2 | certificate |
| (2,8) | (2,2,1) | 478 | 0 | UNSAT 3 s | 236 | 48 | 497 | 483 | 936 | 4 m 38 s | 2 | colourable |
| (2,8) | (0,0,2) | 496 | 96 | UNSAT 236 s | 390 | 768 | 143 | 137 | 948 | 5 m 31 s | 2 | colourable |
| (2,8) | (1,3,1) | 629 | 124 | UNSAT 397 s† | 415 | 24 | 5 578 | 5 491 | 4 706 | 12 m 33 s | 2 | colourable |
| (2,8) | (0,4,1) | 822 | 387 | unknown | 583 | 192 | 79 | 76 | 317 | 8 m 12 s | 2 | colourable |
| (2,8) | (2,6,0) | 831 | 465 | unknown | 375 | 1 440 | 2 | 1 | 59 | 3 m 11 s | 2 | colourable |
| (1,10) | (1,1,2) | 676 | 0 | SAT 6 s | — | — | — | — | — | — | 2 | certificate |
| (1,10) | (0,2,2) | 850 | 90 | SAT 1 s | — | — | — | — | — | — | 2 | certificate |
| (1,10) | (1,5,1) | 1 064 | 300 | SAT 368 s† | — | — | — | — | — | — | 2 | certificate |
| (1,10) | (0,6,1) | 1 303 | 504 | SAT 4 s | — | — | — | — | — | — | 2 | certificate |
| (2,10) | (1,1,2) | 828 | 0 | SAT 22 s | — | — | — | — | — | — | 2 | certificate |
| (2,10) | (0,2,2) | 1 068 | 136 | SAT 3 s | — | — | — | — | — | — | 2 | certificate |
| (2,10) | (2,4,1) | 1 073 | 218 | SAT 3 s | — | — | — | — | — | — | 2 | certificate |
| (2,10) | (1,5,1) | 1 332 | 420 | SAT 68 s | — | — | — | — | — | — | 2 | certificate |
| (0,18) | (0,2,4) | 2 805 | 0 | SAT 172 s | — | — | — | — | — | — | 2 | certificate |
| (1,18) | (1,1,4) | 2 842 | 0 | SAT 121 s | — | — | — | — | — | — | 2 | certificate |
| (1,18) | (0,2,4) | 3 007 | 210 | SAT 278 s | — | — | — | — | — | — | 2 | certificate |
| (0,14) | (0,2,3) | 1 739 | 0 | SAT 135 s† | — | — | — | — | — | — | 2 | certificate |
| (0,14) | (0,6,2) | 2 150 | 560 | SAT 14 s | — | — | — | — | — | — | 2 | certificate |
| (2,14) | (1,1,3) | 1 986 | 0 | SAT 485 s† | — | — | — | — | — | — | 2 | certificate |
| (2,14) | (0,2,3) | 2 309 | 228 | SAT 995 s† | — | — | — | — | — | — | 2 | certificate |
| (2,14) | (2,4,2) | 2 317 | 292 | SAT 263 s† | — | — | — | — | — | — | 2 | certificate |
| (2,16) | (0,0,4) | 2 571 | 0 | unknown | 734 | 768 | 101 046 543 | 100 739 928 | 26 696 843 | 38 h 49 m | 3 | colourable |
| (2,16) | (2,2,3) | 2 571 | 30 | unknown | 726 | 48 | 87 939 294 | 87 679 105 | 5 082 184 | 17 h 37 m | 3 | colourable |
| (2,16) | (1,3,3) | 2 773 | 255 | unknown | 844 | 72 | 4 538 | 4 498 | 10 568 | 6 m 23 s | 3 | colourable |
| (0,16) | (0,0,4) | 1 964 | 0 | UNSAT 231 s | 244 | 1 152 | 85 | 81 | 540 | 7 m 37 s | 3 | colourable |
| (0,16) | (0,4,3) | 2 461 | 66 | unknown | 619 | 144 | 327 610 | 325 963 | 190 383 | 14 m 17 s | 3 | colourable |
| (1,14) | (1,1,3) | 1 768 | 0 | unknown | 518 | 72 | 3 389 | 3 362 | 3 191 | 6 m 59 s | 3 | colourable |
| (1,14) | (0,2,3) | 2 058 | 200 | SAT 232 s† | — | — | — | — | — | — | 2 | certificate |
| (1,14) | (1,5,2) | 2 320 | 470 | unknown | 1 047 | 240 | 32 | 31 | 546 | 7 m 24 s | 3 | colourable |
| (1,16) | (0,0,4) | 2 314 | 0 | unknown | 360 | 576 | 236 | 229 | 1 265 | 6 m 39 s | 3 | colourable |
| (1,16) | (1,3,3) | 2 614 | 34 | unknown | 576 | 36 | 12 791 | 12 675 | 13 926 | 7 m 09 s | 3 | colourable |
| (1,16) | (0,4,3) | 2 745 | 315 | unknown | 560 | 288 | 785 | 775 | 2 330 | 5 m 33 s | 3 | colourable |
| (0,12) | (0,0,3) | 944 | 0 | SAT 605 s† | — | — | — | — | — | — | 2 | certificate |
| (0,12) | (0,4,2) | 1 394 | 38 | unknown | 470 | 96 | 12 094 | 11 963 | 9 793 | 5 m 44 s | 3 | colourable |
| (1,12) | (0,0,3) | 1 212 | 0 | unknown | 540 | 576 | 20 383 | 20 204 | 21 042 | 7 m 55 s | 3 | colourable |
| (1,12) | (1,3,2) | 1 490 | 24 | unknown | 670 | 24 | 1 398 685 | 1 389 954 | 355 382 | 25 m 44 s | 3 | colourable |
| (1,12) | (0,4,2) | 1 744 | 441 | unknown | 316 | 96 | 19 | 18 | 221 | 5 m 01 s | 3 | colourable |
| (2,12) | (2,2,2) | 1 493 | 0 | UNSAT 1 374 s† | 694 | 32 | 1 861 012 | 1 850 630 | 397 254 | 28 m 11 s | 3 | colourable |
| (2,12) | (0,0,3) | 1 515 | 360 | unknown | 666 | 576 | 116 | 112 | 642 | 3 h 02 m | 3 | colourable |
| (2,12) | (1,3,2) | 1 819 | 305 | unknown | 874 | 24 | 18 136 | 17 944 | 11 397 | 6 m 55 s | 3 | colourable |
| (2,12) | (0,4,2) | 2 102 | 620 | unknown | 860 | 384 | 105 | 102 | 766 | 9 m 32 s | 3 | colourable |
| (3,12) | (2,2,2) | 1 557 | 0 | unknown | 734 | 32 | 225 609 543 | 224 683 404 | 8 519 969 | 33 h 48 m | 3 | colourable |
| (3,12) | (0,0,3) | 1 566 | 504 | unknown | 724 | 1 152 | 7 | 6 | 358 | 5 m 29 s | 3 | colourable |
| (3,12) | (1,3,2) | 1 848 | 370 | unknown | 1 064 | 96 | 4 921 | 4 877 | 9 408 | 6 m 17 s | 3 | colourable |
| (3,14) | (1,1,3) | 1 942 | 0 | unknown | 654 | 96 | 226 375 007 | 225 530 598 | 14 928 277 | 30 h 59 m | 3 | colourable |
| (3,14) | (3,3,2) | 1 942 | 240 | unknown | 530 | 144 | 116 | 113 | 912 | 9 m 17 s | 3 | colourable |
| (3,14) | (0,2,3) | 2 098 | 200 | unknown | 910 | 576 | 390 | 384 | 3 127 | 9 m 09 s | 3 | colourable |
| (4,8) | (2,2,1) | 556 | 0 | UNSAT 93 s | 396 | 64 | 67 412 | 66 495 | 37 393 | 5 m 17 s | 3 | colourable |
| (4,8) | (0,0,2) | 564 | 288 | unknown | 404 | 3 072 | 5 | 4 | 112 | 5 m 09 s | 3 | colourable |
| (4,8) | (4,4,0) | 573 | 300 | SAT 4 s | — | — | — | — | — | — | 3 | certificate |
| (4,8) | (1,3,1) | 763 | 292 | unknown | 552 | 288 | 16 | 15 | 245 | 5 m 59 s | 3 | colourable |
| (4,12) | (0,0,3) | 1 165 | 0 | SAT 16 s | — | — | — | — | — | — | 2 | certificate |
| (4,12) | (2,2,2) | 1 165 | 4 | SAT 15 s | — | — | — | — | — | — | 2 | certificate |
| (5,8) | (0,0,2) | 400 | 0 | unknown | 302 | 15 360 | 1 504 | 1 452 | 9 122 | 3 m 49 s | 3 | colourable |
| (5,8) | (2,2,1) | 400 | 6 | unknown | 270 | 384 | 605 | 595 | 1 583 | 4 m 27 s | 3 | colourable |

## Table 5. First version of the program

The 22 subproblems completed by the first version (without the parity restriction and
without the root phase) and the one on which it was stopped, in the order of processing.
Here `|Λ₀|` is the edge lens in the unrestricted lens $L$ without $s$ and $t_\tau$, and the
types are ordered by its size, which for (2,8) gives another order, and hence other sets
$F_j$, than in Table 4. ° — closed by the first call of the binary search (the whole edge
lens is 9-colourable); * — the subproblem with the refuted kernel candidate
([DETAILS.md](DETAILS.md)); ‡ — stopped after 13.1 days, counts at the last snapshot
before the stop. These results are superseded: the final verdicts of all subproblems are
those of Table 4.

| Pair | τ | \|Λ₀\| | \|F_j\| | c | \|G₀\| | Nodes | Pruned | Skipped | Verdict | Time |
|---|---|---|---|---|---|---|---|---|---|---|
| (1,8) | (0,0,2) | 605 | 0 | 240 | 960 | 59 | 56 | 389 | colourable | 3 m 04 s |
| (1,8) | (1,3,1) | 759 | 9 | 263 | 36 | 413 | 404 | 559 | colourable | 2 m 36 s |
| (1,8) | (0,4,1) | 984 | 212 | 465 | 96 | 2 368 | 2 323 | 3 644 | colourable | 3 m 03 s |
| (1,8) | (1,7,0) | 1 199 | 406 | 742 | 5 040 | 2 117 | 2 079 | 5 078 | colourable | 1 m 34 s |
| (2,8) | (2,2,1) | 718 | 0 | 280 | 48 | 449 | 438 | 882 | colourable | 3 m 27 s |
| (2,8) | (0,0,2) | 752 | 96 | 438 | 768 | 519 | 505 | 2 031 | colourable | 2 m 32 s |
| (2,8) | (1,3,1) | 957 | 124 | 519 | 24 | 26 755 | 26 419 | 16 757 | colourable | 7 m 46 s |
| (2,8) | (2,6,0) | 1 245 | 435 | 721 | 1 440 | 24 167 | 23 814 | 18 123 | colourable | 8 m 29 s |
| (2,8) | (0,4,1) | 1 270 | 391 | 830 | 192 | 108 252 | 107 091 | 73 625 | colourable | 17 m 35 s |
| (1,10) | (1,1,2) | 1 101 | 0 | — | — | 0 | 0 | 0 | colourable° | 9 s |
| (1,10) | (0,2,2) | 1 426 | 90 | 581 | 48 | 24 046 | 23 770 | 23 110 | colourable | 7 m 38 s |
| (1,10) | (1,5,1) | 1 805 | 300 | 933 | 120 | 951 244 | 942 505 | 611 045 | colourable | 1 h 59 m |
| (1,10) | (0,6,1) | 2 242 | 504 | — | — | 0 | 0 | 0 | colourable° | 10 s |
| (2,10) | (1,1,2) | 1 362 | 0 | 588 | 48 | 28 448 | 28 163 | 23 452 | colourable | 7 m 59 s |
| (2,10) | (0,2,2) | 1 780 | 136 | — | — | 0 | 0 | 0 | colourable° | 17 s |
| (2,10) | (2,4,1) | 1 780 | 218 | 949 | 48 | 4 509 807 | 4 478 858 | 1 585 555 | colourable | 9 h 14 m |
| (2,10) | (1,5,1) | 2 248 | 420 | — | — | 0 | 0 | 0 | colourable° | 14 s |
| (0,18) | (0,2,4) | 5 291 | 0 | 638 | 96 | 23 334 | 23 147 | 37 725 | colourable* | 58 m 50 s |
| (1,18) | (1,1,4) | 5 207 | 0 | 392 | 96 | 9 246 879 | 9 192 526 | 1 123 153 | colourable | 10.0 d |
| (1,18) | (0,2,4) | 5 630 | 210 | — | — | 0 | 0 | 0 | colourable° | 21 s |
| (0,14) | (0,2,3) | 3 092 | 0 | 681 | 72 | 63 708 | 63 277 | 28 157 | colourable | 1 h 08 m |
| (0,14) | (0,6,2) | 3 966 | 560 | 924 | 1 440 | 23 213 919 | 23 013 160 | 6 949 522 | colourable | 15.8 d |
| (2,14) | (1,1,3) | 3 432 | 0 | 880 | 48 | 31 320 402 | 31 202 257 | 581 616 | stopped‡ | 13.1 d |
