# Ternary cube $\{-1,0,1\}^n$: technical details of the computation

This file collects what the paper leaves out: the parameters of the computation, the three
versions of the program and the chronology of the $n = 8$ run, the colouring oracle,
measurements of the optimisations, and two mathematical remarks. Section, lemma and
proposition numbers refer to the paper; the tables are in [RESULTS.md](RESULTS.md).

## 1. Direct colouring and hard pairs

For every pair $(d, k^2)$ the solver **kissat** is first asked for an $(n+1)$-colouring of
the distance graph of the whole lens $L_{d,k^2}$ with a time limit of 5 s (Proposition 1).
For $n = 8$, 41 of the 71 pairs with even $k^2$ and at least one edge are closed in this
way; the other 30 are the hard pairs (Table 1). For $n = 6$ and $n = 7$ there are 8 and 20
hard pairs.

## 2. Sequential enumeration

All hard pairs of $n \le 7$ and ten hard pairs of $n = 8$ (Tables 2 and 3) were closed by
the enumeration of the Boolean paper (arXiv:2504.01233) with the single mandatory vertex
$s_d$:

* the vertices of the lens are ordered by elimination count, and the first portion (the
  boundary found by a binary search plus 5 vertices) is branched over;
* every solver call has a time limit of 5 s;
* the configurations whose Attempt 2 failed are processed again with the next portion of
  vertices;
* the symmetry cache (`wasBefore`) uses the group $\mathrm{Stab}(s_d)$; it was switched on
  in part of the runs only;
* for the pairs (4,4) and (5,4) of $n = 8$ the time limit is 1 s, the margin 50, and the
  cache additionally uses the isometries that map the configuration to a configuration
  containing $s_d$.

For the other 20 hard pairs of $n = 8$ this enumeration either did not finish in
reasonable time or exhausted the memory of the machine.

## 3. Edge types and the parity restriction

* The list of edge types given by the constraints (5) of the paper was checked against
  the orbits of $\mathrm{Stab}(s)$ computed by brute force, for all pairs considered.
* Example $(d, k^2) = (1, 8)$: the edge lenses have 375, 479, 616 and 745 vertices with
  the parity restriction and 607, 761, 986 and 1201 without it.
* In the 59 subproblems of the hard pairs of $n = 8$ the parity restriction (Lemma 4)
  removes between 21 % and 48 % of the candidate vertices.
* A counterexample in which $s$ has diametral neighbours of several types is covered by
  each of the corresponding subproblems; the exclusion of earlier types removes this
  redundancy.

## 4. Exclusion of earlier types

**The weak form** (only the diametral neighbours of $s$ of earlier types, the sets $F_j$)
was introduced in the first version of the program while the subproblem (0,14),
$\tau = (0,6,2)$, was running: it removes 560 candidates there, and it discarded all but
15 of the 2392 search-tree nodes pending at that moment. Every vertex of $F_j$ is a
diametral neighbour of $s$, hence of the right parity by Lemma 1, so the parity
restriction does not change the sets $F_j$ (for a fixed order of the types).

**The strengthened form** (Lemma 6) changes the root candidate sets of 12 of the 59
subproblems, for example from 372 to 276 vertices for (4,8), $\tau = (0,0,2)$, and from
351 to 273 for (4,8), $\tau = (4,4,0)$; the latter set was coloured in 4 s, while for the
larger one the solver had given no answer within 300 + 1800 s. In an exact enumeration of
the first three levels of the trees without solver calls, it reduced the number of nodes
at depth 3 by factors of up to 13 for the later types of a pair, and not at all for the
first ones. The vertex order of the lens is the same for both forms, so the change is
compatible with the checkpoints of a running subproblem: pending nodes whose base
contains a forbidden pair are dropped.

### Why the exclusion must be invariant under the stabiliser of the edge

Proposition 3 is stated for the class $\mathcal{K}_j$, which is invariant under the setwise
stabiliser $G_0$ of $U_0 = \{s, t\}$. The class defined by the mask $F_j$ alone, i.e. all
sets $V$ with $U_0 \subseteq V \subseteq U_0 \cup (\Lambda_0 \setminus F_j)$ and
$\mathrm{diam}^2 V \le k^2$, is not $G_0$-invariant when $d(t) = d$: then $G_0$ contains
elements exchanging $s$ and $t$, and they map the neighbours of $s$ of earlier types to
neighbours of $t$ of earlier types. Proposition 3 fails for this class: the
lexicographically smallest member of a $G_0$-orbit may contain a vertex of $F_j$ while
other members do not, and then no member of the orbit is created as a node (such sets are
still covered by the subproblems $1, \dots, j$ together, by induction on $j$).

Example: $n = 8$, $(d, k^2) = (4, 8)$, $\tau_3 = (4,4,0)$ (the types ordered as in Table 4).
Here $s = (-1,-1,-1,-1,0,0,0,0)$ and $t = (0,0,0,0,1,1,1,1)$. The vertex
$w = (0,0,0,0,-1,-1,1,1)$ is at squared distance 8 from $s$ and from $t$ and has
$\tau(w) = (4,4,0)$, so $w \notin F_3$. The element of $G_0$ given by
$x \mapsto (-x_5,-x_6,-x_7,-x_8,-x_1,-x_2,-x_3,-x_4)$ exchanges $s$ and $t$ and maps $w$ to
$(1,1,-1,-1,0,0,0,0)$, a neighbour of $s$ of the earlier type $(0,0,2)$. The set
$\{s, t, w\}$ does not belong to $\mathcal{K}_3$, since $\tau_t(w) = (0,0,2)$ and the pair
$\{t, w\}$ is 3-forbidden.

### A further reduction (not used in the computation)

**Corollary (layer independence).** Suppose that every edge type $(z_1,a_0,a_1)$ of
$(d,k^2)$ with $z_1 = a_0$ comes before $\tau_j$. Then for every $V \in \mathcal{K}_j$ the
vertices $u \in V$ with $d(u) = d$ form an independent set of $G(V;k^2)$, and

$$\chi(V;k^2) \le 1 + \chi(H_j;k^2), \qquad H_j = \{t_{\tau_j}\} \cup \{v \in \Lambda_j : d(v) > d\}.$$

In particular, all members of $\mathcal{K}_j$ are $(n+1)$-colourable if $G(H_j;k^2)$ is
$n$-colourable.

*Proof.* If $u, w \in V$, $d(u) = d(w) = d$ and $\|u-w\|^2 = k^2$, then $\tau_u(w)$ has
$z_1 = a_0$ by Lemma 5(c), so it comes before $\tau_j$ and the pair $\{u, w\}$ is
$j$-forbidden, which is impossible. The vertices of $V \setminus U_0$ lie in $\Lambda_j$;
those with more than $d$ zero coordinates lie in $H_j$, and so does $t_{\tau_j}$, since its
type $\tau_j$ has $a_0 > z_1$ by the hypothesis. The remaining vertices of $V$, among them
$s$, form an independent set and receive one additional colour. $\square$

For $n = 8$ the hypothesis holds for 32 of the 59 subproblems, and in 7 of them
$G(H_j;k^2)$ is easily seen to be 8-colourable: it has no edges for (3,14),
$\tau = (0,2,3)$; it is a matching for (2,16), $\tau = (1,3,3)$, for (3,12),
$\tau = (1,3,2)$, and for (4,8), $\tau = (1,3,1)$; and the greedy algorithm DSATUR
(Brélaz, 1979) colours it with 7 colours for (1,18), $\tau = (0,2,4)$, and for (2,14),
$\tau = (0,2,3)$ and $\tau = (2,4,2)$. This gives a second, independent proof for these
7 subproblems.

## 5. Cube-and-conquer: parameters

* **Root phase.** Two rounds with the time limits $T_1 = 300$ s and $T_2 = 1800$ s; the
  second round repeats, with another random seed of the solver, only the calls of the
  first round that ended without an answer. The run time of the solver depends on the
  numbering of the vertices; in these calls the vertices are numbered in the
  lexicographic order of their coordinate vectors. The root phase handles the
  subproblems in the order of increasing size of $U_0 \cup \Lambda_j$.
* **Chunk.** A binary search finds the smallest $m$ for which the solver colours
  $G(U_0 \cup \mathrm{Trim}(\{v_m, \dots, v_N\}, U_0); k^2)$ within $t_{bs} = 60$ s, and
  $c$ is set to $m + 100$ (the margin), rounded up to the next position at which the
  elimination count changes. The binary search does not repeat the root call. In most
  small trees it takes the larger part of the time (up to ten calls with the limit
  $t_{bs}$).
* **Attempt 2** uses the limits $t_\ell = 10$ s $\to$ $t_{retry} = 120$ s $\to$
  $t_{verify} = 600$ s; a kernel candidate is declared only after the longest one, which
  suppresses false candidates caused by wall-clock timeouts.
* **Order.** In the tree phase the pairs of Table 4 are processed after the other pairs,
  in the order of the table (roughly from the easier to the harder ones), and the
  subproblems of a pair in the order of increasing edge lens.
* **Parallelism, checkpoints.** One coordinator thread and 5, later 7, worker processes.
  The queue is written to disk every 30 minutes, and the verdicts of the completed
  subproblems and the answers of the root phase are stored, so the computation survives
  reboots and can be continued with changed parameters.

## 6. Colouring oracle

* **Versions 1 and 2:** every colouring query of the tree is a call of **kissat** with the
  time limit $t_\ell$ on a CNF encoding of the $(n+1)$-colouring problem with $s$ and $t$
  precoloured.
* **Version 3:** the queries of Attempts 1 and 2 are first given, inside the worker
  process, to a local search: the tabu search TabuCol (Hertz, de Werra, 1987) with the
  tabu tenure of Galinier and Hao (1999), restarted according to the Luby sequence (Luby,
  Sinclair, Zuckerman, 1993). The $r$-th run performs $10^5 \ell_r$ iterations, where
  $\ell_r$ is the $r$-th term of the sequence; it starts from the last colouring found by
  the worker for odd $r$ and from scratch for even $r$. The time limit is 0.5 s per query.
* **Check.** A colouring returned by the local search is accepted only after a check from
  scratch by a separate routine: the vertices are decoded from their numbers, all
  pairwise squared distances are recomputed, and it is verified that the colours lie in
  $\{1, \dots, n+1\}$, that $s$ and $t$ have the colours 1 and 2, that no two vertices at
  squared distance $k^2$ have the same colour, and that the number of such pairs equals
  the number of edges of the graph given to the search.
* If the local search fails, Attempt 1 counts as failed and the node is expanded without
  a solver call, while Attempt 2 continues with **kissat**. Kernel candidates are thus
  declared by the complete solver only. The root phase and the binary search use
  **kissat** alone.
* **Measurements.** On 135 nodes of the tree of (2,16), $\tau = (0,0,4)$, for which
  **kissat** found a colouring, a call of **kissat** as made by the program took 0.65 s on
  average, including the CNF file, and the local search 7 ms. In the run this tree was
  processed at about 25 nodes per second by version 2 and at about 1200 by version 3, with
  7 processes in both cases. In all trees of version 3 the local search coloured 99.7 % of
  about $6.5 \cdot 10^8$ queries, and none of its colourings failed the check.

## 7. The three versions of the program and the chronology for n = 8

**Version 1** used the unrestricted lens $L_{d,k^2}$ instead of $L'_{d,k^2}$, had no root
phase (the whole candidate set was tried only as the first step of the binary search, with
the limit $t_{bs} = 60$ s), used **kissat** as the only oracle and the weak exclusion
(introduced during the run, see Section 4). With 6 solver processes it closed 7 of the 20
pairs before it was replaced (Table 5): 22 subproblems, $3.8 \cdot 10^7$ tree nodes and 26
days of wall-clock time in total; the two heaviest subproblems, (1,18) with
$\tau = (1,1,4)$ and (0,14) with $\tau = (0,6,2)$, took 10 and 16 days. The next one,
(2,14) with $\tau = (1,1,3)$, was stopped after 13.1 days and $3.1 \cdot 10^7$ nodes. In the
large trees of this version more than 99 % of the nodes were pruned by Attempt 1.

**Version 2** added the parity restriction and the root phase with certificates. It was
run on all 134 pairs $(d, k^2)$ for which $G(L_{d,k^2};k^2)$ has at least one edge: the 20
pairs of Table 4 and, as a cross-check, the other 51 pairs with even $k^2$ and the 63 pairs
with odd $k^2$ (for odd $k^2$ without the parity restriction), 286 subproblems in total.
Parameters as in Section 5, with 5, later 7, processes.

* Root phase: the first round coloured the whole candidate set in 227 of the 286
  subproblems, proved its non-colourability in 18 and gave no answer in 41; the second
  round coloured 7 of these 41 and proved non-colourability in 4. Thus 234 subproblems
  were closed by certificates and 52 were passed to the tree search. The root phase took
  4.3 hours.
* All 114 pairs outside Table 4 were closed, 212 of their 227 subproblems by certificates
  and the other 15 by trees with at most 13 998 nodes and 18 minutes each, in agreement
  with the direct computation and with Table 3.
* The three heaviest subproblems of version 1 were closed in the root phase by colourings
  found in 121 s, 14 s and 485 s respectively, and the 7 pairs of Table 5 by 15
  certificates and 7 trees: their root calls took 2.1 hours of solver time and their trees
  41 minutes of wall-clock time.
* Of the 59 subproblems of Table 4, version 2 closed 22 by certificates and 7 by trees with
  at most 5578 nodes and 13 minutes each.

**Version 3** differs from version 2 only by the strengthened exclusion (Lemma 6) and the
local search (Section 6); all parameters were kept, with 7 worker processes. On
2026-12-10 the computation was stopped and continued by version 3, which

* kept the verdicts and the root answers of version 2;
* repeated both root rounds for the 7 open subproblems whose candidate set was reduced by
  the strengthened exclusion; one call succeeded ((4,8), $\tau = (4,4,0)$, Section 4), the
  other six again gave no answer;
* resumed the tree of (2,16), $\tau = (0,0,4)$, from its checkpoint (for the first type of
  a pair both forms of the exclusion are empty); the first 15.7 hours and
  $1.3 \cdot 10^6$ nodes of this tree had been processed by version 2;
* completed the remaining 30 subproblems (1 certificate, 29 trees) in 4.7 days, finishing
  on 2026-12-14.

By Corollary 1 of the paper the verdicts of versions 2 and 3 may be combined within a
pair. The four large trees: $2.26 \cdot 10^8$ nodes in 31.0 hours for (3,14),
$\tau = (1,1,3)$; $2.26 \cdot 10^8$ nodes in 33.8 hours for (3,12), $\tau = (2,2,2)$;
$1.01 \cdot 10^8$ nodes in 38.8 hours for (2,16), $\tau = (0,0,4)$; $8.8 \cdot 10^7$ nodes in
17.6 hours for (2,16), $\tau = (2,2,3)$. The other 25 trees of version 3 have at most
$1.9 \cdot 10^6$ nodes; most of them take 4–10 minutes. The times include occasional
suspensions of the computer.

## 8. The kernel candidate of version 1

A single kernel candidate occurred, in version 1, in the subproblem (0,18),
$\tau = (0,2,4)$, with the initial time limits of 1 and 10 s. The off-line re-solution
found a 9-colouring of its graph (4148 vertices, 90 300 edges) in 11.6 s. After this the
time limits were raised to the values of Section 5 and the third attempt with
$t_{verify}$ was added. No kernel candidate occurred in versions 2 and 3.

## 9. Hardware and software

A laptop with an Apple M4 Pro processor (8 performance cores, 24 GB of memory); the SAT
solver **kissat** 4.0.4 and our implementation of the local search. All times are
wall-clock times.
