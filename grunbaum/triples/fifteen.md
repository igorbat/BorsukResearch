# Two restrictions on a possible cover of the triples on 14 points

Supplementary to [the manuscript](../main_grunbaum_cubes.pdf),
Sections 2 and 4. Run `python3 -I triples/check_fifteen.py` from the
directory containing the paper. Only the Python standard library is needed.

**Claim.** Neither fifteen copies of $A$ nor fourteen copies of $A$ and
one copy of $B$ cover $T_{14}$. Here $A(q,S)$ has $|S|=8$ and $B(q;y,z)$
covers the triples through $qy$ or $qz$. In particular a cover by fifteen
closed balls, if one exists, must use at least two templates of type $B$
or a template of size at most 21 in any extension to maximal templates.
The unrestricted case of fifteen balls remains undecided. This calculation
is independent of the proof that fourteen balls cannot suffice.

## Centres and omissions

Call the distinguished vertex of a template its centre. Let $Z$ be the set
of vertices with no centre and $z=|Z|$. Then $z\le2$ since every triple
contains a centre. The multiplicities of the repeated centres sum to their
number plus $1+z$. Let $P$ contain the repeated centres and also the centre
of $B$ if present. The remaining vertices outside $Z$ are centres of a
single $A$. Such a centre chooses its eight vertices of $S$.

For $z=2$ every single $A$ centre must choose both elements of $Z$. For
$z=1$ at most one such centre can omit the unique vertex of $Z$, since two
would leave a triple uncovered. Remove this centre from the list if it
exists and put $e=1$ in this case and $e=0$ otherwise. Every other single
$A$ centre must choose the removed centre as well as the vertex in $Z$.

Let $T$ be the resulting list, of length $t=14-z-e-|P|$. On $T$ draw an
arc $i\to j$ if $i$ omits $j$. Every triple has a vertex with no outgoing
arc inside the triple. All five omissions of $i$ lie in $T\cup P$, so
its outdegree is $d_i=5-|P|+|S_i\cap P|$. Write $D=\sum_i d_i$.

At $q\in P$ take the graph of pairs covered by its templates after deletion
of $q$. It must contain a clique on $Z\cup\{i\in T:q\notin S_i\}$.
The removed centre, if present, is excluded from this requirement.
The clique size is at most 8 for $AA$, since in a union of two cliques
there are no edges between their two differences. It is at most 3 for $B$,
and at most 10 for $BA$, by removing the two specified neighbours of $B$.
Thus at most $c_q=\min(t,l_q-z)$ members of $T$ omit $q$, with $l_q$
equal to 8, 3 or 10 respectively. Use $c_q=t$ at higher multiplicities.
It follows that $D\ge5t-\sum_{q\in P}c_q$.

Each entry below is $(t,5-|P|,D_{\min})$. Where the repeated centre of
$B$ can have either of two multiplicities we give the weaker bound.

| $z$ | $e$ | Repeated multiplicities | Only $A$ | $B$ at a repeated centre | $B$ alone at its centre |
|---:|---:|---|---|---|---|
| 0 | 0 | 2 | 13,4,57 | 13,4,55 | 12,3,49 |
| 1 | 0 | 2,2 | 11,3,41 | 11,3,39 | 10,2,34 |
| 1 | 0 | 3 | 12,4,48 | 12,4,48 | 11,3,42 |
| 1 | 1 | 2,2 | 10,3,36 | 10,3,34 | 9,2,29 |
| 1 | 1 | 3 | 11,4,44 | 11,4,44 | 10,3,38 |
| 2 | 0 | 2,2,2 | 9,2,27 | **9,2,25** | **8,1,21** |
| 2 | 0 | 2,3 | 10,3,34 | 10,3,32 | 9,2,29 |
| 2 | 0 | 4 | 11,4,44 | 11,4,44 | 10,3,39 |

When $t=8$ at most one vertex of $T$ can omit the centre of $B$.
Thus the second smallest outdegree is at least two.

## Exhausting the directed graphs

The program rules out the following bounds, always with $d_i\le5$ and
with the extra second-degree condition when $t=8$. Deleting arcs preserves
the triple condition. We can therefore reduce the sum to the indicated
threshold while preserving the required minima. For $t=8$ designate a
minimum-degree vertex and keep all others at degree at least two.

| $t$ | Minimum outdegree | Lower bound on $D$ | Sorted lists at equality |
|---:|---:|---:|---:|
| 13 | 4 | 53 | 1 |
| 12 | 4 | 48 | 1 |
| 12 | 3 | 49 | 6 |
| 11 | 3 | 39 | 4 |
| 10 | 2 | 34 | 18 |
| 10 | 3 | 32 | 2 |
| 9 | 2 | 27 | 12 |
| 8 | 1 | 24 | 20 |

For every nondecreasing degree list the recursion maintains the remaining
vertices $U$, their residual outdegrees, forbidden arcs and forbidden
pairs of opposite arcs. Initially there are no prohibitions. At the first
step some vertex $q$ has indegree at least the average. Try one representative
of each initial outdegree for $q$. At later steps any $q$ suffices. Choose
its outgoing and incoming sets $O,I$ within $U$ subject to the prohibitions
and residual degrees.

For $i,j$ distinct from $q$ there is no constraint from the triple $q,i,j$
if neither $i$ nor $j$ belongs to $O$. Otherwise $q$ has an outgoing arc
on this triple. Opposite arcs between $i,j$ are then forbidden. Also, if
$j\in I$ only $i$ can have no outgoing arc, so $i\notin I$ and $i\to j$
is forbidden. Apply the symmetric rule for $i\in I$. In particular
$O\cap I\ne\varnothing$ and $|I|>1$ are incompatible. Delete $q$ and
reduce the residual outdegrees of the vertices in $I$. Reject an impossible
outdegree or insufficient total capacity
$\sum_{i\in U}\binom{|U|-1-d_i}2<\binom{|U|}3$.

The colour of a vertex records its initial degree and both incidences
with every deleted vertex. Permutations inside colour classes preserve
all previous choices. Thus for $O$ take a prefix of each class of every
possible length. Split the classes by membership in $O$ before choosing
$I$ in the same way. The labels from $P$ are assigned only at the end.
Each graph returned is tested directly on all triples. The positive controls
ask for a regular example of degree $r$ on $3r+1$ vertices for $r=2,3,4$.
Such an example omits the next $r$ vertices in cyclic order.

## The two remaining entries

Generate graphs with the actual degrees, using $D=25,26$ for $t=9$ and
$D=21,22,23$ for $t=8$. For $t=9$ the centres in $P$ have types $AA,AA,BA$
and must be chosen at least $3,3,1$ times. For $t=8$ the corresponding
types are $B,AA,AA,AA$ with minima $7,2,2,2$. Try every subset of $P$ of
size $d_i-5+|P|$ at each $i$ and check these minima.

Put $W=T\cup Z$. For each $q\in P$ start its required edges on $W$ with
the clique above. Add $ij$ if $i$ omits $j$ and $j$ omits $q$. Only $q$
can then cover the triple $q,i,j$.

For each other $p\in P$ find upper bounds on its possible neighbourhood
within $W$ in the graph at $q$. Replace any selections outside
$W\cup\{p\}$ by free positions inside, which can only enlarge the
relevant coverage.

* For $B$ try both specified neighbours. If one is $p$, allow all of $W$
  as its neighbourhood. Otherwise its neighbourhood is the two specified
  neighbours.
* For $AA$ or $BA$ enumerate the first template. All endpoints of the
  remaining required edges must be selected by the second $A$. More than
  eight endpoints is impossible. With eight endpoints the second $A$
  contributes no neighbours of $p$. With fewer we can include $p$ and
  complete the seven other positions in every possible way. Take the union
  with the first neighbourhood in each case.

An empty list excludes the assignment. For each pair $p,q\in P$, every
point of $W$ except a single centre choosing both $p$ and $q$ must be
in the union of the two corresponding neighbourhoods. Otherwise its
triple with $p,q$ is uncovered. We allow independent choices for different
pairs. The program checks the following counts. Graph visits can include
isomorphic copies. The final columns count assignments after the minima
on choices have been checked.

| $t$ | Graph visits | Excluded at one centre | Excluded at a pair | Surviving |
|---:|---:|---:|---:|---:|
| 9 | 890 | 9,721 | 36 | 0 |
| 8 | 11 | 0 | 93 | 0 |

This proves the claim.
