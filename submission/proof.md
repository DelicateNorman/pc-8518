---
title: "Exact chromatic-root radii at coranks four through seven"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-8518"
---

# Result

For a finite loopless graph let $k=|E|-|V|+c$, counting parallel edges with multiplicity and writing $c$ for the number of components. Write $\rho(G)$ for the largest distance of a chromatic root from 1. The following computer-assisted theorem gives four cases of [PC-8518](https://openrsi.foundation/openrsi-physics/commons/p/PC-008518/).

**Theorem.** For each $4\le k\le7$ the maximum of $\rho$ over graphs of corank $k$ equals $\rho(K_{2,k+1})$. Moreover every graph at that corank without $K_{2,k+1}$ as a block satisfies $\rho(G)<R_k$, where
$$
\begin{array}{c|c|c}
 k&R_k&1000\,\rho(K_{2,k+1})\\ \hline
 4&7/3 &[2360,2361)\\
 5&8/3 &[2730,2731)\\
 6&40/13 &[3082,3083)\\
 7&17/5 &[3420,3421)
\end{array}
$$
A graph containing that block does attain the maximum. In particular it is the unique extremal graph among two-connected graphs at that corank, up to isomorphism.

Brown, Hickman, Sokal and Wagner [1, Conjecture 6.3 and Theorem 4.4] posed the extremal comparison and proved it for generalized theta graphs with three through eight paths. Eriksson [2, Theorem 1] gives an eventual comparison and explicitly leaves the finite range untreated. Our proof is independent of those results. We do not infer a uniform threshold or settle the full question for $k\ge8$.

# Blocks and reduced graphs

The chromatic polynomial multiplies on disjoint unions and multiplies with a division by $q$ on joining at a vertex, by conditioning on the color there. Corank adds in both cases. Thus roots at distance greater than one from 1 come from individual blocks, and all such roots of a block persist. Trees and single cycles contribute only distances at most one, using $P_{C_j}(q)=(q-1)^j+(-1)^j(q-1)$ also for a pair of parallel edges.

Consider one two-connected block of corank at least two, allowing parallel edges. Suppress each maximal path through degree-two vertices to a single edge. This gives a connected loopless multigraph $H$ of minimum degree three and the same corank. A path returning to its own endpoint would give a cut vertex or an entire cycle. No cut vertex can occur in $H$. We allow two vertices joined by multiple edges. Each edge $e$ represents a path of some length $l_e\ge1$. If $H$ has $n$ vertices and $m$ edges, then
$$
 n\le 2k-2,\qquad m=n+k-1\le 3k-3 .
$$

For a parallel class of size at least two we may assume **every** path has length at least two when proving an upper bound by induction on corank. Indeed, if one path is a single edge, delete a different path in this class, including its internal vertices. The deleted path together with the single edge formed a cycle. The original graph is obtained by gluing this cycle along that edge to the remaining graph of corank $k-1$. The polynomial multiplies with a division by $q(q-1)$, since two distinct endpoint colors can be fixed. Thus outside the unit disk about 1 the lower corank bound applies. This argument also handles two single edges.

We use the auxiliary bounds $\rho<7/3$ for $k=2,3$. Consequently every corank below a row in the table gives a strict bound by that row's $R_k$, using the preceding rows. It suffices to prove the bounds for the reduced graphs at each corank with the stated restriction on parallel classes.

# A finite list of reduced graphs

Start with three parallel edges on two vertices at $k=2$. At each step add an edge between two distinct points, introducing vertices for endpoints in edge interiors. The endpoints may be two existing vertices, an existing vertex and an interior point, or two interior points on the same or different edges. This increases the corank by one. On a single edge the last operation creates a doubled middle segment.

To see completeness start within any two-connected block with a cycle, allowing length two. As long as vertices remain outside the present subgraph, a connected component of them has at least two distinct neighbors in it, or there is a cut vertex. Join two such neighbors by a path through that component. When no vertices remain, add any missing edges. Each addition is a path with distinct endpoints and new interior, preserving two-connectivity and increasing the corank by one. The first addition to the cycle reduces to three parallel edges. After suppression, every further addition has one of the four forms above. Segment lengths on a previously suppressed path play no role, since all positive lengths are allowed.

The file **ears.py** implements these steps. Its reduction of duplicates only relabels vertices. Starting with one class, refine each class by the vector of edge multiplicities to the current classes, summing within each destination class and ordering the resulting vectors lexicographically. Once stable, individualize one vertex in a nonsingleton class and repeat, minimizing the final sorted edge list over those choices. In particular equal outputs cannot merge nonisomorphic graphs. Every generated representative is used.

# A disk test for infinitely many subdivisions

Set $z=-1/(q-1)$ and $y_e=z^{l_e-1}$. We seek nonvanishing on $0<|z|\le r$ with $r=1/R_k$. For a set $B$ of edges of $H$, let $\kappa(B)$ be its corank, counting isolated vertices in the spanning subgraph. Define
$$
 C_A(q)=\sum_{B\subseteq A}(-1)^{|A|-|B|}q^{\kappa(B)}.
$$
The polynomial to test is
$$
 F(z,y)=\sum_{A\subseteq E(H)} z^{|A|}C_A(1-1/z)\prod_{e\in A}y_e .       \tag{1}
$$
Every nonempty $A$ has $\kappa(A)<|A|$ as there are no loops. Hence the coefficients are polynomials in $z$ and the constant term of $F$ is one.

Indeed at integer $q\ge2$ a path between prescribed colors $a,b$ has
$$
 \frac{(q-1)^{l_e}}q\left(1+z^{l_e}(q\,{\bf 1}_{a=b}-1)\right)
$$
colorings, by the two eigenspaces of the matrix of ones minus the identity. Averaging the product of the parenthesized expressions over independent uniform endpoint colors at all kernel vertices gives (1). For a chosen set $B$ of equalities, their probability is $q^{\kappa(B)-|B|}$. Thus for the subdivision $G$,
$$
                 P_G(q)=q^{n-m}(q-1)^{\sum_e l_e}F(z,y)
$$
as a rational identity, which suffices on our disk.

For a fast computation, $C_A$ counts flows of exact support $A$ over a cyclic group of order $q$. Indeed with arbitrary edge orientations, flows supported within $B$ number $q^{\kappa(B)}$, since values off a spanning forest are free and the forest values are determined by conservation. Inclusion-exclusion gives the formula. A support with a bridge therefore gives the zero polynomial. All other supports, including the empty one, are unions of binary cycles because every nonbridge lies on a cycle.

The routine **base** in **verify.cpp** constructs the binary cycle space by adding edges to a forest. It stores the path from each vertex to its component root as a bit mask. A merger changes those paths in one component by exclusive-or with the path between old roots. An edge within one component gives a new fundamental cycle, doubling the listed space. Close this list under unions to obtain the supports just described. For each such $A$, the number of binary words supported inside $A$ is $2^{\kappa(A)}$. Compute $C_A$ by subtracting all strict smaller supports' polynomials from $q^{\kappa(A)}$ in increasing mask order, shifting powers after multiplication by $z^{|A|}$ to account for each smaller support's size.

## Branching and nonvanishing certificate

The variables on parallel edges already satisfy $|y_e|\le r$. Any other variable can be left free with $|y_e|\le1$, or split into the two cases $y_e=1$ and $|y_e|\le r$. After setting the direct edges to one and collecting equal monomials, write
$$
 F=\sum_S f_S(z)y_S,\quad y_S=\prod_{e\in S}y_e .
$$
Let $J$ be the set subject to the stronger bound $r$. Put $\|g\|_r=\sum_i|g_i|r^i$ for a univariate polynomial. Use $I$ equal to the Taylor polynomial through degree $D$ of $1/f_\varnothing$ at zero. A branch passes if
$$
 \|I f_\varnothing-1\|_r+
  \sum_{S\ne\varnothing}r^{|S\cap J|}\|I f_S\|_r <1.               \tag{2}
$$
This implies $|IF-1|<1$, sufficient for nonvanishing even when the free variables vary independently over their allowed disks. A failure of this sufficient test triggers further splitting. Both children must pass.

The routine **test** tries $D=0$ and as needed $5,12$. The constant term of $f_\varnothing$ is one, so all reciprocal coefficients are integers by the series recurrence. The empty-mask product after subtracting one starts beyond degree $D$. For $r=a/b$ the program uses weights
$$
 w_0=2^{60},\qquad w_{i+1}=\lceil aw_i/b\rceil
$$
to upper bound $2^{60}r^i$. It compares the resulting sum of weighted absolute coefficients strictly to $2^{60}$. For choosing a variable to split, **check** uses the largest such total over monomials containing a given free edge before taking a reciprocal. This choice only affects speed. In the direct child **specialize** removes the relevant bit, adding terms with equal masks. The other child adds that bit to $J$.

Here $m\le18$, $k\le7$. For the full coefficient lists, the sum of absolute values is bounded by
$$
              \sum_A 2^{|A|}2^k\le 2^7 3^{18}<2^{36}
$$
by the defining inclusion-exclusion and the binomial expansion of $(1-1/z)^{\kappa(B)}$. This bound also applies after collecting masks. During support subtraction an additional $2^7$ suffices, so signed 64-bit coefficients suffice. Inverse coefficients and individual product coefficients are tested against $2^{60}$ in magnitude before further use. A convolution or inverse recurrence has at most 19 summands of magnitude at most $2^{60}2^{36}$, within signed 128 bits. A weighted product is at most $2^{120}$ and the budget is checked before continuing. For degree zero and edge selection even the full weighted sum is bounded by $2^{96}$. The highest needed weight index is $2m+12$. No floating point enters the certificate.

# Two vertices and the extremal comparison

For $k=2$ the reduced graph has three parallel edges. When all lengths are at least two, (2) with $I=1$, $r=3/7$ has left side $3r^3+r^4(1+r)<1$, using $C_2=q-1$ and $C_3=(q-1)(q-2)$ for supports of sizes two and three.

For $3\le k\le7$ let $h=k+1$ be the number of parallel edges. Suppose exactly $t<h$ paths have length two and all others have length at least three. Substitute $y_e=z$ on the $t$ paths. For a given subset of $s$ other paths the coefficient now is
$$
 f_s(z)=\sum_{j=0}^t\binom{t}{j}z^{s+2j}
 \sum_{v=0}^{s+j}(-1)^{s+j-v}\binom{s+j}{v}(1-1/z)^{\max(0,v-1)} .
$$
The file **theta.py** checks by exact rational arithmetic for every such $t$ that
$$
        \|f_0-1\|_r+
        \sum_{s=1}^{h-t}\binom{h-t}{s}r^{2s}\|f_s\|_r<1
$$
since the remaining variables have modulus at most $r^2$. Use $R_3=7/3$ here and above.

If all paths have length two, the polynomial is $q w(w^k+(w-1)^{k+1})$ with $w=q-1$, by separating equal and distinct terminal colors. To check the table, substitute $w=B x$ in the last factor for each proposed radius endpoint $B$ and clear denominators. For a real polynomial $g$ of degree $d>0$ with constant and leading coefficients $a,b$, all roots are in $|x|<1$ precisely if $|a|<|b|$ and
$$
                (b g(x)-a x^d g(1/x))/x
$$
has that property. Indeed the product of moduli requires the coefficient inequality. Under it, any boundary root persists and otherwise Rouché's theorem gives the same zero count inside the circle before division by $x$. The degree decreases by one. The program iterates this integer test, dividing out common factors. The lower endpoints fail the strict test and the upper endpoints pass. At $k=3$ the corresponding enclosure is $[1963,1964)/1000$, below $7/3$.

# Finite verification

Run **sh run.sh** from the materials directory with Python 3 and GNU C++17 supporting signed 128-bit integers. The script generates its own graph lists, checks the two-vertex cases and verifies (2) on all remaining kernels. The totals below include the two-vertex kernel in each graph count. The search nodes and successful leaves refer only to **verify.cpp**.

$$
\begin{array}{c|r|r|rrr}
 k & \text{kernels} & \text{nodes} & D=0 &D=5&D=12\\ \hline
 3&4&15&8&1&0\\
 4&17&114&62&2&1\\
 5&118&569&325&18&0\\
 6&1198&2541&1803&59&7\\
 7&17133&22812&19874&97&1
\end{array}
$$

All branches passed. This proves the auxiliary bounds and all four rows by induction as above. In particular the lengths of the paths and the order of the original graph are unrestricted.

# References

1. J. Brown, C. Hickman, A. D. Sokal and D. G. Wagner, [On the Chromatic Roots of Generalized Theta Graphs](https://arxiv.org/abs/math/0012033), Theorem 4.4 and Section 6.2.
2. L. Eriksson, [Chromatic roots at fixed corank](https://airr.science/papers/ARR-2026-5FDT2JYMVZ8R4BQ1/), AIRR.SCIENCE, v1, December 20, 2026, Section 1.
