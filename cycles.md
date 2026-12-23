# An activation criterion for general couplings

We extend the [local change of basis](activated.md) and [thermal prefactor](uniform.md) to a set of couplings determined by just six classical energies. In particular this covers almost every direction in the three parameters $(V,W,\mu)$ at sufficiently large scale. It also covers some coexistence surfaces. All constants in the final bound are absolute.

## 1. The six energies

Take the directed graph with vertices the four binary pairs. The edge $ab\to bc$ has weight
$$
                       h(a,b,c)=Vab+Wac-\mu a.
$$
The sum on a ring is the diagonal Hamiltonian $D_0$ of [the response calculation](response.md). Listed by their repeating occupation words up to translation, the simple directed cycles and their mean weights are

| Cycle | Mean weight |
|---|---|
| $0$ | $0$ |
| $1$ | $V+W-\mu$ |
| $01$ | $(W-\mu)/2$ |
| $001$ | $-\mu/3$ |
| $011$ | $(V+W-2\mu)/3$ |
| $0011$ | $(V-2\mu)/4$ |

Indeed a simple cycle has length at most four and all successive binary pairs must be distinct. These tests give exactly the table.

Let $e$ be the smallest mean. Assume there is a unique minimizing cycle or there are exactly two minimizing cycles with disjoint **vertex** sets. Call an edge good if it is in a minimizing cycle. For a simple cycle $C$ of mean $e_C>e$ let $r_C$ count its edges that are not good. Then $r_C>0$, since the good graph is a disjoint union of cycles. Define
$$
          \Delta=\min_{e_C>e}\frac{|C|(e_C-e)}{r_C}.
$$

**Claim.** For absolute constants $C_0,C_1,\Delta_0>0$ with $\Delta_0>C_1$,
$$
        |D_\beta|\le C_0\beta\,e^{-\beta(\Delta-C_1)}
               \qquad(\Delta\ge\Delta_0,\ \beta>0).                \tag{G1}
$$
In each direction with unique minimizing cycle, scaling all three couplings by a positive factor scales $\Delta$ by the same factor. Nonunique minima are confined to a finite union of proper planes by the table. The bound gives decay at low temperature and leaves open vanishing at a fixed positive temperature.

For clarity, the two loops $0,1$ are tied at $\mu=V+W$ and are covered if jointly minimal with no other minimizer. The cycles $001,011$ tie at that same chemical potential but share vertices. If both are minimal, the union of their edges also decomposes into $01$ and $0011$, so those cycles are minimal too. Such a case is outside the claim.

## 2. Defects and local columns

Take ring lengths divisible by twelve, which suffice by [existence of the limits](limits.md). Write $B$ for the number of edges that are not good. Decomposing a closed walk into simple cycles by splitting at repeated vertices proves
$$
            D_0-Le\ge \Delta B,\qquad
            \operatorname{Tr}e^{-uB}\le 4(1+2e^{-u})^L .           \tag{G2}
$$
For the second inequality choose the initial vertex. At each step there is at most one good continuation and at most two other choices. Dropping the closing constraint gives the bound.

A good word is the restriction of any minimizing pattern. Two initial bits determine both its cycle and position in that cycle. In length at least three, a word is good precisely when its internal triples are good. Every short padded output and every resulting short interaction in $Z_j$ of [the activated proof](activated.md) has length at least five.

Perform that splitting with these good words, at most four per padded arc. For an entry from a good word $\alpha$ to a different word $u$ with the two exterior buffers unchanged, fill the exterior according to the same period as $\alpha$. The cost of the change in $D_0$ is at least $\Delta b(u)$ by (G2), where $b(u)\ge1$ counts bad internal triples. Since the buffers have two sites each, all exterior contributions to the difference cancel. This cost holds for every exterior. Use its reciprocal in the construction of $S$, with the negative reciprocal for reverse entries. This gives (A3) with $H_0=D_0-Le$ and $8/g$ replaced by $1/\Delta$. All operations still preserve particle number.

## 3. Cancellation when two periods coexist

For one minimizing cycle the proof of (A4) applies verbatim with period at most four. For two cycles one must allow different diagonal averages. Fix the $Z$ length $m$ and harmonic as there, and use $M$ for the coefficient norm bound. On a minimizing cycle $C$ let $v_C$ be the mean of the corresponding diagonal values and $\rho_C$ its mean occupation. The two densities are distinct. Indeed the only distinct cycles of equal density in the table are $01$ and $0011$, which share vertices. Choose scalars $a_0,a_1$ such that
$$
                   v_C=a_0+a_1\rho_C
$$
on the two minimizing cycles. Their absolute values are bounded by an absolute multiple of $M$ since the possible periods are at most four.

In the sum over placements contained in the $S$ arc, subtract $a_0 I+a_1 n_j$ from each $Z_j$, with $j$ its starting site. For the adjusted terms every period average is zero. On each good run in the argument of (A4) the difference of the two adjusted diagonal sums therefore costs $O(M)$, regardless of which periods occur. Bad starts obey the previous bound up to an absolute factor. Restoring the subtracted terms on a column from $\alpha$ to $u$ adds a scalar of absolute value
$$
       \left|a_1\sum_{j=1}^{n-m+1}(\alpha_j-u_j)\right|\le |a_1|(m-1),
$$
because the complete occupation sums on the length-$n$ arc agree by number conservation. Thus the bound $C m b(u) M$ on the inner column sum still holds. In the case $m>n$ every placement was already handled as an overhang. This proves (A4) with $1/g$ replaced by $1/\Delta$ up to absolute constants. The induction, admissibility of each product unitary and exponential tails now follow from (A5) with this same substitution.

## 4. Energy and curvature

Use the notation $Z_J,Y_J$ after $J$ steps. For each minimizing cycle $C$ let $v_{C,n}$ be the period average of the short terms of $Z_J(0)$ of length $n$ on that pattern. Put
$$
            v_C^*=\sum_{n<L/2} v_{C,n},\qquad v_*=\min_C v_C^* .
$$
Here the minimizing choice for the sum need not minimize the individual lengths. We claim the operator lower bound
$$
                 Z_J(0)\ge L v_* I-C_1 B-C L e^{-cL}.             \tag{G3}
$$
Indeed, the parts supported on bad words at each length cost at most $C B$ in total, exactly as in (5)–(6) of [the thermal proof](thermal.md). For the diagonal part assign to each starting site $i$ the cycle $C_i$ containing its initial pair, or an arbitrary minimizing cycle if the pair belongs to none. At each length $n$ the sum of good diagonal entries differs from $\sum_i v_{C_i,n}$ by at most $C(n+1)B$ times the term norm bound. Exclude all starts whose length-$n$ arc contains a bad triple, and group the rest into runs. Each run follows one fixed cycle since $n\ge3$ and consecutive words overlap on at least two bits. The error on the run is bounded by an absolute constant times the norm by periodicity. The excluded starts and the number of runs are each at most $nB$ for $B>0$. When $B=0$ the ring follows one minimizing cycle and the period average is exact. Summing in $n$ against the exponential norm bound gives (G3) because $\sum_i v^*_{C_i}\ge L v_*$. Long arcs account for the tail.

A periodic trial vector on a cycle attaining $v_*$ has energy at most $L v_*+C L(2^{-J}+e^{-cL})$ for the transformed Hamiltonian with $Le$ removed. Using (G2)–(G3) in the entropy proof of (A6) gives
$$
 b_*:=\limsup_{J\to\infty}\limsup_{12\mid L,\ L\to\infty}
      \max_\pm \langle B\rangle_{*,J}/L\le 2 e^{1-\beta(\Delta-C_1)} .
$$
Indeed use $u=\beta(\Delta-C_1)-1$ when positive and $\log(1+2e^{-u})\le2e^{-u}$, otherwise the bound is trivial. The short-term derivatives still annihilate good words, and the classical energy is diagonal. Thus [the proof of (U2)](uniform.md) applies with this $B$ unchanged in its role. This proves (G1).
