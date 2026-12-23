# A bound from fixed bonds of the resonant dynamics

Use the model and notation of [the response calculation](response.md). Put
$$
          G=\min\{|V|,|W|,|V-W|,|V-2W|\}>0 .
$$
For the infinite-temperature time average $D_{\rm tr}$ of milestone 1 and the thermal quantity we prove
$$
   |D_{\rm tr}|\le C/G^2,\qquad
   |D_\beta|/\beta\le C_M/G^2
   \quad\text{if}\quad
   \beta(1+|V|+|W|+|\mu|)\le M.                                 \tag{B1}
$$
In particular this gives a scaling limit along the ray through the benchmark. We do not obtain zero at a fixed pair of couplings. Both estimates hold for the iterated upper limits of absolute averages as well.

The starting point is related to the strong-coupling fragmentation of [Frey, Hackl and Rachel](https://arxiv.org/abs/2209.11777), including their combined hopping constraints and numerical study of spatial localization. We use fixed cuts in the exactly energy-preserving hopping graph to construct a current correction for the **unprojected** quantum dynamics. All the estimates below concern the original model.

## 1. An invariant family of cuts

Write $K=D_0+T$ with hopping $T$ in either full spin system. For a right hop at $x$ the change in $D_0$ is
$$
 (V-W)(n_{x+2}-n_{x-1})+W(n_{x+3}-n_{x-2}).
$$
Hence a hop is resonant exactly when both differences vanish, with absolute change at least $G$ otherwise. On the bond variables $\eta_i=1_{n_i\ne n_{i+1}}$ the resonant moves are exactly
$$
                  a011a\ \longleftrightarrow\ a110a,\qquad a=0,1 ,
$$
centered at the hopped bond. This follows by checking the two inner neighbors agree, then the two outer ones.

Call each zero a marker. Cyclically label the markers and let the gaps be the numbers of ones between them. A move slides one marker through two ones, preserving the order and transferring two units of gap. Each gap parity stays fixed. If there are at least four markers, a move is allowed precisely when the losing gap is at least two and
$$
          (\text{losing gap}=2)\quad\Longleftrightarrow\quad
          (\text{receiving gap}=0).
$$
In particular an empty gap with **odd gaps on both sides** stays empty. Both its endpoints stay in place since an odd neighboring gap cannot donate exactly two. Call those two marked bonds cuts. By reversibility the entire set of cuts is invariant under every resonant move. Across a cut the occupations are equal, so a resonant hop never crosses one. We use no cuts for fewer than four markers. The word $010010$ certifies a pair locally.

For a configuration with cuts let $d_y$ be the number of steps from the site immediately after the nearest strictly preceding cut bond to site $y$ (zero at the first site). The bond starting at $y$ is indexed by $y$. For the diagonal observable $F=\sum_y n_y d_y$, a right resonant hop increases $F$ by exactly one. Indeed the coordinates do not change and the hop does not cross a cut. Set all coordinates to zero if there is no cut. We use finite local approximants rather than the norm of this full observable.

## 2. Rare patterns and the cost of summing translates

Use either the normalized trace or the spin Gibbs state in the range of (B1). The diagonal occupation distribution has a uniform positive lower bound $c_M$ on the conditional probability of any fixed seven-site word given arbitrary outside occupations. For the Gibbs case, for any two such words take the product $X$ of on-site flips taking one to the other. The ratio of their unnormalized weights for that exterior is bounded above by
$$
                 \|e^{-\beta K/2}X e^{\beta K/2}\|^2
$$
by applying this matrix to $e^{-\beta K/2}$ times the first basis vector. The uniform imaginary-time estimate in [§1](response.md) bounds this expression in both directions. Normalizing proves the claim. Consequently the probability that a given interval of length $r$ contains no $010010$ in bond variables is at most $C_M e^{-c_M r}$, by testing disjoint seven-site blocks successively. These and subsequent constants can depend on $M$. For the trace they are absolute.

For clarity, let $X_x$ be Hermitian, of mean zero, on intervals of radius $O(r+1)$ about $x$. Suppose
$$
      \|X_x\|\le H(r),\qquad \langle X_x^2\rangle^{1/2}
                        \le H(r)e^{-cr}
$$
with fixed positive $c$. Here $\|\cdot\|$ is operator norm. Then
$$
 \left(L^{-1}\left\langle(\sum_x X_x)^2\right\rangle\right)^{1/2}
           \le C (1+r)^k H(r)e^{-c' r}                            \tag{B2}
$$
for some constants $C,k,c'>0$ independent of $r,L$ for large $L$ compared with $r$. Indeed for pairs of centers within $C_1(1+r)^2$ use Cauchy–Schwarz. Beyond that distance use the stretched exponential clustering bound of [§1](response.md) and sum its tail. In the trace disjoint centered terms are orthogonal. We will apply this also to operators given by a bounded number of weighted basis permutations per center. For a single weighted permutation with weights zero except on a rare set of **input** configurations, the square of its Gibbs Hilbert space norm is bounded by the maximum squared weight times the diagonal probability of the set. This follows since the adjoint times the operator is diagonal. Finite sums are bounded by the triangle inequality.

## 3. Local coordinates

For $r\ge1$ define $d_y^{(r)}$ as above looking for a strictly preceding cut within distance $r$ and demanding a full witness inside the window of bonds $[y-r,y+r]$. A witness consists of four consecutive markers with the given gap pattern, the cut being one of the two middle markers. Use the nearest certified cut and return zero if none is found. Work with $L>10r+100$ so the window is unambiguous. Set $d_y^{(0)}=0$.

If a complete certifying word occurs in the left half of this window strictly before $y$ and another in its right half strictly after $y$, then $d_y^{(r)}=d_y$. Indeed there is a known preceding cut, and every closer potential cut has a previous marker and enough following markers inside the window to decide its status. For a cut that would be the second endpoint, its required two previous markers are also present because of the certified pair to the left. The exceptional set therefore has exponentially small probability. The same estimate applies after swapping a **specified** adjacent pair, since we can test the seven-site blocks excluding its two sites. A union bound over polynomially many sites will only change polynomial factors.

Let
$$
       f_{y,r}=n_y(d_y^{(r)}-d_y^{(r-1)}),\qquad
       F_R=\sum_y\sum_{r=1}^R f_{y,r}.
$$
Each increment has norm at most $2r$, support radius at most $r+1$, and vanishes except on a set of probability $\le C e^{-cr}$, also after a specified adjacent swap. Thus $i[T_x,f_{y,r}]$, for a single hopping term $T_x$, has the same bounds up to constants and is zero for $|x-y|>r+2$. Its matrix elements are weighted swaps. For a resonant right hop, the difference of the two $F_R$ values equals one except on a set of probability $\le C(1+R)e^{-cR}$. To see this, only sites within $R+2$ of the hop contribute to the difference. Require both approximations to agree with the exact coordinates at all those sites and the witnesses to exist, before and after the hop. The cut set is unchanged, and the two changed occupations give precisely the difference one. The argument for a left hop gives minus one.

## 4. Removing the off-resonant current

In the occupation basis set $Y=J-i[K,F_R]=J-i[T,F_R]$. Decompose its single-hop entries into the resonant and nonresonant parts $Y_0,Y_1$. With $E_\alpha$ the diagonal energies, define a Hermitian matrix by
$$
 A_{\alpha\gamma}=\frac{(Y_1)_{\alpha\gamma}}{i(E_\alpha-E_\gamma)}
$$
on nonresonant hops and zero elsewhere. Directly,
$$
            J-i[K,F_R+A]=Y_0-i[T,A].                             \tag{B3}
$$
For example a right hop has $J$ entry $i s_x$ and $i[T,F_R]$ entry $i s_x$ times the increase of $F_R$.

All bounds in the following paragraph are for the square root of the expectation of the square divided by $L$, as on the left of (B2).

* Each bond contribution to $Y_0$ has norm bounded by $C(1+R)^2$. It vanishes on all but an exponentially rare set of inputs by §3. It is imaginary Hermitian and has zero mean since $K$ is real. By (B2), $Y_0$ tends to zero in this norm as $R$ increases, uniformly for large $L$.
* Divide the nonresonant parts of the individual summands of $Y$ separately as in the definition of $A$. This is a local operation on each weighted swap, using the six-site energy test. The bare current gives a bounded number of terms per center with norm at most $C/G$. An increment at radius $r$ gives $O(1+r)$ terms per center with operator norm at most $Cr/G$. They are real symmetric and supported within radius $r+5$. Commuting with $T$ costs at most another $C(1+r)$ terms, each a difference of weighted permutations. The rare input condition still holds, since at most one extra specified adjacent swap is applied before the increment test, and the witness blocks may avoid the sites of both swaps. The resulting terms after multiplication by $i$ are imaginary Hermitian of zero mean. Apply (B2) and sum the resulting polynomial times exponentially decreasing bounds in $r$. This bounds $i[T,A]$ by $C/G$, independently of $R$.
* For every **fixed** $R$, $F_R+A$ is a sum of bounded local terms and has variance $O_R(L)$ by clustering, with couplings fixed. No variance estimate uniform as $R\to\infty$ is needed.

Apply the last assertion of [the response calculation](response.md) to (B3), with the negative of $F_R+A$ as generator. Bound the total thermal mass by $\beta$ times the mean square per site, then send $R\to\infty$ after the frequency window has shrunk. This proves the thermal bound. For the trace use the same positive spectral measure argument with weight $2^{-L}/L$ per squared entry instead of the imaginary-time integral. Both full spin spaces dominate the two restrictions in sum, and the commutator on the small frequency window costs at most $\delta\sqrt{\operatorname{Var}(F_R+A)/L}$. The bare current has bounded tracial mean square per site by locality. Taking the same ordered limits proves the first assertion of (B1).
