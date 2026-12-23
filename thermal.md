# An exponentially small upper bound at fixed positive temperature

Take $(V,W,\mu)=(3g/2,g,5g/2)$. There are positive absolute $c,C,g_0$ such that at **every** $g\ge g_0$, $\beta>0$,
$$
             |D_\beta|\le C\min\{1/g,\ e^{-c\beta g}+e^{-cg}\}.        \tag{T}
$$
This bounds the atom of the full hopping model. It leaves a positive error at each finite coupling. We use [the spin reduction and (R3)](response.md), including the same interpretation by upper limits on $4\mid L$.

## 1. Classical defects

Write $\sigma_i=2n_i-1$, $t_i=\sigma_i\sigma_{i+1}$. The diagonal energy up to a constant is $gD/8$ with
$$
 D=\sum_i(7\,1_{t_i=t_{i+1}=1}+1_{t_i=t_{i+1}=-1}),\qquad
 B=\sum_i 1_{t_i=t_{i+1}}.
$$
This follows by splitting the linear term $3\sum_i t_i$ equally between the two adjacent pairs and adding $2\sum_i t_it_{i+1}$ and $2L$. There are four ground configurations, translates of the period-four pattern $++--$. Given $\sigma_1,t_1$ and the defect locations, the configuration is determined. In particular
$$
           D\ge B,\qquad \operatorname{Tr}e^{-uB}\le 4(1+e^{-u})^L,\quad u>0.  \tag{1}
$$

## 2. A local change of basis at the classical energy scale

Here is a direct proof of the estimate needed for (T), motivated by the local prethermalization construction of [Abanin, De Roeck, Ho and Huveneers](https://arxiv.org/abs/1509.05386). We need uniformity for two phase derivatives and a property of the **individual** effective interactions.

Work in either full spin system of (R3), ignoring the additive constant. Resolve each interaction into terms $X_{x,n,p} e^{ip\phi}$, anchored at $x$ on a consecutive arc of length $n\ge1$ extending rightwards, with $p\in\mathbb Z$. Lengths at least $L$ are allowed, with repeated sites interpreted on the ring. Use
$$
 \|X\|_\kappa=\sum_{n,p}e^{\kappa(n+|p|)}\sup_x\|X_{x,n,p}\|_{\rm op}.
$$
The norm refers to a displayed decomposition. All sums below provide such decompositions. Families are number preserving. For short arcs ($n<L/2$) use the local translation rule of the bare interaction. Namely the family at $(x,n)$ is obtained from the same zero-phase, all-positive-bond-sign matrix by conjugating by on-site phases. Their successive ratios along the unwrapped arc are $s_y e^{-i\phi}$, applied to occupation one. The arbitrary common phase cancels by number conservation. Thus diagonal entries are independent of $\phi$ and of the seam. Group opposite harmonics as adjoints for Hermitian families and negative adjoints for anti-Hermitian ones.

For $0<\delta\le1$,
$$
             \|[X,Y]\|_{\kappa-\delta}
                    \le (C/\delta)\|X\|_\kappa\|Y\|_\kappa.            \tag{2}
$$
For lengths $n,m$ take each possible relative start of an overlapping pair once, choosing the least representative in $[1-m,n-1]$ when there is a choice. Assign the commutator to the earlier unwrapped start and length $n+m-1$, summing harmonic indices. At fixed offset each output start fixes both input starts. There are at most $n+m-1$ offsets and the exponential loss absorbs this factor. If the output is short the offset was unique, and the same conjugation works on both subarcs. The adjoint pairing persists by bilinearity. Dividing the loss equally among $j$ brackets gives
$$
        \|(\operatorname{ad} S)^j X/j!\|_{\kappa-\delta}
                        \le (C\|S\|_\kappa/\delta)^j\|X\|_\kappa .   \tag{3}
$$

Let $P$ average $e^{itD}X e^{-itD}$ over $[0,2\pi]$. Apply it to each term individually. The spectrum of $D$ is integral, so each averaged term commutes with $D$. All summands of $D$ commute. Only those meeting the original support act, enlarging the arc by at most two sites on either side. Both $P$ and the map
$$
 S(Y)=\frac{8}{g}\int_0^{2\pi} i(t-\pi)e^{itD}Y e^{-itD}\frac{dt}{2\pi}
$$
respect the short-arc rule because the diagonal conjugations commute. They have norms bounded by $C$ and $C/g$ for $1\le\kappa\le3$, respectively. For Hermitian $Y$, $S$ is anti-Hermitian and $[S,gD/8]=-(1-P)Y$, by the Fourier coefficient $1/k$ at energy difference $k\ne0$.

Start with $gD/8+Z+Y$ where $Z=0$ and $Y$ is the hopping. Conjugate by $\exp S(Y)$, replace $Z$ by $Z+PY$ and take as new remainder
$$
 Y_{\rm new}=(e^{\operatorname{ad} S}-1)(Z+Y)
       -\sum_{j\ge1}\frac{(\operatorname{ad}S)^j}{(j+1)!}(1-P)Y .
$$
Start at $\kappa=3$ with hopping norm $M$ bounded by an absolute constant. If successive remainders halve, then $\|Z\|_\kappa\le2\|P\|_{\max}M$. By (3) and the displayed formula, taking loss $\delta=C_0/g$ with a sufficiently large absolute $C_0$ gives precisely this halving at each step, by induction. After $\lfloor g/C_0\rfloor$ steps at radius at least two the product unitary gives
$$
                 K_*(\phi)=gD/8+Z(\phi)+R(\phi),\qquad
                  \|Z\|_2\le C,\quad \|R\|_2\le Ce^{-cg}.            \tag{4}
$$
Here and below constants may change. The norm controls phase derivatives of orders one and two at any strictly smaller radius.

To apply (R3), the generator $iU^*U'$ at zero must have variance $O(L)$. It is a sum of the individual logarithmic derivatives conjugated by the preceding factors. Each derivative is an integral of conjugates of $S'$ by $\exp(-t S)$ for $0\le t\le1$, by the derivative formula for the exponential. Use radius $7/4$ for $S'$, then (3) with loss $\delta/2$ per conjugation including this integral, increasing $C_0$ if necessary. There are at most $\lfloor g/C_0\rfloor$ conjugations per term. The resulting radius is at least one and the norm finite independently of $L$ for fixed $g$. By clustering in §1 of the reduction, two lengths $n,m$ cost at most $C_{\beta,g} L(n+m+1)$ times the respective coefficient norms in the variance sum, counting intersecting pairs directly and summing the decay for separated ones. This proves the required variance estimate.

## 3. Effective stiffness needs defects

For each short arc let $z_{x,n}$ denote its Hermitian contribution to $Z$ with harmonics summed. It commutes with $D$. Applied to a global classical ground vector it can only give a multiple of that vector. Indeed the complement distinguishes all four phases and commutation keeps the output in the ground space. Consequently every local restriction of a ground pattern is an eigenvector on this arc, with an eigenvalue independent of the twist by the local rule. The second derivative annihilates each such pattern. This argument works for each $\phi$.

On an arc of length at least three, if there is no defect triple wholly inside, the local configuration is one of these restrictions. Shorter arcs need no test. The projection onto remaining patterns is bounded by the sum of the internal defect indicators. Thus as quadratic forms
$$
                \pm Z''(0)\le C B+CL e^{-cL}.                      \tag{5}
$$
Indeed the summed projection for length $n$ is bounded by $nB$ and the differentiated norms are summable with this weight. Long arcs cost at most the displayed exponential tail.

For $Z(0)$ write each short term as its diagonal value on good patterns (zero elsewhere) plus an operator supported within the bad-pattern subspace. The latter obeys the same bound as in (5). For a configuration with $B>0$, at each length $n$ exclude starts whose arc extended by four sites on either side contains a defect triple. At most $(n+8)B$ starts are excluded. Along each remaining run of starts the configuration agrees with a translate of the classical period-four pattern, so the sum of diagonal values differs from the run length times their period average by at most eight times the term norm. There are at most $(n+8)B$ runs. For $B=0$ the period average is exact on the ring. Summing also over excluded starts and adding the tail gives, with $e_L$ the sum of the short-arc period averages times $L$,
$$
               \pm (Z(0)-e_L I)\le C B+CL e^{-cL}.                 \tag{6}
$$
The short-arc rule ensures that these averages do not depend on the position of the seam.

Put $b=\langle B\rangle_*/L$ and $\epsilon=e^{-cg}+e^{-cL}$ with small enough $c$. The mean energy is at least $e_L+gLb/16-CL\epsilon$ for large $g$, while the energy of a classical ground vector is at most $e_L+CL\epsilon$. The Gibbs variational principle and the entropy bound relative to $e^{-uB}/\operatorname{Tr}e^{-uB}$ give
$$
     \beta gb/16\le 2C\beta\epsilon+S(\rho_*)/L
       \le 2C\beta\epsilon+u b+\log(1+e^{-u})+(\log 4)/L .
$$
Take $u=\beta g/32$. For $\beta g\ge1$ this gives $\limsup b\le C(e^{-c\beta g}+e^{-cg})$ and for $\beta g<1$ the same follows by increasing $C$. Equations (4), (5) and (R3) now give the exponential bound.

## 4. A bound uniform down to infinite temperature

Let $T$ denote the hopping with the Hamiltonian sign and set $p(a)=L^{-1}\log\operatorname{Tr}e^{-\beta(gD/8+aT)}$. Convexity, $p'(0)=0$ and $K''(0)=-T$ give
$$
        \langle -T\rangle/L=p'(1)/\beta\le (p(2)-p(0))/\beta .
$$
Partition the hopping bonds by start modulo four. By convexity in the matrix, $p(2)$ is at most the average of four pressures with hopping strength eight on a single class. Fix the outside occupations for one class. The dimers then decouple since different dimers are beyond interaction range. In each dimer only the two one-particle states mix. If their classical energies differ, the gap is at least $g/8$ and each eigenvalue shifts by at most $512/g$, by the two-by-two formula. If equal, the one-particle partition sum is multiplied by $\cosh(8\beta)$. This can be charged only to configurations where that dimer has one particle.

A resonant one-particle dimer requires a defect in the six-site neighborhood from two sites before to two after the dimer. Otherwise its neighborhood agrees with a global classical ground state and changing the dimer would have to produce a different ground state agreeing elsewhere. This is impossible on sufficiently large rings. Each defect is counted at most six times. Summing over the fixed occupations, the ratio of modified to classical partition functions is therefore at most
$$
          \exp(512\beta L/g)\ \mathbb E_0 \exp(aB),
        \qquad a=6\log\cosh(8\beta)\le C\min(\beta^2,\beta).
$$
For $u=\beta g/16$ and $g$ sufficiently large, $a\le u$. By convexity of the log moment, (1) and the four classical ground states,
$$
       L^{-1}\log\mathbb E_0 e^{aB}
       \le (a/u)L^{-1}\log\mathbb E_0 e^{uB}
       \le (a/u)\log(1+e^{-u})\le C\beta/g.
$$
This gives the remaining assertion of (T) by (R3) with the identity transformation.
