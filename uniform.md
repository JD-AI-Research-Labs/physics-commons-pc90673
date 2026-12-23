# A thermal prefactor and a power gain uniform in temperature

On the ray $(V,W,\mu)=(3g/2,g,5g/2)$ there are absolute constants $C,c,\eta,g_0>0$ such that
$$
          |D_\beta|\le C\beta\,g^{-\eta}e^{-c\beta g}
                         \qquad(g\ge g_0,\ \beta>0).                \tag{U1}
$$
In particular $\sup_{\beta>0}(g+\beta^{-1})|D_\beta|=O(g^{-\eta})$. We give the activated estimate with the thermal prefactor separately before combining it with the [bound from fixed cuts](barriers.md). We do not obtain zero at fixed parameters.

## 1. Local phase derivatives in the Duhamel form

Work after any finite number $J$ of steps in [the activated construction](activated.md), in the full spin system of either sign. Denote the transformed Hamiltonian at zero phase by $K_*$ and its Gibbs expectation by $\langle\cdot\rangle_*$. Put $b_{L,J}=\langle B\rangle_*/L$ for the defect density. We prove
$$
        |D_\beta|\le C\beta\limsup_{J\to\infty}
                \max_\pm\limsup_{4\mid L,\ L\to\infty} b_{L,J}.    \tag{U2}
$$
By (A6) this gives $|D_\beta|\le C\beta e^{-\beta(g/8-C_1)}$, in particular $|D_\beta|\le C\beta e^{-c_0\beta g}$ for some absolute $c_0>0$.

For a family of operators indexed by a site use the norm
$$
              \|A\|_{\rm av}^2=L^{-1}\sum_x\langle A_x^*A_x\rangle_*.
$$
Write $z_{x,n}$ for the zero-phase term of $Z_J$ of length $n$ at start $x$ and $a_n$ for an upper bound on its norm obtained by summing the suprema of coefficient norms over harmonics. Then $\sum_n e^{2n} a_n\le C$ uniformly in $J,L$. For a short term the commutator with any diagonal operator on the arc vanishes on all good words. Consequently
$$
      \big\|([K_*,n_x])_x\big\|_{\rm av}
            \le C\left(\sqrt{b_{L,J}}+2^{-J}+e^{-cL}\right).       \tag{U3}
$$
Indeed the classical part commutes. For length $n<L/2$ and fixed offset of $x$ in the arc, the squared commutator norm in the state is at most $4a_n^2$ times the probability of a bad word. Its average over starts is at most $4a_n^2 n b_{L,J}$ by the internal-triple test. Sum the norms over at most $n$ offsets and then over lengths. The long terms cost at most $\sum_{n\ge L/2}2n a_n$ in this argument by the ordinary operator norm. The remainder costs $C2^{-J}$ in the same way by its interaction norm.

Put $Q_{x,n}=\sum_{j=0}^{n-1} j\,n_{x+j}$ on a short arc. By the local phase rule the second derivative of that term equals
$$
                    -[Q_{x,n},[Q_{x,n},z_{x,n}]] .
$$
For Hermitian $Q,z$ use the Duhamel estimate
$$
 |\langle [Q,[Q,z]]\rangle_*|
 \le\beta\langle [K_*,Q]^*[K_*,Q]\rangle_*^{1/2}
          \langle [Q,z]^*[Q,z]\rangle_*^{1/2}.
$$
Indeed use $B_0=[Q,z]$ and integrate the derivative of
$\langle e^{uK_*} Q e^{-uK_*} B_0\rangle_*$ from $0$ to $\beta$. The result is $-\langle[Q,B_0]\rangle_*$. Apply Cauchy–Schwarz to the resulting integral in the positive Duhamel form. In the energy basis its weights are $\beta$ times the logarithmic means of the Gibbs probabilities, bounded by $\beta$ times their arithmetic means. Both commutators are anti-Hermitian, so the two adjoint orders have identical squares in norm.

Average the bound over $x$ by Cauchy–Schwarz. For $Q=Q_{x,n}$ the first norm is at most $n^2$ times (U3), by summing over shifts, and the second is at most $2n^2a_n\sqrt{n b_{L,J}}$ by the good-word property. Summing over short lengths, including the ordinary bounds on the second derivatives of long terms and of the remainder, gives
$$
  L^{-1}|\langle K_{*,J}''(0)\rangle_*|
   \le C\beta \sqrt{b_{L,J}}\left(\sqrt{b_{L,J}}+2^{-J}+e^{-cL}\right)
              +C(2^{-J}+e^{-cL}).
$$
Apply [(R3)](response.md) for each fixed $J$ and then let $J\to\infty$ at fixed $g,\beta$. This proves (U2).

## 2. Temperature dependence of the cut estimate

Write $t=\beta g$. We show that for some absolute $\delta>0$,
$$
            |D_\beta|\le C\beta\,g^{-2} e^{C(1+t)}
               \qquad (0<t\le\delta\log g,\ g\ge g_0).             \tag{U4}
$$
We track the constants in [the cut argument](barriers.md) in the original spin system. Only the word probabilities and clustering in (B2) need quantitative control, since the variance of the generator is used at fixed couplings and fixed truncation.

First, the clustering estimate used in [the response calculation](response.md) has the form $C\exp(-\sqrt{r/\xi})$ with $\xi\le e^{C(1+t)}$. Indeed apply [Kimura and Kuwahara, (8) and Theorem 1, (18)](https://arxiv.org/pdf/2403.11431#page=6) to the folded Hamiltonian divided by $g$ at inverse temperature $t$. The local strength, range and local dimension are then uniformly bounded. In their convention one changes the sign and adds constants on each interaction to ensure positivity, which leaves the Gibbs state unchanged.

Second, for every seven-site product $X$ of on-site flips the bound
$$
              \|e^{-\beta K/2}X e^{\beta K/2}\|\le e^{C(1+t)}
$$
holds throughout this range. Write $K=H_0+T$ up to a constant with $H_0=gD/8$ diagonal. For $0\le s\le\beta/2$ put
$$
       A(s)=e^{sH_0} e^{-sK} X e^{sK} e^{-sH_0}.
$$
Then $A'=[A,T_s]$, $T_s=e^{sH_0}T e^{-sH_0}$. Each bond in $T_s$ has support on at most six consecutive sites and norm at most $e^{Ct}$, since only commuting diagonal terms meeting the bond act. The iterated integral with $k$ brackets has at most $C^k k!$ choices of overlapping bonds, by growing the supporting arc from seven sites by at most five per bracket. Its integration volume is $s^k/k!$. Restoring conjugation by $e^{-s H_0}$ on each resulting term costs at most $e^{Ct(k+1)}$ because only $O(k+1)$ diagonal terms meet that arc. The resulting bound is
$$
                   e^{Ct}\sum_{k\ge0}(C\beta e^{Ct})^k .
$$
For sufficiently small absolute $\delta$ and large $g_0$ it proves the assertion. Consequently the seven-site conditional lower bound in §2 of the cut argument is at least $e^{-C(1+t)}$.

With $q=e^{-C_2(1+t)}$ for a sufficiently large $C_2$, every rare-event estimate there, including after the specified swaps, now costs at most an absolute polynomial in $1+r$ times $e^{-qr}$ at radius $r$. The disjoint block tests lose only a constant number of blocks and an absolute fraction of the interval. For (B2) use this estimate and Cauchy–Schwarz at all distances. At distances beyond the support diameters also use clustering, bounding the minimum by the geometric mean. Summing over separations then costs at most $C(1+r+\xi)$ times a polynomial in $1+r$ and $e^{-qr/2}$, apart from the squared operator bounds. Here the factor $\xi$ follows by summing $\exp(-\tfrac12\sqrt{r'/\xi})$ over interval separations $r'\ge0$, taking $\xi\ge1$.

After taking square roots the additional polynomial factors from the number of local terms and commutators in (B3) still have absolute degree. For each fixed integer $k\ge0$,
$$
            \sum_{r\ge0}(1+r)^k e^{-qr/4}
                       \le C_k q^{-k-1}\le e^{C_k'(1+t)}.
$$
Thus the norm of the off-resonant correction in (B3) is bounded by $e^{C(1+t)}/g$, since the nonzero energy gap is at least $g/2$ on the ray. The resonant error still vanishes as its truncation tends to infinity at each fixed $g,\beta$. Squaring and using the thermal factor as in (B1) proves (U4).

Finally decrease $\delta$ so that $(C+c_0/2)\delta\le1$ for the constant in (U4). In its range (U4) is at most $C\beta g^{-1} e^{-c_0t/2}$. For $t\ge\delta\log g$ the consequence of (U2) is at most $C\beta g^{-c_0\delta/2}e^{-c_0t/2}$. This proves (U1).
