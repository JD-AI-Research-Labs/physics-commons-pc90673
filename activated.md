# An activated bound with no temperature-independent remainder

Use [the response estimate](response.md) and the notation and classical model in [thermal.md](thermal.md). We improve (T) to
$$
 \boxed{\quad |D_\beta|\le C\min\{1/g,\ e^{-\beta(g/8-C_1)}\},
 \qquad (V,W,\mu)=(3g/2,g,5g/2),\quad g\ge g_0,\quad\beta>0 .\quad}     \tag{A1}
$$
Here $C,C_1,g_0$ are absolute positive constants, with $g_0>8C_1$. In particular at each sufficiently large **fixed** coupling the upper bound tends to zero exponentially in inverse temperature. The statement concerns the same ordered limits as (R3). It does not show vanishing at a fixed positive temperature.

It suffices to replace the full energy-resonance condition on $Z$ in (4) of the thermal proof by the weaker condition actually needed in (5)–(6). Each short term should be diagonal on every restriction of a classical ground configuration. We can then eliminate the remaining local columns to arbitrarily high accuracy. The key estimate is (A4). The energy denominator pays for the number of defects, while a cancellation over translations pays for long stretches of a different ground pattern.

## 1. Local decomposition and the inverse commutator

All constructions are on finite rings with $4\mid L$ and in each full spin system separately. Put $H_0=gD/8$ with the nonnegative integer $D$ of the thermal proof. Use the same arc and harmonic decompositions, the short-arc translation and gauge rule, and the same assignment of commutators to unwrapped arcs as in §2 there. Replace the coefficient norm by
$$
 |M|_1=\max\{\max_j\sum_i |M_{ij}|,\ \max_i\sum_j|M_{ij}|\}
$$
in the occupation basis. This norm is submultiplicative, unchanged by adjoints, tensoring with identities and diagonal phase conjugations, and dominates the operator norm. Write $\|X\|_\kappa$ for the resulting interaction norm and
$$
 \|X\|_\kappa^{(1)}=\sum_{n,p} n e^{\kappa(n+|p|)}\sup_x|X_{x,n,p}|_1.
$$
Thus the commutator and exponential estimates (2)–(3) there remain valid. We use $1\le\kappa\le3$ and losses at most one. A short arc has length $<L/2$.

Call a word **good** if it is the restriction of one of the four period-four patterns. For length at least two its first two bits determine the entire good word. A short interaction is called diagonal on good words if each such basis vector is an eigenvector, including the possibility of eigenvalue zero. For a family satisfying this at every phase, each harmonic has the same property by Fourier extraction. The local gauge rule implies that the diagonal values are independent of the seam and the phase. In particular every nonzero harmonic vanishes on the good words.

Split a Hermitian family $X=\mathcal P X+\mathcal Q X$ as operators, with adjoint pairing between opposite harmonics. For a term of length $n$ whose padded length $n+4$ is still short, extend the arc by two sites at either end and tensor the matrix with the identity there. For each of its four good words $\alpha$, retain in $\mathcal Q$ every off-diagonal entry in column $\alpha$ and the corresponding reverse entries. These retained entries join $\alpha$ to words $u\ne\alpha$ equal to $\alpha$ on both two-site buffers. Thus $u$ cannot be good and cannot be paired to a second good word. Take $\mathcal P$ to be the rest of the padded matrix, diagonal on good words. When $n+4\ge L/2$, assign the full term to $\mathcal P$ on an arc of length $n+4$ with the same padding, so it is counted as long. Lengths above the circumference merely label the support, with no duplication of spins. All these operations preserve number, the local rule on short arcs, and adjoint pairing. Deleting entries is contractive in $|\cdot|_1$, so
$$
               \|\mathcal P X\|_\kappa+\|\mathcal Q X\|_\kappa
                         \le C\|X\|_\kappa .                         \tag{A2}
$$

Let $Y$ consist only of the retained types of entries on short arcs with these buffers. On each such arc let $d(u)$ be the sum of the defect weights $7,1$ of $D$ counting triples wholly inside $u$, and $b(u)$ the unweighted count. Then $d(u)\ge b(u)\ge1$. Since the two buffers are unchanged, the increase of $D$ from $\alpha$ to $u$ is exactly $d(u)$ for any exterior, including exteriors with defects. On the same arc form $S$ by setting
$$
 S_{u\alpha}=\frac{8Y_{u\alpha}}{g\,d(u)},\qquad
 S_{\alpha u}=-\frac{8Y_{\alpha u}}{g\,d(u)} .
$$
Here and in column calculations we suppress the arc and harmonic labels. Thus $S$ is anti-Hermitian as a family and obeys the local rule. We have
$$
 [S,H_0]=-Y,\qquad
 \|S\|_\kappa\le 8\|Y\|_\kappa/g,\qquad
 \sum_u b(u)|S_{u\alpha}|\le 8|Y_{x,n,p}|_1/g                        \tag{A3}
$$
in the last estimate for each arc, harmonic and good column.

## 2. A commutator estimate without loss of radius

Suppose $Z$ is a Hermitian family diagonal on good words on every short arc. Then
$$
     \|\mathcal Q [S,Z]\|_\kappa
               \le (C/g)\,\|Y\|_\kappa\,\|Z\|_\kappa^{(1)}.           \tag{A4}
$$
Only outputs still short after padding contribute, so consider fixed input lengths $n,m$ of $S,Z$ and fixed harmonics $p,q$. For overlapping placements in which the $Z$ arc is not contained in the $S$ arc, there are at most $2m$ relative starts. The ordinary product bound, (A2)–(A3) and the fact that a fixed relative start determines both input starts from the output start suffice.

For the other placements we have $m\le n$. They **all** have the same output arc of length $n+m-1$ starting at the $S$ start, before the final two-site padding on either side. Add those placements before taking the norm. On a good column of the output the initial word on the $S$ arc is a fixed $\alpha$. Suppress unused sites. Write $Z_j$ for the $Z$ matrix on the length-$m$ subarc at position $j$ and $z_j(\alpha)$ for its value on the restriction of $\alpha$. The summed column is
$$
        \sum_u S_{u\alpha}
             \sum_{j=1}^{n-m+1}\big(z_j(\alpha)I-Z_j\big)|u\rangle .
$$
Write $M=\sup_x |Z_{x,m,q}|_1$. For a fixed $u$ the number of starts for which the restriction of $u$ is bad is at most $m b(u)$, by the internal-triple test. Each costs at most $2M$ in column sum.

For the remaining starts, group them into runs on which the restrictions of $u$ come from a single translate of the ground pattern. To ensure this also for $m=1,2$, one may discard all starts whose length-$m$ interval extended by two sites on either side **within** the $S$ arc meets a defect triple. This discards at most $(m+6)b(u)$ starts, charged as above, and leaves at most $1+(m+6)b(u)$ runs. Indeed on a consecutive stretch free of such triples the bits satisfy $\sigma_{i+2}=-\sigma_i$. On a run each summand is a scalar times the same vector $|u\rangle$. The scalar is the difference of two translates of the same four-periodic list of diagonal values by the short-arc rule. The sum has modulus at most $8M$, even if the run crosses the seam. Since $b(u)\ge1$, the inner vector has column sum at most $C m b(u) M$. Equation (A3) now gives the claimed cost for the good column.

For the retained matrix one needs only those four columns and their reverse entries. The latter obey the same bound by using the adjoint harmonics $-p,-q$. This controls both row and column sums up to an absolute factor. The output length including padding is $n+m+3$ and $|p+q|\le |p|+|q|$. Summing the resulting bounds proves (A4).

## 3. Uniform control of all finite iterations

Split the bare hopping by (A2) as $Z_0+Y_0$ with $Z_0=\mathcal P T$ and $Y_0=\mathcal Q T$. At step $j$ the current Hamiltonian is $H_0+Z_j+Y_j$. Choose $S_j$ by (A3) for $Y_j$. Conjugate by $\exp S_j$. With $\operatorname{ad} S(X)=[S,X]$, the result is $H_0+Z_j+X_j$, where
$$
 X_j=(e^{\operatorname{ad} S_j}-1)(Z_j+Y_j)
      -\sum_{k\ge1}\frac{(\operatorname{ad} S_j)^k}{(k+1)!}Y_j .
$$
Set $Z_{j+1}=Z_j+\mathcal P X_j$ and $Y_{j+1}=\mathcal Q X_j$. The retained terms already have buffers, so (A3) is used directly on them. All families continue to obey the support, adjoint, gauge and translation rules. In particular every new short term added to $Z$ is diagonal on good words.

Take $\kappa_0=3$, $\delta_j=1/[4(j+1)^2]$ and $\kappa_{j+1}=\kappa_j-\delta_j$, leaving every radius above two. Put $y_j=\|Y_j\|_{\kappa_j}$, $z_j=\|Z_j\|_{\kappa_j}^{(1)}$. If $C y_j/(g\delta_j)$ is sufficiently small, the exponential series at intermediate loss $\delta_j/2$ gives
$$
\begin{aligned}
 \|X_j\|_{\kappa_j-\delta_j/2}
    &\le C\frac{y_j}{g\delta_j}(z_j+y_j),\\
 \|X_j-[S_j,Z_j]\|_{\kappa_j-\delta_j/2}
    &\le C\left[\frac{y_j^2}{g\delta_j}
                 +\frac{y_j^2 z_j}{g^2\delta_j^2}\right].
\end{aligned}
$$
Indeed in the second line the terms involving $Z_j$ have at least two brackets and those involving $Y_j$ at least one. Applying (A2) and (A4), and using the other half of the loss to pay for the length factor in the new $Z$ terms, we obtain
$$
\begin{aligned}
 y_{j+1}&\le C\left[\frac{z_j}{g}+
                    \frac{y_j}{g\delta_j}+
                    \frac{y_j z_j}{g^2\delta_j^2}\right]y_j,\\
 z_{j+1}&\le z_j+C\frac{y_j(z_j+y_j)}{g\delta_j^2}.
\end{aligned}                                                       \tag{A5}
$$
Take an absolute $M\ge1$ bounding the starting $y_0,z_0$ for both spin systems. For large enough absolute $g_0$, induction gives
$$
            y_j\le M2^{-j},\qquad z_j\le 2M
                   \quad(g\ge g_0,\ j\ge0).
$$
Indeed under these bounds the series smallness condition holds and the coefficient in the first line of (A5) is at most $1/2$. The total of the increments in the second line is at most $C M^2 g^{-1}\sum_{j\ge0}2^{-j}(j+1)^4\le M$ by increasing $g_0$.

For any finite $J$ the product unitary up to that step is admissible in (R3). To see this, $\|S_j'\|_{7/4}\le C M2^{-j}/g$ by the spare radius for the phase derivative. Each term in the logarithmic derivative is an integral of such a derivative conjugated first by a partial exponential of $S_j$, then by the earlier exponentials. Use (3) of the thermal proof with loss $\delta_i$ for the conjugation by the factor of index $i\le j$. Its norm multiplier is at most $(1-C M2^{-i}/(g\delta_i))^{-1}$. These multipliers have bounded product after increasing $g_0$, and $7/4-\sum_i\delta_i>1$. Thus the logarithmic derivative has bounded interaction norm at radius one. The variance bound $O(L)$ follows as in §2 of the thermal proof. The expansions and two phase derivatives are well defined on finite rings by the absolute sums with spare radius.

## 4. Thermal estimate

After $J$ steps we have
$$
 K_{*,J}=H_0+Z_J+Y_J,\qquad
 \|Z_J\|_2^{(1)}\le2M,\quad \|Y_J\|_2\le M2^{-J}.
$$
The short terms of $Z_J$ are diagonal on good words with phase-independent eigenvalues, so their phase derivatives annihilate those words. This is precisely what the defect bounds (5) and (6) of the thermal proof use after the ground-vector argument. They apply uniformly in $J$, including the exponential tail for arcs of length at least $L/2$. Both $Y_J$ and its second phase derivative in operator norm are at most $C L 2^{-J}$. For a fixed $J$ and either spin system let $b_{L,J}=\langle B\rangle_{*,J}/L$, with $B$ counting defect triples as in the thermal proof. Retaining the full coefficient $g/8$ from $H_0$ and subtracting the constant $C_1$ from the defect cost in (6), the Gibbs variational inequality against one ground vector gives
$$
 \beta (g/8-C_1)b_{L,J}
 \le C\beta (2^{-J}+e^{-cL})+u b_{L,J}
              +\log(1+e^{-u})+(\log 4)/L
$$
for all $u>0$, by the same entropy bound as in §3 there. For $u=\beta (g/8-C_1)-1>0$ the two coefficients of $b_{L,J}$ differ by one. Thus
$$
 b_*:=\limsup_{J\to\infty}\limsup_{4\mid L,\ L\to\infty}
                \max_\pm b_{L,J}\le e^{1-\beta(g/8-C_1)} .           \tag{A6}
$$
When the indicated $u$ is nonpositive the right side is at least one, so (A6) still holds. By (5) there and (R3) the stiffness is at most $C b_*$ in absolute value. Indeed at each fixed $J$ the second derivative of the transformed Hamiltonian divided by $L$ costs at most $C(b_{L,J}+e^{-cL}+2^{-J})$ in absolute expectation. The constants are independent of $J$, which we send to infinity only after all limits in (R3). Together with §4 of the thermal proof this proves (A1). No infinite product of finite-volume unitaries is required.
