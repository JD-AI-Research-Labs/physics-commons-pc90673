# Existence of the ring and time limits

Here is a direct complement to [the response bound](response.md). Both limits in the definition of the thermal Drude weight exist at any fixed real couplings and $0<\beta<\infty$, with no divisibility restriction on $L$. The same holds for the time average with the normalized trace in milestone 1. This justifies using a subsequence for upper bounds. The argument works in the two full spin systems of §1 there and controls the parity restriction **after** the sum over current pairs.

Use $K=K_\pm(0)$ and denote the spin current by $J=\sum_x j_x$, including the seam sign. Write $J(z)=e^{izK}Je^{-izK}$, with $z$ in a fixed compact subset of $\mathbb C$. The commutator series in §1 of the response bound works uniformly here, with $|z|$ replacing the length of imaginary time. Thus each $j_x(z)$ is uniformly bounded and has approximations on intervals of radius $r$ with errors $O_m((1+r)^{-m})$ for every $m$. The approximation obtained by evolving on that interval alone has this property since a differing term in the series must reach the boundary. At $\beta=0$ the state is the normalized trace, with exact factorization on disjoint supports. All $j_x(z)$ and their adjoints are centered, by reality at zero time and invariance under the evolution.

## 1. Removing parity after spatial summation

Any ordered product of two total currents at such times, including adjoints, has expectation $O(L)$ by summable clustering of the local terms. For four total currents the corresponding bound is $O(L^2)$. In fact, for a tuple of four bond starts let $r$ be the largest of the four distances to the nearest other start in the tuple. The expectation of the corresponding product of bond currents is $O_m((1+r)^{-m})$. For large $r$ truncate the four terms to radius $\lfloor r/5\rfloor$. The most isolated factor now commutes past the others, which lie in a single complementary interval separated from it by distance at least $r/2$ up to rounding. Apply clustering and use the small mean of the truncated isolated factor. The number of tuples with $r\le R$ is at most $CL^2(1+R)^3$. Indeed joining starts at distance at most $R$ gives at most two connected components, each with a spanning tree. Choose one root position per component and successive displacements along the trees. Summing with $m>4$ gives the bound.

Set $O=J(z)J/L$, so $\langle O^* O\rangle=O(1)$. With $X_x,Y_x,P$ as in the response bound we have
$$
          \langle Y_x O P\rangle=-\langle X_x O X_x P\rangle
$$
by cyclicity. Also $\|X_xJ(z)X_x-J(z)\|=O(1)$ by summing the local approximation errors away from $x$. Hence
$$
           |\langle (X_x O X_x-O)P\rangle|\le C L^{-1/2}.
$$
Indeed expand each conjugated current as the original plus a bounded error. Use Cauchy–Schwarz for the terms with one remaining current, its second-moment bound and $[K,P]=0$. Averaging the cyclic identity over $x$ and replacing the average of $Y_x$ by the identity on the left costs $O(L^{-1/2})$ by Cauchy–Schwarz, since the centered average has variance $O(L^{-1})$ in either adjoint order by clustering. It follows that
$$
                         \langle O P\rangle=O(L^{-1/2}).
$$
Thus the conditional expectations in both parity sectors differ from the full-spin expectation by $o(1)$, using also $\langle P\rangle=o(1)$ and $\langle O\rangle=O(1)$.

These estimates include the normalized trace, for which $Y_x=I$ and the two parity probabilities are exactly equal.

## 2. Passing the limits

The full-spin expectation of $O$ has a common limit for the two seam signs, locally uniformly in $z$. First truncate the distance between bond starts to a fixed bound, with uniformly small tail by summable clustering. For each fixed displacement approximate both observables on fixed intervals with arbitrarily small error. Away from the seam these approximations are translates of the same local operators. Their expectation can be compared uniformly with that in an open interval containing their supports with a large buffer on both sides. To see this, turn off the finitely many interactions crossing the interval boundaries by linear interpolation. The derivative of the expectation of the fixed local product is an integral of connected imaginary-time correlations with the removed terms. The estimates in §1 of the response bound are uniform along the interpolation, so the error tends to zero with the buffer. With the crossing terms removed, the state factors and the interval expectation is independent of the exterior. The fraction of starts too close to the seam for this comparison tends to zero at each fixed buffer. This gives the common limit by the Cauchy criterion.

The physical expectation of $O$ is a convex combination of the two relevant conditional expectations, hence has the same limit. By translation invariance in the fermion problem it equals the spatially summed current correlation in the question. Local uniformity now permits integration in imaginary time and on each bounded real-time interval. After the imaginary-time integration the limit is continuous and positive definite, by the finite-volume spectral formula in §2 of the response bound. By Bochner's theorem it is the Fourier transform of a finite positive measure. Time averaging and dominated convergence give precisely its mass at zero, proving the claimed existence.

For the tracial limit the same proof at $\beta=0$ uses real time only and omits the imaginary-time integration. The positive measure at finite $L$ then gives each matrix element weight $2^{-L}|J_{ij}|^2/L$ at frequency $E_i-E_j$.

In fact for fixed $\beta>0$ the thermal result is $\beta$ times the time average in the **same Gibbs state** without the imaginary-time integration. Indeed both real-time functions are limits of Fourier transforms of finite positive measures. The finite-ring measures converge weakly by the continuity theorem, since the functions converge also at zero and the limits are continuous. In finite volume imaginary-time integration multiplies the measure by the continuous function $\int_0^\beta e^{u\omega}\,du$. Testing with continuous compactly supported functions passes this relation to the two limiting measures, and at the zero atom the multiplier is $\beta$.
