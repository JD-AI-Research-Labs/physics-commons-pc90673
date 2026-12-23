# Bounds on the thermal atom by a change of gauge

Use the model of [PC-90673](https://github.com/OpenRSI-Foundation/physics-commons/issues/5279). All comparisons in this note are at fixed real couplings and fixed $0<\beta<\infty$ as the ring length $L$ goes to infinity. We work with sequential upper limits, so we need no presumption of existence in the definition. For bounds on a thermodynamic limit it suffices to take $4\mid L$. Our arguments for rings with a period-four ground pattern below use that subsequence.

We give the reduction in detail to account for the order of limits, spin boundary signs and the zero-frequency weight. The thermal convention is also discussed in [Mastropietro and Porta](https://arxiv.org/abs/1710.11621).

## 1. Static estimates on the spin ring

In the ordered occupation basis, the periodic spinless fermion Hamiltonian including $-\mu N$ splits into two number-parity sectors of hard-core spin hopping. For a right hop put $b_x=|01\rangle\langle10|$ on sites $x,x+1$. The spin Hamiltonians on the **full** spin spaces are
$$
 K_\pm(\phi)=D_0-\sum_x s_x(e^{-i\phi} b_x+e^{i\phi} b_x^*),
 \qquad
 D_0=V\sum n_x n_{x+1}+W\sum n_xn_{x+2}-\mu\sum n_x .
$$
Here $s_x=1$ except on the closing bond with $s_L=\pm1$. The fermion boundary sign is $(-1)^{N-1}$ by moving the particle past the other occupied sites. Thus take the odd sector of $+$ and the even sector of $-$. The same signs apply to the currents. The derivative $K_\pm'(0)$ is the total current $J_\pm$ in this convention. The chemical potential has no effect on evolution of number-preserving observables.

For either full spin system put $K=K_\pm(0)$ and denote the normalized Gibbs expectation by $\langle\cdot\rangle$. We use the finite-chain clustering bound of [Kimura and Kuwahara, Theorem 1, (18)](https://arxiv.org/pdf/2403.11431#page=6). For finite-range interactions it bounds the connected correlation of two unit-norm operators on separated intervals at distance $r$ by $C\exp(-c\sqrt r)$, independently of interval size. One may fold the ring into a chain of pairs, starting the fold at one of the two test intervals and proceeding outwards on both sides. More precisely choose a reflection of the lattice reversing the first interval about its midpoint. Group its one- or two-element orbits in order of distance from that midpoint, padding fixed points by inert spins if needed. The separation in the folded chain is at least the original distance minus two sites. The interaction range and local norms are uniformly bounded. This works also for intervals growing with $L$. Translation invariance of the interaction is unnecessary. The constants can be chosen uniformly for bounded $|\beta V|,|\beta W|,|\beta\mu|,\beta$, by putting these parameters into the interaction at inverse temperature one.

We record two consequences. For a bounded operator on a fixed interval its conjugation $e^{uK}Oe^{-uK}$ for $|u|\le\beta$ has a uniform norm bound and an approximation on the neighborhood of radius $r$ with error smaller than any inverse power of $r$. Indeed in the nested commutator series each extension of the supporting arc has boundedly many choices of interaction and adds at most a fixed number of sites. With $j$ extensions the other steps have at most $C(j+1)$ choices each, including after the arc covers the ring. Thus the sum of the norm bounds with $j$ extensions is at most
$$
                \|O\|\,(C\beta)^j e^{C\beta(j+1)}/j!
$$
by summing over the positions of the extensions, with $C$ depending also on the starting support and interaction strengths. This estimate, also used in [Kuang, §1](https://github.com/fykuang02/PC-90673/blob/v1/README.md), gives the claimed approximation. Consequently imaginary-time correlations of local observables also cluster faster than any power, using neighborhoods of radius one third of the separation.

First, the two parity probabilities in either full spin system tend to $1/2$. For the parity $P=(-1)^N$, let $X_x$ be a spin flip at $x$ and put $Y_x=e^{\beta K}X_x e^{-\beta K}X_x$. By cyclicity,
$$
              \langle Y_x\rangle=1,\qquad
              \langle Y_x P\rangle=-\langle P\rangle .
$$
Clustering and the preceding approximation bound the centered variance of $L^{-1}\sum_xY_x$ by $O(1/L)$. Cauchy–Schwarz against $P$ proves the assertion. This argument uses clustering only in full spin spaces.

Second, for $\mathcal F(\phi)=-\beta^{-1}\log\operatorname{Tr}\exp(-\beta K_\pm(\phi))$,
$$
                           \mathcal F''(0)/L\longrightarrow0.       \tag{R1}
$$
To verify this, allow a separate phase at each bond. By on-site diagonal unitary rotations the free energy depends only on the sum of the phases. Its Hessian therefore has all entries equal. Pick two bonds at separation $\lfloor L/2\rfloor$. Their mixed derivative is minus the integral over $0\le u\le\beta$ of the connected correlation of one bond current at imaginary time and the other at time zero, by differentiating the exponential under the trace. It vanishes faster than any power by the above estimates. The uniform phase second derivative is $L^2$ times that entry, proving (R1).

## 2. A variational bound that survives the order of limits

For Hermitian $B$ define a positive even measure $\mathfrak m_B$ by putting at frequency $E_i-E_j$ the mass
$$
       \frac1L |B_{ij}|^2\int_0^\beta p_i e^{u(E_i-E_j)}\,du,
           \qquad p_i=\frac{e^{-\beta E_i}}{\sum_j e^{-\beta E_j}},
$$
in an eigenbasis of $K$. Write $\|\cdot\|_{\rm th}$ for the square root of the total mass. Symmetry follows by interchanging $i,j$. The logarithmic mean is at most the arithmetic mean, giving $\|B\|_{\rm th}^2\le\beta\langle B^2\rangle/L$. In the fermionic system the expression in the question before time averaging is the Fourier transform of this measure for the total current, by translation invariance. The finite-time average inserts $\sin(T\omega)/(T\omega)$ with value one at zero. After parity restriction, positive spectral weights of the physical current on any set are bounded by the sum of the weights on the two full spin spaces times their respective partition-function ratios $Z_\pm/Z_{\rm ferm}$. By §1,
$$
                     (Z_++Z_-)/Z_{\rm ferm}\longrightarrow 2.
$$
This bounded domination, used only for positive measures, suffices.

Suppose $U(\phi)$ is a twice differentiable unitary family and set
$$
                  K_*(\phi)=U(\phi) K_\pm(\phi) U(\phi)^*.
$$
Suppose also that $A=iU(0)^*U'(0)$ has variance $O(L)$ in the original spin state. The constants here may depend on all fixed couplings and on the chosen family. The transformed derivative, pulled back by $U(0)$, is
$$
                  B=J_\pm+i[K,A].
$$
It has zero mean by reality of the original Hamiltonian and stationarity. Differentiating the unchanged free energy and using (R1) yields
$$
                 \|B\|_{\rm th}^2=
                 \frac{\langle K_*''(0)\rangle_*}{L}+o(1),          \tag{R2}
$$
where the star denotes the Gibbs state of $K_*(0)$. This also applies with $U=1$, giving total current mass bounded by $1+o(1)$ per full spin system.

On $|\omega|\le\delta$, the norm of the commutator term is at most $\delta\sqrt{\beta\operatorname{Var}(A)/L}$ by the spectral formula after centering $A$. Use the triangle inequality there. Outside the interval the time-averaging factor is bounded in absolute value by $1/(T\delta)$. Taking $L\to\infty$, then $T\to\infty$, then $\delta\downarrow0$, we obtain
$$
           |D_\beta|\le
           2\max_\pm\limsup_{4\mid L,\ L\to\infty}
                                 \langle K_*''(0)\rangle_*/L.       \tag{R3}
$$
The inequality holds also for the iterated upper limit of the absolute time averages on that subsequence. For the prescribed limit, existence of the inner limit means restricting $L$ in this way leaves it unchanged. One can likewise bound the atom by the untransformed thermal norm squared of any $B=J_\pm+i[K,A]$ with the variance condition, with the same factor two. No passage from a finite-size time limit to a bulk time limit is made.
