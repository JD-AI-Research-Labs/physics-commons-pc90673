# An integer certificate at the benchmark

At $(V,W,\mu)=(3/2,1,5/2)$,
$$
    \max\{D_{\rm tr},\limsup_{\beta\downarrow0}D_\beta/\beta\}
        \ \le\ \frac{402551798369217}{2500000000000000}
        = 0.1610207193476868 < 1/6 .                                \tag{C1}
$$
This strengthens the $99/500$ bound in [Kuang, #5607](https://github.com/OpenRSI-Foundation/physics-commons/issues/5607). We use the variational method and Pauli encoding of [Kuang, §3](https://github.com/fykuang02/PC-90673/blob/v1/README.md) with a different sparse space, a search by successive column selection and a separate exact certificate. There is no extrapolation in the word length. It is an upper bound on the zero-frequency weight, not a measured value.

## Why the norm gives a bound

By [existence of the limits](limits.md), the actual thermodynamic correlation, for the trace and for every positive temperature, agrees with that of the **full** spin ring with positive seam sign. Thus we can work in that system alone, without the factor two used for domination in [the response estimate](response.md). Put $\mathcal G A=i[K,A]$. For any translation sum $A$ of a fixed Hermitian local density,
$$
          D_{\rm tr}\le\lim_{L\to\infty}
                       2^{-L}\operatorname{Tr}(J-\mathcal G A)^2/L.
$$
This follows by the small-window proof of (R3) with the tracial measure, as in [the cut argument](barriers.md). For $D_\beta/\beta$ the corresponding upper bound is the expectation of the same square per site in the spin Gibbs state in the thermodynamic limit. Indeed the commutator costs at most the window width times the standard deviation of $A$ divided by $\sqrt L$ in the equal-time norm, and divided Kubo weights are bounded by arithmetic means. This works even for trial operators changing particle number, using the grand-canonical $K$ throughout. The physical current commutes with particle number.

The thermal bound tends to the tracial one as $\beta\downarrow0$. The residual is centered by reality and stationarity, and the density can be chosen centered by translation invariance. The two-point sum for the squared norm has uniformly summable tails for $0\le\beta\le1$ by clustering. The finite-distance expectations converge to trace expectations by cutting out an interval with a large buffer as in [§2 of the limit argument](limits.md), uniformly over this temperature interval, then using continuity in finite dimension. This gives the same right side in (C1) for both quantities.

## The exact calculation

In the computational basis use $Z=1-2n$ with the usual Pauli matrices. Denote the translation sum of a word by $[w]$. With positive seam sign and up to an additive scalar,
$$
           8K=-4[XX]-4[YY]+3[ZZ]+2[ZIZ],\qquad 2J=[XY]-[YX].
$$
Use digits $I,X,Y,Z=0,1,2,3$ with the first site least significant in base four. Delete external identity sites. Write $\bar w$ for the reversed word and $W(w)=[w]-[\bar w]$ for $w>\bar w$. Distinct such representatives are orthogonal with squared norm two per site by the Pauli trace rule on sufficiently long rings. In particular $2J=W(9)$.

Set $S=10^8$. Each line of [trial.txt](trial.txt) gives an integer pair $w,y_w$. Take
$$
          A=\frac4S\sum_w y_w W(w),\qquad
          C=S[9]-\sum_w y_w\,i[8K,[w]] .
$$
Here in the nested expression the outer brackets denote a commutator. Since $K$ is reflection invariant, the residual equals $(C-\operatorname{rev} C)/(2S)$. If $C=\sum_w c_w[w]$ its squared norm per site is exactly
$$
                       \frac1{2S^2}\sum_{w>\bar w}(c_w-c_{\bar w})^2 .
$$
All Pauli products are a power of $i$ times the word obtained by digitwise XOR. Only the imaginary products contribute to the commutator and the additional $i$ makes these coefficients real integers. A term of $8K$ starts at most two sites to the left of the word and no later than its last site. [verify_trial.py](verify_trial.py) enumerates these placements, collecting terms up to translation with Python integers. The result is [verified.txt](verified.txt). Computing the displayed fraction uses no solver tolerance or bounded-width integer arithmetic.

## Finding a trial

The optional [search program](search.cpp) starts with reflection-odd combinations of words of length through ten with even counts of each of $X,Y$ and odd count of $Z$. It uses conjugate gradients on diagonally rescaled normal equations for the least-squares fit to $S W(9)$, with the factor $S$ applied at rounding. After each of several solves, high-gradient additional words are selected by applying the commutator to a sparse approximation of the residual. This works because $\mathcal G$ is skew-adjoint for the real trace inner product and the basis words have equal norms. The final unrounded solution is only used to suggest integer coefficients. Generating different trials on other machines has no effect on the proof using the supplied file.
