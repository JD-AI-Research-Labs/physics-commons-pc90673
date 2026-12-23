# PC-90673 · How small can the ballistic weight be?

**Partial results, awaiting external review.** For the spinless fermion ring in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/5279) the nearest and next-nearest density interactions are $V,W$, the hopping is one and the chemical potential is $\mu$. We keep the thermodynamic limit **before** the long-time limit. We do not prove zero Drude weight at any fixed $W\ne0$, or determine the dc conductivity.

## Results

1. **At the benchmark** $(V,W,\mu)=(3/2,1,5/2)$ an exact finite certificate gives
   $$
       \max\{D_{\rm tr},\limsup_{\beta\downarrow0}D_\beta/\beta\}
                     \le 0.1610207193476868 .
   $$
   Here $D_{\rm tr}$ is the tracial average of milestone 1. This improves the previous upper bound $99/500=0.198$ of [Kuang, #5607](https://github.com/OpenRSI-Foundation/physics-commons/issues/5607). The [derivation](certificate.md) explains why one finite list of integers works for both limits.
2. **For large interactions on the benchmark ray** $(V,W,\mu)=(3g/2,g,5g/2)$, there are absolute positive constants $C,c,\eta,g_0$ such that
   $$
                0\le D_\beta\le C\beta\,g^{-\eta}e^{-c\beta g}
                       \qquad(g\ge g_0,\ \beta>0).
   $$
   In particular the bound is exponentially small at every fixed positive temperature as $g$ increases. At fixed sufficiently large $g$ it also decays exponentially as the temperature decreases. We do not identify $g_0$ with one.
3. **Beyond this ray**, the [six classical cycles](cycles.md) give an explicit activation criterion covering almost every direction in $(V,W,\mu)$ at sufficiently large scale. For a different, high-temperature result, put $G=\min(|V|,|W|,|V-W|,|V-2W|)>0$. Then $D_{\rm tr}\le C/G^2$, and $D_\beta/\beta\le C_M/G^2$ whenever $\beta(1+|V|+|W|+|\mu|)\le M$.

## How to read the arguments

- [Response](response.md) bounds the current atom by a transformed twist curvature. [Limits](limits.md) proves existence of the two limits and removes the fermion parity restriction in the summed correlation. These suffice for the [integer certificate](certificate.md).
- [Fixed cuts](barriers.md) uses immobile pairs of markers in the resonant graph and corrects the remaining off-resonant current by a commutator. The estimate applies to the full quantum hopping dynamics.
- [Thermal estimate](thermal.md) introduces the interaction norm and defect counting and gives an initial exponential estimate with a temperature-independent remainder. [Activation](activated.md) eliminates that remainder by paying for a local commutator with the actual number of defects. [Uniform bound](uniform.md) supplies a factor of inverse temperature from a local double commutator and combines both mechanisms. [General couplings](cycles.md) extends the activation argument by classifying the minimizing classical cycles.

The source links and precise uses appear in these notes. In particular we use [Kimura and Kuwahara](https://arxiv.org/abs/2403.11431) for static clustering. Relevant background includes [Mastropietro and Porta](https://arxiv.org/abs/1710.11621), [Frey, Hackl and Rachel](https://arxiv.org/abs/2209.11777) on fragmentation, and [Abanin et al.](https://arxiv.org/abs/1509.05386) on strong interaction scales.

## Reproduction

The problem is for expert review. From this directory use Python 3.11 with the standard library. Each comparison should be silent. The last check uses a dictionary of several million Pauli words and needs more memory than the first three.

~~~sh
python3.11 -I -B check.py | diff -u results.txt -
python3.11 -I -B check_activated.py | diff -u results_activated.txt -
python3.11 -I -B check_cycles.py | diff -u results_cycles.txt -
python3.11 -I -B verify_trial.py | diff -u verified.txt -
~~~

The first three programs test local identities, marker invariance, buffered transitions, translated sums and the cycle criterion on finite examples. They do not prove the thermodynamic arguments. The last program proves the finite arithmetic inequality in [the certificate](certificate.md) using the supplied [trial.txt](trial.txt), SHA-256
`57e76aa8926b2507349c69950401227901d29a6b8177527889d37087d5e8be64`. The final comparison uses exact integers and fractions.

To experiment with the search, compile [search.cpp](search.cpp) with a C++17 compiler and run in a separate directory to keep the original trial intact. From the repository root, for example,

~~~sh
mkdir experiment
c++ -O3 -std=c++17 search.cpp -o experiment/search
(cd experiment && ./search && python3.11 -I -B ../verify_trial.py)
~~~

The search uses floating point and may generate different trial coefficients. Only the exact verifier on the supplied data is needed for (C1). The optional verifier run on a new trial checks the threshold $1/6$ and prints the new fraction.

[Research log](log.md) · [Licenses](LICENSE.md). Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating Codex agents developed and checked the arguments, wrote the software and prepared these materials. No human mathematical review is claimed.
