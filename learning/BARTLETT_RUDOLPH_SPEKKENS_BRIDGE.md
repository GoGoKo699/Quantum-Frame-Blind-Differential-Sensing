# From an unknown spin frame to signed sensing

**Educational anchor.** Stephen D. Bartlett, Terry Rudolph, and Robert W. Spekkens, *Reference frames, superselection rules, and quantum information*, Reviews of Modern Physics **79**, 555–609 (2007). [Published review](https://doi.org/10.1103/RevModPhys.79.555) · [Open version, arXiv:quant-ph/0610030v3](https://arxiv.org/abs/quant-ph/0610030v3)

One spin can point along a known direction at preparation and arrive at the receiver along an unknown direction. Two labelled spins allow a comparison that survives any shared rotation. The sensing experiment uses that comparison to read the sign of a small change in phase. A third spin adds a new option because it supports distinguishable cyclic-permutation sectors.

## Read the review by concept

| Verified location in the open version | What the review supplies | How it enters the sensing model |
|---|---|---|
| [§ II.A, PDF p. 4](https://arxiv.org/pdf/quant-ph/0610030v3#page=4) | A state description relative to a reference frame and the transformation between descriptions | A fixed input frame defines the known vectors $`h_j`$. One unknown output transformation $`V^{\otimes N}`$ acts after the site-wise signal. |
| [§ II.C, Eqs. (2.14) and (2.20)–(2.21), PDF pp. 6–7](https://arxiv.org/pdf/quant-ph/0610030v3#page=6) | Averaging states and POVM effects over the group, with invariant effects in its commutant | Any readout law that is already invariant for all $`V`$ survives averaging its effects unchanged. The project can therefore analyze effects commuting with collective rotations. |
| [§ II.C, Theorem 1 and Eqs. (2.22)–(2.26), PDF pp. 7–8](https://arxiv.org/pdf/quant-ph/0610030v3#page=7) | A decomposition into irreducible representation and multiplicity spaces, with twirling acting differently on the two factors | The review's $`\mathcal M_q`$ carries the representation and $`\mathcal N_q`$ carries the multiplicity. For spins, the label $`q`$ is total spin $`J`$. An invariant effect can act on multiplicities and resolve total spin. |
| [§ III.A.2(a–c), “Communication without a shared Cartesian frame,” PDF pp. 11–12](https://arxiv.org/pdf/quant-ph/0610030v3#page=11) | A collective action on transmitted spins, singlet–triplet readout on two spins, and a multiplicity-two total-spin-½ sector on three spins | The two-spin measurement reads SWAP. The three-spin multiplicity supports a cyclic-permutation measurement. Both preserve site labels as meaningful control inputs. |

In the project, the estimator asks for a local change in a scalar $`\theta`$. The source chooses the input state, and site $`j`$ applies $`\exp(-i\theta h_j\cdot\sigma/2)`$ exactly once. The receiver can use invariant joint effects, and its outcome law must be independent of the output rotation. The review supplies the group action and the available invariant information. The [model](../science/model.md) adds the ordered signal and the signed, local Fisher information objective.

## Work through a two-spin measurement

Take $`h_1=e_z`$ and $`h_2=-e_z`$, where $`e_z`$ is the unit vector along the preparation axis. The eigenstates $`A=|01\rangle`$ and $`B=|10\rangle`$ of $`(Z_1-Z_2)/2`$ have eigenvalues $`+1`$ and $`-1`$. The calibrated source prepares $`(|01\rangle-i|10\rangle)/\sqrt2`$. After the exposure the two amplitudes are $`e^{-i\theta}/\sqrt2`$ and $`-i e^{i\theta}/\sqrt2`$. The experiment has used two forward slots.

The receiver measures the symmetric and antisymmetric subspaces of the pair, the two spectral outcomes of SWAP. SWAP exchanges $`A`$ and $`B`$ and commutes with every $`V\otimes V`$. The symmetric probability is therefore independent of the unknown rotation. The probabilities are

```math
p_+(\theta)=\frac{1+\sin(2\theta)}{2},\qquad
p_-(\theta)=\frac{1-\sin(2\theta)}{2}.
```

At zero, the outcome probabilities are both $`1/2`$ and their derivatives are $`+1`$ and $`-1`$. The Fisher information at this point is $`1/(1/2)+1/(1/2)=4`$. Opposite small values of $`\theta`$ bias the detector in opposite directions. The relative phase $`-i`$ places the readout on a fringe with a nonzero slope.

The geometric median can be chosen as the midpoint, so the residual lengths sum to $`L=2`$. The unit residual directions cancel as an antipodal pair, and the readout reaches the bound $`L^2=4`$. The [geometry proof](../science/geometry.md) explains when this construction works for a larger array and why the bound is strict when antipodal cancellation leaves more unmatched directions than there are median-vector slots.

## Follow the extension to three spins and repeated arrays

For three unit directions in a plane at angles $`0`$, $`2\pi/3`$, and $`4\pi/3`$, the median is zero and $`L=3`$. The directions balance as vectors, yet none has an antipodal partner. The largest possible local Fisher information is $`7`$. The [trine proof](../science/trine.md) gives the optimizing input and a binary readout of one eigenspace of the three-cycle. It also shows exactly where the two other numbers arise. A disjoint SWAP readout can keep only one pair, giving $`3`$, while the geometric upper bound is $`9`$.

The [six-spin experiment](../science/shared_trine_pair.md) combines measurements of total spin and cycle phase. Both concern the receiver's invariant algebra, so their joint measurement is frame independent. Compare its Fisher information of 33 with 28 when two trines are independently rotated.

The [frame-lifetime analysis](../science/stability.md) tracks what happens when trines are repeated. Independent rotations on the groups leave an exact loss in the leading coefficient. A single rotation shared across the entire array leaves a strict finite gap, while the leading normalized Fisher information approaches the geometric bound. The project proves these sensing statements using moment matching, operator-norm bounds, and collective readout. The review's noiseless subsystems motivate the symmetry analysis.

Continue to the [milestone map](MILESTONES.md).
