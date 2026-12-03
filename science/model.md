# One pass through a misaligned receiver

At site $`j`$ a lab prepares a spin and applies one signal exposure with known generator $`h_j\cdot\sigma/2`$, where $`h_j\in\mathbb R^3`$ and $`\sigma=(X,Y,Z)`$. The same signed scalar $`\theta`$ multiplies each generator. Each output then undergoes the same unknown $`V\in SU(2)`$. On $`N`$ sensors the resulting unitary is

```math
V^{\otimes N} e^{-i\theta G},\qquad G=\frac12\sum_{j=1}^N h_j\cdot\sigma_j .
```

Preparation can use the known axes at the transmitter. It is independent of the unknown $`\theta`$ and of the receiver's $`V`$. The sensors are labelled. Joint preparation and measurement are allowed, with no control during the signal exposure. A bypass ancilla, when allowed, undergoes neither signal nor rotation. It cannot be a copy of the unknown receiver frame. The stated attaining circuits do not need a sensing ancilla. Temporary systems used to implement a readout are accounted for separately.

The desired output is a local signed estimate near the working point $`\theta=0`$. The readout outcome law must be independent of the arbitrary output rotation throughout a neighborhood of that point. For probabilities $`p_y(\theta)`$, the regular classical Fisher information there is

```math
F(0)=\sum_{y:p_y(0)\gt 0}\frac{p_y'(0)^2}{p_y(0)} .
```

A dark outcome can carry second-order information about the magnitude. The attaining binary receivers have two positive probabilities with opposite first derivatives. Repetition and the usual local calibration then estimate a signed displacement. Scope is local. A full-circle risk bound needs a separate treatment of ambiguities.

## Invariant measurements

Average every effect over the normalized Haar measure of $`V`$. The replacement gives the same law for any strategy with rotation-independent probabilities. Thus it is enough to optimize effects commuting with each $`V^{\otimes N}`$. They also commute with every operator in the collective algebra $`\mathcal A=\mathrm{span}\{V^{\otimes N}:V\in SU(2)\}`$. With a bypass ancilla, the same argument replaces the representation by $`V^{\otimes N}\otimes I`$.

The spin decomposition behind the algebra is $`\bigoplus_J \mathcal V_J\otimes\mathcal M_J`$. The rotation acts on the spin irrep $`\mathcal V_J`$. Invariant measurements can read the irrep label and act on the multiplicity $`\mathcal M_J`$. The full collective algebra acts on the spin factors and is identity on multiplicities. This distinction explains how the receiver can see relational information even when each spin separately arrives in an unknown frame.

## Exact results and resources

| Case | Result |
| --- | --- |
| Arbitrary fixed array | The geometric-median upper bound is attained exactly when there are enough median-vector sites to pair with every unmatched residual direction. The converse allows arbitrary bypass ancillas. |
| Three unit directions at 120° | The geometric bound is 9. The optimal independent-of-frame readout gives 7 and the best disjoint matching of pair SWAPs gives 3. Three extra sites with zero generator suffice and are required to reach 9 by this padding. |
| Several equilateral triples, fresh rotation on each triple | With $`m`$ triples, the optimum is $`7m^2`$ when even the preparation can entangle across triples. Each readout remains local to one triple apart from a classical parity. |
| Two equilateral trines, one shared rotation | The [exact optimum](shared_trine_pair.md) is 33 versus 28 for separate rotations. An attaining binary spin-and-cycle readout uses the six sensing spins. |
| Repeated equilateral profile, one rotation for all triples | The information is strictly below $`9m^2`$ at every finite $`m`$ and approaches that coefficient as $`m`$ grows. The proof charges the spins used to carry an internal flag. |

See the [geometry theorem](geometry.md), [three-spin receiver](trine.md), and [frame stability](stability.md) for assumptions, derivations and implementation details.
