# Exact readout for three trine directions

[Model and local precision](model.md) · [Geometric-median criterion](geometry.md) · [Frame stability](stability.md) · [Related work](../references/RELATED_WORK.md)

Take three sensing slots, with unit vectors in the equatorial plane separated by $`120^\circ`$,

```math
h_j=(\cos(2\pi j/3),\sin(2\pi j/3),0),
\qquad j=0,1,2.
```

Each slot experiences the generator $`h_j\cdot\sigma_j/2`$ and then the same arbitrary unknown $`SU(2)`$ rotation. The best frame-independent local Fisher information is **7**. A three-qubit probe and a binary spectral measurement of the three-cycle reach it. The bound permits an arbitrary retained ancilla. The geometric-median bound is $`9`$, and any fixed disjoint pairing gives at most $`3`$.

## A collective subtraction gives the upper bound

Let $`\omega=e^{2\pi i/3}`$ and $`a=\sqrt3/2`$. Denote by $`|1_j\rangle`$ the computational basis string with a single one at slot $`j`$, and by $`|\overline{1}_j\rangle`$ the string with a single zero at slot $`j`$. Put

```math
|u\rangle=\frac1{\sqrt3}\sum_{j=0}^2\omega^j|1_j\rangle,
\qquad
|v\rangle=\frac1{\sqrt3}\sum_{j=0}^2\omega^{-j}|\overline{1}_j\rangle.
```

On each site the generator has off-diagonal entries $`\omega^{-j}/2`$ and $`\omega^j/2`$. Acting on $`|000\rangle`$ gives $`a|u\rangle`$, and acting on $`|111\rangle`$ gives $`a|v\rangle`$. The two transitions into a weight-two string with its zero at $`j`$ sum to $`\omega^{-j}/\sqrt3`$ when the input is $`|u\rangle`$. Thus the four-dimensional space with basis $`|000\rangle,|u\rangle,|v\rangle,|111\rangle`$ is invariant under $`K=\sum_j h_j\cdot\sigma_j/2`$ and

```math
K\big|_{\rm four}=
\begin{pmatrix}
0 & a & 0 & 0\\
a & 0 & 1 & 0\\
0 & 1 & 0 & a\\
0 & 0 & a & 0
\end{pmatrix}.
```

The full spectrum of $`K`$ comes from summing the three independent eigenvalues $`\pm1/2`$. The displayed block has eigenvalues $`\pm3/2,\pm1/2`$, as is seen by folding under reflection of the four basis positions. The remaining four eigenvalues therefore consist of $`1/2`$ and $`-1/2`$, each twice.

Now take $`B=|000\rangle\langle111|+|111\rangle\langle000|`$. Every invariant effect commutes with $`B`$. For example, $`B=(J_+^3+J_-^3)/6`$ for the collective spin operators $`J_+=\sum_j |0\rangle\langle1|_j`$ and $`J_-=J_+^\dagger`$. Invariant effects commute with both collective spin operators, obtained from the linear collective components, and hence with their polynomial $`B`$. Equivalently, $`B`$ acts entirely on the multiplicity-one spin-$`3/2`$ representation. The same commutation holds after tensoring $`B`$ with the identity of a retained ancilla.

On the displayed basis, $`K-B`$ adds the endpoint coupling $`-1`$. Folding by reflection gives the two blocks

```math
\begin{pmatrix}-1&a\\a&1\end{pmatrix},
\qquad
\begin{pmatrix}1&a\\a&-1\end{pmatrix}.
```

Both have eigenvalues $`\pm k`$ for $`k=\sqrt7/2`$. Outside the four-dimensional block, the spectrum remains $`\pm1/2`$. The local Fisher information is therefore bounded by $`4\lVert K-B\rVert_{\rm op}^2=7`$ by the [collective subtraction argument](geometry.md#subtracting-a-collective-generator).

## A binary cyclic measurement attains the bound

Let $`C`$ move every slot one step forward modulo three. It commutes with the common rotation. On the states above it has eigenvalue $`\omega^{-1}`$ on $`|u\rangle`$ and $`\omega`$ on $`|v\rangle`$. Let $`P`$ be its spectral projector for $`\omega`$. Prepare

```math
|q\rangle=\frac{|u\rangle+a|111\rangle}{k},
\qquad
|\psi\rangle=\frac{|v\rangle+i|q\rangle}{\sqrt2}.
```

Measure $`\{P,I-P\}`$. The projectors distinguish $`|v\rangle`$ and $`|q\rangle`$, and $`K|v\rangle=k|q\rangle`$. Writing $`p`$ for the probability of $`P`$ gives $`p(0)=1/2`$ and $`p'(0)=k`$. The signed outcome $`Y`$ equal to $`+1`$ for $`P`$ and $`-1`$ otherwise has mean $`0`$ and derivative $`\sqrt7`$ at the working point. The sample average of $`Y/\sqrt7`$ is a locally unbiased estimator. The Fisher information $`p'(0)^2/[p(0)(1-p(0))]`$ is $`7`$ with both outcomes having positive probability. Neither its value nor its positive sign sensitivity depends on the common rotation.

The measurement may use ordinary three-cycle phase estimation, followed by retaining only whether the phase equals $`2\pi/3`$. For example, prepare a local three-level control in the equal superposition, condition the powers $`I,C,C^2`$ on its three states, and apply the inverse three-point Fourier transform to the control. Each of the two nonidentity powers is a product of two site SWAPs. One direct implementation uses at most four controlled SWAPs, with each controlled on the indicated qutrit value. There is no probe or alignment token that bypasses the rotation. The local control implements the readout on the three rotated outputs.

## What disjoint pair SWAP measurements can achieve

For a fixed disjoint matching $`\mathcal M`$ of arbitrary slots, measure the SWAP of each matched pair and retain the full outcome string. Spectators do not undergo further spin readout. The preparation may entangle the slots across all pairs, with spectators, and with a retained ancilla. Even a conditional measurement on that ancilla leaves all effects commuting with an independent common generator on each measured pair.

For pair $`(i,j)`$, subtract the same vector $`(h_i+h_j)/2`$ on both slots at the working point. For a spectator, subtract its entire generator. Each subtraction commutes with the measurement effects and leaves the derivatives unchanged. The residual on the pair has opposite single-slot vectors $`(h_i-h_j)/2`$ and $`(h_j-h_i)/2`$, with total spectral diameter $`\lVert h_i-h_j\rVert_2`$. The total residual diameter is the sum over disjoint pairs, so the best local Fisher information for this matching is at most

```math
F_{\mathcal M}\le
\left(\sum_{(i,j)\in\mathcal M}\lVert h_i-h_j\rVert_2\right)^2.
```

For each nontrivial pair, choose the opposite spin directions giving the two-slot residual its largest eigenvalue. The product of these pair states is the first extremal branch. Swap each pair to obtain the second branch, and use the same state in both branches on any zero-weight pair or spectator. A balanced quadrature of these branches and the parity of the observed SWAP signs attain the bound whenever the sum is positive. A vanishing sum gives zero Fisher information. Under a three-slot trine, any such matching has one pair of weight $`\sqrt3`$, giving exactly $`3`$.

For $`m`$ copies of the trine under one common rotation, a matching may pair slots across copies. Its largest possible weight comes from $`\lfloor 3m/2\rfloor`$ pairs of different directions, each of weight $`\sqrt3`$. For even $`m`$, pair $`m/2`$ slots between each of the three pairs of direction classes. For odd $`m`$, use this pairing on $`m-1`$ copies and add one pair from the remaining trine. The exact matched-SWAP optimum is therefore $`3\lfloor 3m/2\rfloor^2`$.

## Independently rotated triples

Consider $`m`$ labelled trine triples with the same angle $`\theta`$ and independent unknown common rotations, one rotation per triple. Require the output law to be invariant under every choice of the $`m`$ rotations. The optimal local Fisher information is exactly $`7m^2`$.

For the upper bound, average effects over the product of the $`m`$ rotation groups. Subtract $`\sum_b B_b`$ from $`\sum_b K_b`$, with $`B_b`$ the collective subtraction above on triple $`b`$. All the $`B_b`$ commute with all the invariant effects, including effects for a global readout or one with a retained ancilla. The centered generator has norm $`mk`$ because its terms act on different triples. It yields the bound $`4m^2k^2`$.

For achievability, use $`M_b=2P_b-I`$, where $`P_b`$ is the single-triple cyclic projector. For an operator $`D`$ and a binary observable $`M`$, the part $`D_{\rm off}=(D-MDM)/2`$ contains just the couplings between the two eigenspaces of $`M`$ and determines the local derivative of its outcome law. For one triple, let $`K_{\rm off}=(K-M_b K M_b)/2`$. The subtraction $`B`$ commutes with $`M_b`$, so $`\lVert K_{\rm off}\rVert\le \lVert K-B\rVert=k`$. The vectors $`|v\rangle,|q\rangle`$ lie in opposite eigenspaces of $`M_b`$ and satisfy $`K_{\rm off}|v\rangle=k|q\rangle`$. Hermiticity and the norm bound then give $`K_{\rm off}|q\rangle=k|v\rangle`$. Thus the normalized vectors $`(|v\rangle\pm|q\rangle)/\sqrt2`$ have eigenvalues $`\pm k`$ and are exchanged by $`M_b`$.

For $`M_{\rm all}=\bigotimes_b M_b`$, the off-diagonal part of the total generator is $`\sum_b (K_b-M_bK_bM_b)/2`$. The product of the positive eigenvectors above and the product of the negative ones have eigenvalues $`mk`$ and $`-mk`$. Prepare their balanced quadrature and measure $`M_{\rm all}`$, implemented by applying each cyclic readout and multiplying the signs. The centered evolution gives equal probabilities at $`\theta=0`$ with derivatives $`\pm mk`$. This attains $`7m^2`$ with preparation on the $`3m`$ sensing qubits and readout on their rotated outputs.

This independently rotated model is the comparison for [one frame across all triples](stability.md).
