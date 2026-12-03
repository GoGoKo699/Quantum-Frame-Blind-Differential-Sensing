# Exact sensing with two trines and one shared frame

[Model](model.md) · [One trine and independently rotated groups](trine.md) · [Repeated arrays](stability.md) · [Verification](../verification/README.md)

Consider two labeled copies of the unit trine in one parallel exposure. All six outputs undergo the same arbitrary unknown $`V\in SU(2)`$. The transmitter knows the trine axes. The receiver knows the slot labels and can implement joint spin-invariant measurements.

The optimal regular signed Fisher information at the origin is **33**. The converse allows an arbitrary retained bypass ancilla. An attaining probe uses the six sensing spins, and the receiver reports one bit. With six calls and separate arbitrary rotations of the two trines, the exact optimum is 28. The optimal fixed disjoint SWAP matching gives 27 under the shared rotation, and the geometric-median bound is 36.

## An upper bound from total spin two

Index the slots by $`j=0,\ldots,5`$ and set $`\omega=e^{2\pi i/3}`$. On slot $`j`$, the signal generator has lower off-diagonal entry $`\omega^{j}/2`$ and upper entry $`\omega^{-j}/2`$. Let $`K`$ be their sum. Define

```math
J_+=\sum_{j=0}^{5}|0\rangle\langle1|_j,\qquad J_-=J_+^\dagger,\qquad
B=\frac{29}{264}P_2(J_+^3+J_-^3),\qquad D=K-B.
```

Here $`P_J`$ is the projector onto total angular momentum $`J`$. The collective rotation algebra contains $`P_2`$ and $`J_\pm`$, and $`P_2`$ commutes with both ladder operators. Consequently $`B`$ is Hermitian and commutes with every invariant effect, including those acting on bypass ancillas. The [collective subtraction bound](geometry.md#subtracting-a-collective-generator) gives $`F(0)\le 4\lVert D\rVert_{\mathrm{op}}^2`$.

### A finite exact spectral certificate

Each equal-axis pair $`(j,j+3)`$ has one singlet and a triplet space. The pair SWAP commutes with $`K`$ because the two generator directions agree. It also commutes with $`B`$. On a singlet, the pair contribution to $`K`$ and to each collective spin component vanishes. Thus each of the eight choices of triplet pairs gives a separate block. If $`k`$ pairs are triplets, its dimension is $`3^k`$.

In a triplet pair use the unnormalized ordered basis $`|00\rangle,\ |01\rangle+|10\rangle,\ |11\rangle`$. A basis vector for the block has one occupation number $`c_j\in\{0,1,2\}`$ per active pair. The pair raising operator takes $`c_j\mapsto c_j-1`$ with coefficient $`3-c_j`$ when $`c_j>0`$. The lowering operator takes $`c_j\mapsto c_j+1`$ with coefficient $`c_j+1`$ when $`c_j<2`$. Summing gives the collective ladder operators and $`J_z=k-\sum_j c_j`$ on a basis vector. For the signal generator, weight the raising and lowering terms for class $`j`$ by $`\omega^{-j}/2`$ and $`\omega^{j}/2`$, respectively. The total-spin projector is the polynomial

```math
P_J=\prod_{\substack{0\le \ell\le k\\\ell\ne J}}
\frac{\mathbf J^2-\ell(\ell+1)I}{J(J+1)-\ell(\ell+1)},\qquad
\mathbf J^2=J_z^2+\frac{J_+J_-+J_-J_+}{2}.
```

When $`k<2`$, the block contribution of $`B`$ vanishes. The occupation parity changes under both $`K`$ and $`B`$. Therefore the nonzero spectra of $`D^2`$ on the even and odd subspaces agree. In an orthonormal parity basis the two restrictions are the two Gram matrices of the off-diagonal block of $`D`$. The unnormalized triplet basis yields the same spectra.

The table gives the characteristic polynomials of $`4D^2`$ on odd occupation parity, up to positive monic normalization. All choices of $`k`$ classes give the displayed polynomial. The matrix entries and polynomials are checked in $`\mathbb Q(\sqrt{-3})`$ by the [exact verifier](../verification/shared_trine_pair.py).

| Triplet pairs | Characteristic polynomial up to normalization |
| --- | --- |
| 0 | $`1`$ |
| 1 | $`x-4`$ |
| 2 | $`x(121x-687)(121x^2-3899x+18706)`$ |
| 3 | $`x^3(x-33)(121x-3415)(x-4)^2(121x^2-1534x+2112)(121x^2-3261x+20446)^2`$ |

Every linear root other than 33 is smaller. Each quadratic is positive at 33 and has positive derivative there, so it has no root at or above 33. Zero eigenvalues in the complementary parity subspaces do not affect the maximum. This gives $`4\lVert D\rVert_{\mathrm{op}}^2=33`$.

## A spin and cycle measurement reaches the bound

Let $`C=(012)(345)`$ move the slot labels in both trines cyclically and $`T=(I+C+C^2)/3`$ be its trivial-phase projector. The total-spin projectors commute with $`T`$. Define the binary measurement $`\{P,I-P\}`$ by

```math
P=P_3+P_1(I-T).
```

The receiver reports the first outcome for spin three and for spin one with nontrivial cycle phase. This effect commutes with all collective rotations. Its probabilities are therefore independent of the receiver rotation at every signal value.

To specify the probe, pair the slots by their equal axes. For a computational basis string let $`c_j`$ count the ones in pair $`(j,j+3)`$ and $`w=\sum_j c_j`$. Define the unnormalized even vector $`e`$ by the following amplitudes.

| Occupation | Amplitude |
| --- | --- |
| $`w=0`$ or $`w=6`$ | $`1`$ |
| $`w=2`$, with a double occupation in class $`j`$ | $`3\omega^{2j}/2`$ |
| $`w=2`$, with class $`j`$ empty and the other two singly occupied | $`3\omega^{2j}/4`$ |
| $`w=4`$ | Conjugate the amplitude of the bitwise complement |
| Odd $`w`$ | $`0`$ |

Set $`d=\sqrt{33}/2`$ and $`o=De/d`$. The amplitudes are constant within each pair's occupation class, so both vectors belong to the all-triplet block. In that block the matrix recurrences above give

```math
\langle e|e\rangle=29,\qquad D^2 e=d^2 e,\qquad Pe=e,\qquad PDe=0 .
```

For the last two identities, act with $`T`$ by averaging each occupation triple with its two rotations and use the displayed total-spin polynomial. The exact verifier evaluates all four identities on the 27 occupation triples with the triplet basis norms. Hermiticity of $`D`$ gives $`\lVert o\rVert^2=29`$. The vectors have opposite occupation parity.

Prepare $`|\psi\rangle=(e+i o)/\sqrt{58}`$. The probability of the first outcome is $`1/2`$ at the origin. The derivative is unchanged on replacing $`K`$ with $`D`$ because $`[B,P]=0`$. The identities $`De=d o`$ and $`Do=d e`$ then give $`p'(0)=d`$. Both outcomes have positive probability and opposite derivatives, so the signed Fisher information is $`d^2/(1/4)=33`$.

### Receiver resources

The probe consumes one signal call at each of the six sensing slots. It uses no bypass ancilla, sheltered spin, or alignment token. The ideal receiver can measure total spin and measure the cycle phase only when the total spin is one. The reported bit implements the coarse-grained binary effect above.

Total spin is the spectral measurement of $`\mathbf J^2=\sum_{i\lt j}\mathrm{SWAP}_{ij}-3I`$ on these six slots. If controlled collective exchange evolution is available, a three-bit phase register can resolve the four exact phases $`0,1/8,3/8,6/8`$ of $`\exp(2\pi i\mathbf J^2/16)`$. The circuit uses three controlled powers and an inverse eight-point Fourier transform. For the cycle phase, a local qutrit can control $`I,C,C^2`$ and then be measured after an inverse three-point Fourier transform. Each nonidentity controlled power of this double cycle uses four controlled SWAPs by decomposing both disjoint three-cycles. These registers are temporary receiver workspace. The cost of synthesizing the controlled collective exchange evolutions depends on the hardware and is outside the six-exposure optimality statement.
