# One output rotation or a fresh rotation on each block

Repeat the same array $`m`$ times and expose all copies in parallel to the same scalar $`\theta`$. Compare two receivers. One has a collective rotation shared across the entire array. The other has an arbitrary common rotation within each copy, with a separate rotation for each copy. The probability law must satisfy the appropriate invariance in either case. Entangled preparation is allowed across copies in both comparisons.

For the equilateral trine, the [fresh-rotation optimum](trine.md) is $`7m^2`$. The [exact two-trine comparison](shared_trine_pair.md) gives 33 with one shared frame and 28 with separate frames. We show here that the one-rotation optimum is strictly below $`9m^2`$ at every finite $`m`$, but differs from $`9m^2`$ by at most $`O(m^{3/2})`$ as $`m`$ grows. This upper estimate on the deficit is not a sharp rate claim.

## The finite obstruction and extremal branches

Use a fixed profile whose geometric median $`x`$ equals none of the generators. Write $`L=\sum_j\|h_j-x\|`$ and $`n_j=(h_j-x)/\|h_j-x\|`$. Differentiability of the median objective gives $`\sum_j n_j=0`$. Suppose the directions are not all collinear, and that there is at least one unmatched direction. The repeated profile remains unmatched and has no median-vector sensor. The [geometry theorem](geometry.md) gives a strict upper bound below $`(mL)^2`$ for every finite $`m`$.

For the lower bound use $`r`$ active copies and their two opposite extremal products $`|A\rangle`$ and $`|B\rangle`$. Let $`\eta_+`$ and $`\eta_-`$ be the collective spin marginals of those products. The marginal keeps the irrep label and spin factor, tracing out the multiplicity. Its characteristic function is

```math
\mathrm{Tr}(\eta_\pm U)=\chi_\pm(U)^r,\qquad
\chi_\pm(U)=\prod_j (a\pm i\,b\cdot n_j),\qquad
U=aI+i\,b\cdot\sigma,\quad a^2+\|b\|^2=1 .
```

Here $`U`$ acts in the appropriate spin representation in each marginal block. The products are complex conjugate for real $`a,b`$. Their local expansions at $`I`$ agree through second order, since the linear term is zero. At $`-I`$ the same statement holds up to a common sign. This is a consequence of the extremal products and the geometric median, rather than an assumed symmetry of the physical noise.

## Bounding the distinguishability of the spin marginals

Write $`f_r=\chi_+^r-\chi_-^r`$ and $`\Delta_J`$ for the difference between the two marginal matrices in spin $`J`$. With normalized Haar measure, Peter–Weyl orthogonality gives

```math
\|f_r\|_2^2=\sum_J\frac{\|\Delta_J\|_2^2}{d_J},
\qquad d_J=2J+1 .
```

The norms on matrices here are Hilbert–Schmidt norms. Choose the positive Casimir operator $`\mathcal L`$ with eigenvalues $`J(J+1)`$ on these matrix coefficients. Trace norm bounded by $`\sqrt{d_J}`$ times the Hilbert–Schmidt norm and then Cauchy–Schwarz give

```math
\sum_J\|\Delta_J\|_1
\le
\left(\sum_J \frac{d_J^2}{[1+J(J+1)/r]^2}\right)^{1/2}
\left\|(I+\mathcal L/r)f_r\right\|_2 .
```

The first factor is $`O(r^{3/4})`$ by splitting the sum at $`\sqrt r`$. For the second factor set $`s=\|b\|`$ near either identity point. Noncollinearity gives a constant $`c\gt 0`$ such that $`|\chi_\pm|\le e^{-cs^2}`$. Indeed the sum over $`j`$ of $`s^2-(b\cdot n_j)^2`$ is a positive-definite quadratic form in $`b`$. Away from these two neighborhoods, compactness gives a uniform modulus below one. In either neighborhood the first derivatives of $`\chi_\pm`$ are $`O(s)`$, their second derivatives are bounded, and the difference $`\chi_+-\chi_-`$ and its first two derivatives are $`O(s^3)`$, $`O(s^2)`$, and $`O(s)`$.

Factor $`f_r`$ as the difference times a sum of mixed products of total degree $`r-1`$. Product differentiation with these derivative bounds gives

```math
|f_r|\le C r s^3 e^{-c'rs^2},\qquad
|\mathcal L f_r|\le C (rs+r^2s^3+r^3s^5)e^{-c'rs^2}.
```

The Casimir is a fixed second-order differential operator with bounded smooth coefficients in each chart. Outside the two charts its action on $`f_r`$ is exponentially small up to a polynomial factor. Near the identities Haar volume is comparable to $`s^2\,ds`$ times angular measure. Substitution of $`s=y/\sqrt r`$ gives $`\|f_r\|_2=O(r^{-5/4})`$ and $`\|\mathcal L f_r\|_2=O(r^{-1/4})`$. Consequently $`\|\eta_+-\eta_-\|_1=O(r^{-1/2})`$.

All constants here depend on the fixed geometry. The noncollinearity assumption is used in the Gaussian bound. The argument does not assert a uniform convergence rate as a profile approaches a collinear one.

## Converting the indistinguishability into signed information

Within each spin block, take the unitary on its multiplicity space from the polar decomposition of the overlap operator for the two extremal products. Together these unitaries form an invariant unitary $`W`$. The purification form of fidelity gives $`|\langle A|W|B\rangle|=\|\sqrt{\eta_+}\sqrt{\eta_-}\|_1`$. Fix the phases so this overlap is real and nonnegative, and call it $`v_r`$. Trace-distance and fidelity inequalities give $`v_r\ge 1-O(r^{-1/2})`$.

Two orthogonal spin-singlet states carry a binary flag. In the repeated trine, reserve two copies for the flag, leaving $`r=m-2`$ active copies. The six reserved spins have at least two orthogonal singlets. For example, take two orthogonal singlets from the first four spins and tensor each with a singlet of the last two. Every reserved sensor still undergoes its charged forward call and the common output rotation. The signal generator projected to the flag subspace vanishes because each one-spin Pauli averages to zero under collective rotations, which act trivially on this subspace.

Prepare a phased cat of the extremal products with the two different flag values. Measure the binary effects $`(I\pm M)/2`$, where $`M`$ couples the two flag values by $`W`$ and $`W^\dagger`$ on the active sensors, and is zero on the orthogonal flag space. This measurement is rotation-invariant and its two probabilities equal $`1/2`$ at the working point. Their derivatives have magnitudes $`rLv_r/2`$. In calculating the derivative one may subtract the common median term from the active generator, since it commutes with both effects. Thus the attained information is $`(rLv_r)^2`$. For other fixed profiles a constant even number of copies with at least four flag spins works by the same argument.

For the trine $`L=3`$. The constant cost of the reserved spins and the fidelity estimate give a lower bound $`9m^2[1-O(m^{-1/2})]`$. An output rotation shared over the entire interrogation can therefore improve the leading constant from 7 to 9 while the quadratic scaling survives even when the frame is refreshed every triple. The proof uses an invariant multiplicity-space unitary from a polar decomposition. Compiling this family with economical gates or handling departures from collectively rotated blocks are separate open problems.
