# When the geometric-median bound is attainable

[Model and local precision](model.md) · [Three-direction example](trine.md) · [Frame stability](stability.md) · [Related work](../references/RELATED_WORK.md)

Slot $`j`$ has a known vector $`h_j\in\mathbb{R}^3`$ and generator $`h_j\cdot\sigma/2`$, where $`\sigma=(X,Y,Z)`$. The slots are labelled and share one arbitrary unknown rotation after the signal. Let $`x`$ be any geometric median of the vectors and define

```math
L=\sum_j\lVert h_j-x\rVert_2,
\qquad
z=\#\{j:h_j=x\}.
```

For each nonzero residual, put $`n_j=(h_j-x)/\lVert h_j-x\rVert_2`$. Cancel opposite directions among the $`n_j`$, with multiplicity. Let $`u`$ count all directions left after cancellation. The largest frame-independent local Fisher information is at most $`L^2`$. If $`L\gt 0`$, it equals $`L^2`$ exactly when $`z\ge u`$. In the equality case, a probe and a binary parity measurement on the sensing slots attain it. If $`z\lt u`$, the bound is strict even with an arbitrary retained ancilla. If $`L=0`$, the output law carries no signal.

The criterion also gives an exact slot count. If the experiment can add slots with $`h_j=x`$, exactly $`\max(0,u-z)`$ such slots are needed to attain $`L^2`$. The original $`x`$ remains a geometric median and $`L`$ stays the same after these additions.

## Subtracting a collective generator

Write $`K=\sum_j h_j\cdot\sigma_j/2`$. Fix a probe and effects whose outcome probabilities are independent of the common rotation throughout the local parameter interval. Haar averaging the effects leaves these probabilities unchanged and gives invariant effects. With a retained ancilla $`R`$, they commute with $`V^{\otimes N}\otimes I_R`$ for every $`V\in SU(2)`$.

The Hermitian operators in the complex span of $`\{V^{\otimes N}:V\in SU(2)\}`$ form a real linear space $`\mathcal A_{\rm sa}`$. Every $`B\in\mathcal A_{\rm sa}`$ commutes with the invariant effects after tensoring with $`I_R`$. At the working point $`\theta=0`$, an outcome with effect $`E`$ and input state $`\rho`$ has derivative $`i\operatorname{Tr}(\rho[K\otimes I_R,E])`$. Subtracting such a $`B`$ from $`K`$ leaves the derivative and initial probability unchanged. The same first-derivative bound holds for a binary or multivalued readout. In particular,

```math
F(0)\le 4\inf_{B\in\mathcal A_{\rm sa}}\lVert K-B\rVert_{\rm op}^2.
```

To see the Fisher information bound, purify the input once more and apply an effect $`E_y`$ to the purification $`|\psi\rangle`$. With $`D=K-B`$, Cauchy–Schwarz gives $`|p_y'(0)|\le 2\sqrt{p_y(0)}\sqrt{\langle\psi|D E_y D|\psi\rangle}`$, with identity actions on the other registers implicit. Sum over positive-probability outcomes and use $`\sum_y E_y=I`$. This proves the bound for the local score defined in the model. The same argument uses the scalar densities of the POVM if outcomes are continuous.

The collective linear operator $`B_x=\sum_j x\cdot\sigma_j/2`$ belongs to $`\mathcal A_{\rm sa}`$ by differentiating the corresponding collective rotation. The centered generator $`K_x=K-B_x`$ has largest eigenvalue $`L/2`$ and smallest eigenvalue $`-L/2`$, since its residual terms act on different slots. This gives $`F(0)\le L^2`$. Minimizing over linear collective subtractions is exactly the geometric-median problem. For $`L=0`$ the signal itself is collective, so it drops out of the whole frame-independent outcome law.

## Why equality requires antipodal partners

Assume $`L\gt 0`$. Since subtracting $`B_x`$ does not change the distance to $`\mathcal A_{\rm sa}`$, equality in the geometric-median bound requires $`\operatorname{dist}_{\rm op}(K_x,\mathcal A_{\rm sa})=L/2`$. Finite-dimensional norm duality gives a Hermitian witness $`W`$ with $`\lVert W\rVert_1=1`$, $`\operatorname{Tr}(WB)=0`$ for all $`B\in\mathcal A_{\rm sa}`$, and $`\operatorname{Tr}(WK_x)=L/2`$. One can obtain this witness by taking a supporting functional for the image of $`K_x`$ in the normed quotient by $`\mathcal A_{\rm sa}`$ and pulling it back to the full Hermitian space.

The identity is in $`\mathcal A_{\rm sa}`$, so the positive and negative parts of $`W`$ each have trace $`1/2`$. Normalize them to states $`\rho_+`$ and $`\rho_-`$. The top and bottom bounds on $`K_x`$ force $`\rho_+`$ to be supported in the largest-eigenvalue space and $`\rho_-`$ in the smallest-eigenvalue space. Their expectations agree on every collective rotation because the collective rotations and their adjoints have the same Hermitian span after taking real and imaginary parts.

For each nonzero residual direction, let $`|+n_j\rangle`$ and $`|-n_j\rangle`$ be the corresponding Bloch eigenstates. The top eigenspace fixes all these slots to $`|A\rangle=\bigotimes_{h_j\ne x}|+n_j\rangle`$, and the bottom eigenspace fixes them to $`|B\rangle=\bigotimes_{h_j\ne x}|-n_j\rangle`$. Only the $`z`$ zero residuals have free state. Thus $`\rho_+=|A\rangle\langle A|\otimes\tau_+`$ and $`\rho_-=|B\rangle\langle B|\otimes\tau_-`$ for two states $`\tau_\pm`$ on those $`z`$ slots.

Represent a collective rotation as $`V=aI+i b\cdot\sigma`$ with $`a^2+\lVert b\rVert_2^2=1`$ and real $`a,b`$. Equality of collective expectations reads

```math
P_+(a,b)Q_+(a,b)=P_-(a,b)Q_-(a,b),
\qquad
P_\pm=\prod_{h_j\ne x}(a\pm i b\cdot n_j),
\qquad
Q_\pm=\operatorname{Tr}(\tau_\pm V^{\otimes z}).
```

Both sides are homogeneous of degree $`N`$, so the equality on the real unit sphere is a polynomial identity. Each $`Q_\pm`$ is homogeneous of degree $`z`$ and takes value $`1`$ at $`(a,b)=(1,0)`$. The factors of $`P_\pm`$ are monic linear polynomials in $`a`$, and a factor indexed by $`n`$ in $`P_+`$ matches one indexed by $`-n`$ in $`P_-`$. Cancel the shared factors. The remaining products are coprime and each has degree $`u`$. Unique factorization implies the remaining product from $`P_+`$ divides $`Q_-`$, and the one from $`P_-`$ divides $`Q_+`$. Therefore $`z\ge u`$. If this fails, the operator-norm distance is strictly less than $`L/2`$, giving a strict upper bound independent of the size of any retained ancilla.

## Preparing the probe and reading parity

Pair all opposite nonzero residuals. If $`z\ge u`$, match each remaining direction to a different zero residual slot. For each pair, place opposite Bloch eigenstates in the two slots of one branch. Choose the state on each nonzero residual slot to maximize its centered generator. Obtain the other branch by swapping the pair. Both branches put the same arbitrary fixed state in each unused zero slot. Call the resulting product branches $`|A'\rangle`$ and $`|B'\rangle`$. They are orthogonal and have $`K_x`$ eigenvalues $`L/2`$ and $`-L/2`$.

Prepare $`(|A'\rangle-i|B'\rangle)/\sqrt2`$. Use the product $`M`$ of the pair SWAP operators as a binary observable. One implementation measures all the pair SWAPs in parallel and multiplies their signs. $`M`$ exchanges the branches and commutes with every common rotation. The centered evolution gives $`\langle M\rangle=\sin(L\theta)`$. The physical generator $`K`$ has the same first derivative in this measurement at $`\theta=0`$ because $`B_x`$ commutes with its effects. The two signed probabilities at that point are $`1/2`$, with derivatives $`\pm L/2`$, so the ordinary local Fisher information is $`L^2`$. Repeated outcomes estimate the sign locally because the probability of the plus outcome has a nonzero derivative.

For collinear generators $`h_j=s_j h`$ with $`h\ne0`$, take $`x`$ on the line at any scalar median of the $`s_j`$. The median leaves at most half the slots on each open side. Hence the difference of the counts on the two sides is at most the number at the median, and the pairing criterion always holds. In this case $`B_x`$ and $`K_x`$ commute, so the same binary fringe is exact for every $`\theta`$, with $`L=\lVert h\rVert_2\min_c\sum_j|s_j-c|`$.
