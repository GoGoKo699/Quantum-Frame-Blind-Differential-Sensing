# Reproduce the finite checks

From the repository root, run the suite in Python 3.11 or newer.

```sh
python -m pip install -r verification/requirements.txt
python verification/run_all.py
```

The verifier constructs the spin Hamiltonians and site permutations directly. It compares the trine projector blocks and the collectively centered generator with their analytic eigenvalues, and checks the pair benchmark. It then constructs a trine probe, checks the signed Fisher information using the probability derivative at the origin, and tests the two signs of a small signal. Probability checks use several explicit shared rotations and different rotations on each block of a two- or three-triple parity readout. The final examples evaluate the median bound and paired readout on unequal residual lengths and on the trine with three sheltered spins.

For the shared-frame two-trine result, the suite also verifies the characteristic polynomials of all eight singlet/triplet sectors and all attaining probe and projector identities in $`\mathbb Q(\sqrt{-3})`$. This [exact check](shared_trine_pair.py) uses the unnormalized triplet occupation basis with the correct basis norms. A separate 64-dimensional numerical construction checks the norm and binary slope directly, verifies both signal signs, and compares probabilities after several explicit common rotations.

The fixed-input numerical checks complement the analytical proofs of the optima, frame invariance, and median-bound saturation.
