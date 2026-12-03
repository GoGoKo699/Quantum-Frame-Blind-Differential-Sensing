# Quantum Frame-Blind Differential Sensing

**When does an unknown receiver rotation cost sensitivity?** Consider an array of spin sensors with known site generators and an unknown rotation shared by the returned spins. Subtracting a common generator gives a geometric-median upper bound on local Fisher information. This bound can be reached exactly when the remaining sensing directions can be paired with their opposites, using sensors at the median to fill any missing partners.

Three unit sensing directions spaced 120° apart sum to zero but have no opposite pairs. The geometric bound is 9. The exact optimum is **7**, attained by a three-spin probe and a binary measurement of a cyclic permutation. The best disjoint pair SWAP readout gives **3**.

| Setting | Optimal local Fisher information |
| --- | --- |
| General fixed array | At most $`L^2`$, where $`L=\min_x\sum_j\lVert h_j-x\rVert`$. Equality has an exact [pairing criterion](science/geometry.md). |
| One equilateral triple | 7 with a cyclic readout, or 3 with the best disjoint pair readout |
| $`m`$ triples, separate unknown rotations | $`7m^2`$ with joint preparation and a parity of triple readouts |
| Two triples, one shared unknown rotation | 33 with a total-spin and cycle-phase readout, versus 28 for two separate rotations |
| $`m`$ triples, one shared unknown rotation | Strictly below $`9m^2`$ for every finite $`m`$, with leading coefficient 9 |

The score is signed, local Fisher information at zero signal. The transmitter knows the site generators and can prepare an entangled state. Each sensor undergoes one forward call. The receiver's outcome law is independent of the output rotation. The attaining measurements at the working point have two positive outcome probabilities.

## Run the three-spin receiver

1. Prepare the [phased three-spin probe](science/trine.md) using the known transmitter axes.
2. Expose each spin once. The three unit axes lie in a plane and are separated by 120°.
3. Test for the designated nontrivial eigenphase of the cycle of the three output spins. A temporary qutrit control and Fourier readout implement the measurement using at most four controlled site SWAPs. The binary report has a signed slope $`\sqrt7/2`$ at zero, independent of the receiver's rotation.

The [geometry theorem](science/geometry.md) also gives the exact sensor cost of reaching the geometric bound. For the equilateral triple, add three sheltered spins that undergo the same receiver rotation. Pair each sheltered spin with a sensing spin and read SWAP parity to attain 9.

## Reuse one frame across two trines

With six sensing calls, one common rotation allows a joint binary receiver to achieve Fisher information **33**. Prepare the [six-spin probe](science/shared_trine_pair.md#a-spin-and-cycle-measurement-reaches-the-bound) with the same three axes repeated. At the receiver, measure total spin and check the simultaneous cycle phase in the spin-one sector. The output is one bit with a nonzero signed slope at the origin. An exact spectral bound excludes any higher value, even with a bypass ancilla.

## Read the science

| Question | Account |
| --- | --- |
| What is calibrated and what does the receiver know? | [Model and resource accounting](science/model.md) |
| When is the upper bound attainable? | [Geometry and the saturation proof](science/geometry.md) |
| Why does cycling three spins improve on pairs? | [Exact trine optimum and implementation](science/trine.md) |
| What does a common frame buy at six spins? | [Exact bound and binary receiver](science/shared_trine_pair.md) |
| How long must the frame remain stable to recover sensitivity? | [Shared and refreshed rotations](science/stability.md) |
| Which ideas come from earlier work? | [Related work](references/RELATED_WORK.md) |

## Learn and reproduce

Bartlett, Rudolph and Spekkens's *Reference frames, superselection rules, and quantum information* is the educational anchor. The [learning route](learning/README.md) develops the twirl and spin multiplicities before using them to understand the proofs. The [reading guide](llms.txt) points to the technical results and checks.

```sh
python3 -m pip install -r verification/requirements.txt
python3 verification/run_all.py
```

The [verification guide](verification/README.md) describes the finite matrix checks. The written proofs establish the general criterion and the large-array result.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
