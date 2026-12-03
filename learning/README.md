# Learn frame-blind differential sensing

A calibrated source prepares spins for a known array of sensing directions. The receiver sees the same unknown rotation on all returned spins. Which part of a small, signed signal can the receiver recover using only relations among the spins?

1. Start with the [Bartlett–Rudolph–Spekkens bridge](BARTLETT_RUDOLPH_SPEKKENS_BRIDGE.md). Its worked two-spin example gives a complete signed experiment with one SWAP readout.
2. Follow the [30-milestone map](MILESTONES.md) from local spin generators to the geometric-median bound, the exact trine experiment, the [six-spin receiver](../science/shared_trine_pair.md), and the repeated-array comparison.
3. Read the [model](../science/model.md) and [geometry proof](../science/geometry.md) for the exact scope and assumptions. The [trine proof](../science/trine.md) and [frame-lifetime analysis](../science/stability.md) develop the two concrete architectures.

The source knows the sensing axes and the receiver knows the site labels. The unknown rotation acts after sensing. These distinctions make the relational readout possible and determine which sensor slots count.
