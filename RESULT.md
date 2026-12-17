# What is being claimed?

In the planar Newtonian problem with three unit masses, fix negative energy, zero total momentum and the centre of mass at the origin. A labelled relative orbit returns after a common rotation, with the original labels restored. Its mark is a specified positive physical return time. The paper takes the connected component through the Schubart orbit with its full two-collision mark. Binary collisions are regularized for continuation.

## A proposed classification

The component consists of one path and its planar reflection. Every mark on it is the shortest positive return modulo rotation. On each orientation two folds of angular momentum separate the stable ends from an unstable middle. The [first chart](Schubart_Component.pdf#page=15) uses the middle body's signed launch height, denoted by b. The second chart changes scale to treat arbitrarily distant retrograde configurations.

| Fold | Height b on the chosen orientation | Magnitude of angular momentum at the reference energy |
|---|---|---|
| Local maximum | (0.410, 0.411) | (0.736675, 0.736684) |
| Local minimum | (0.717, 0.719) | (0.522667, 0.522678) |

For a given nonzero signed momentum, let ℓ be its magnitude. Denote the two actual extremal magnitudes by low and high. The proposed counts within this component are

| Range | Regular stable | Unstable | Defective fold | Total |
|---|---:|---:|---:|---:|
| 0 < ℓ < low | 1 | 0 | 0 | 1 |
| ℓ = low | 1 | 0 | 1 | 2 |
| low < ℓ < high | 2 | 1 | 0 | 3 |
| ℓ = high | 1 | 0 | 1 | 2 |
| ℓ > high | 1 | 0 | 0 | 1 |

Zero momentum gives the Schubart collision orbit. The two folds have a defective multiplier at +1. The proof includes them in the volume statement by taking limits, without claiming bounded linearized motion at them.

## Two consequences

1. **Quasiperiodic confinement.** For every collision-free spectrally stable member, each rotation-saturated open neighbourhood of its trajectory contains a set of positive finite phase volume of quasiperiodic motions on invariant four-tori confined there for all time. There is also a measure statement on the energy shell. Nearby momenta are allowed.
2. **Periodic motions.** For each fixed 0 < ε < 1 and every sufficiently large integer N, the paper proposes at least c N^(3−ε) distinct labelled inertially periodic motions in such a neighbourhood, up to phase and rotation. N counts local section visits during the least reduced period. The section, positive constant and threshold depend on choices. No prescribed topological word or stability of these motions follows.

## Proof map

| Pages | Argument | Files |
|---|---|---|
| 2–14 | Regularized seed, twist, propagation and KAM | [Seed](research/main.py), [twist](research/twist.py), [reversal](research/reversal.py) |
| 15–23 | Interval continuation, stability, outer scaling and tails | [Atlas](research/atlas.json), [driver](research/continuum.py), [folds](research/folds.py), [outer signs](research/tail_test.py) |
| 24–28 | Local rank, global closedness, primitive periods and counts | [Rank tests](research/rank.py), [bounds](research/momenta.py), [partial formalization](research/Lean/Component.lean) |
| 29–33 | Finite-order resonance exclusions and periodic motion count | [Symbolic tests](research/limits.py) |

## Historical scope

[Hénon (1976)](https://doi.org/10.1007/BF01228647) already described stability at both ends numerically. The proposed contribution is a computer-assisted classification and a positive-volume statement for the specified component. The interpretation of Hénon’s remark uses the quotation on p. 13 in [Janković et al. (2020)](https://www.scl.rs/papers/MJankovic_2020_CPC.pdf). The original p. 282 was unavailable in full. [Janković and Dmitrašinović (2016)](https://arxiv.org/abs/1604.08358) discuss the broader BHH terminology. This study makes no universal claim for every such orbit, unequal masses, spatial perturbations or fixed-momentum stability at every resonance. Priority remains open.
