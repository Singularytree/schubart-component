# From Schubart to retrograde revolution

[**Singularitree**](https://github.com/Singularytree) · Research preprint · v1.0.0 · 17 December 2026

[**Paper**](Schubart_Component.pdf) · [Results and scope](RESULT.md) · [Reproduce the checks](VERIFY.md) · [Review questions](REFEREE.md) · [Cite](CITATION.cff)

**We propose a computer-assisted proof of a precise form of Hénon’s 1976 conjecture** for three equal masses moving in a plane. Our claim is that near every collision-free, spectrally stable member of the marked Schubart family, quasiperiodic motions occupy a positive volume of phase space. These motions stay nearby for all time when we include all rotations of the reference orbit and allow angular momentum to vary.

## Our contribution

[Hénon’s numerical study](https://doi.org/10.1007/BF01228647) found stable orbits at both ends of this family. At one end, the middle body shuttles between the other two in Schubart’s collision orbit. At the distant end, a tight pair and a faraway third body revolve in opposite directions.

We trace the family between these limits using interval arithmetic. We give an argument that our curve and its reflection exhaust the connected component through Schubart’s full two-collision period. Along each orientation, we identify **exactly two changes of stability**, both at turning points of angular momentum.

![Angular momentum rises to the first fold, falls across the unstable interval and rises beyond the second fold.](stability.svg)

The figure uses the [stored predictors](research/atlas.json) for the first chart. The open circles mark the two transition orbits. The second chart continues toward infinite separation. The proof uses interval enclosures over whole panels. The [plotting script](plot.py) is only for illustration.

## What we claim and how to check it

- **Component.** We keep track of the time each labelled orbit takes to return up to a common rotation. Our argument allows competing solutions that lack the symmetries we used to find the curve. See [sections 22–25](Schubart_Component.pdf#page=24).
- **Confinement.** We combine a twist calculation at the regularized Schubart orbit with analytic continuation and KAM theory. We include the transition orbits by taking limits from nearby stable intervals. See [sections 4–8](Schubart_Component.pdf#page=5) and [section 15](Schubart_Component.pdf#page=17).
- **Counting.** At the reference energy and signed angular momentum 0.6, we find three distinct members. Two are spectrally stable and one is unstable. [Section 26](Schubart_Component.pdf#page=28) gives the full count. Sections 27–30 give a separate growth bound for nearby periodic motions.

This statement concerns the planar equal-mass component with a specified period. It does not settle every interpretation of Hénon’s conjecture, imply Lyapunov stability or prove confinement at each exact resonant momentum.

## Reproduce the work

On Windows extract the archive and double-click **Verify.cmd**. The first stage checks file integrity and rational momentum bounds offline. The optional interval computation uses WSL2. On Linux, start with the same quick checks from the project root.

```sh
python3 -B verify.py
```

[VERIFY.md](VERIFY.md) covers the full replay, alternate rounding backend, independent numerical comparisons and ten partial Lean 4 results. The [primary run](research/replay.log) and [second run](research/second.log) cover all 50 intervals.

## Review status

**This is an AI-assisted proof proposal by Singularitree, open for independent review.** The two arithmetic implementations share the equations and error analysis. Independent rigorous interval enclosures of the two transitions and the outer limit would be especially useful. The full theorem has no Lean formalization.

[NOTICE.md](NOTICE.md) describes AI assistance and earlier work. No human peer review or priority claim is implied. Reports of errors, independent reproductions and earlier references are welcome.
