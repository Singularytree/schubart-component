# From Schubart to retrograde revolution

[**Singularitree**](https://github.com/Singularytree) · Research preprint · v1.0.0 · 17 December 2026

[**Paper**](Schubart_Component.pdf) · [Results and scope](RESULT.md) · [Reproduce the checks](VERIFY.md) · [Review questions](REFEREE.md) · [Cite](CITATION.cff)

Three equal masses move in a plane under Newtonian gravity. At one end of the family, the middle body shuttles between the other two in Schubart’s collision orbit. At the distant end, a tight pair and a faraway third body revolve in opposite directions.

**Where does stability change between those two limits?** This preprint proposes a computer-assisted proof that each orientation of the marked Schubart component has exactly two transitions. Both occur where angular momentum reverses direction along the family.

![Angular momentum rises to the first fold, falls across the unstable interval and rises beyond the second fold.](stability.svg)

The figure uses the [stored predictors](research/atlas.json) for the first chart. The open circles mark the two transition orbits. The second chart continues toward infinite separation. The proof uses interval enclosures over whole panels. The [plotting script](plot.py) is only for illustration.

## What the proof proposes

- **Component.** In the space of labelled relative periodic orbits, each solution carries a specified return time modulo rotation. The component containing Schubart’s full two-collision period consists of the constructed curve and its reflection. The proposed classification allows competitors without the shooting symmetries.
- **Confinement.** Near every collision-free spectrally stable member, each neighbourhood containing all rotations of the orbit contains a positive volume of quasiperiodic motions that stay there for all time. Angular momentum may vary.
- **Counting.** At the reference energy and signed angular momentum 0.6 the result gives three distinct members, two spectrally stable and one unstable. [Section 26](Schubart_Component.pdf#page=28) gives the full count. Sections 27–30 give a separate growth bound for nearby periodic motions.

This statement concerns the planar equal-mass component with a specified period. It does not settle every interpretation of Hénon’s conjecture, imply Lyapunov stability or prove confinement at each exact resonant momentum.

## Reproduce the work

On Windows extract the archive and double-click **Verify.cmd**. The first stage checks file integrity and rational momentum bounds offline. The optional interval computation uses WSL2. On Linux, start with the same quick checks from the project root.

```sh
python3 -B verify.py
```

[VERIFY.md](VERIFY.md) covers the full replay, alternate rounding backend, independent numerical comparisons and ten partial Lean 4 results. The [primary run](research/replay.log) and [second run](research/second.log) cover all 50 intervals.

## Review status

**Proposed proof, open for independent review.** The two arithmetic implementations share the equations and error analysis. Independent rigorous interval enclosures of the two transitions and the outer limit would be especially useful. The full theorem has no Lean formalization.

[NOTICE.md](NOTICE.md) describes AI assistance and earlier work. No human peer review or priority claim is implied. Reports of errors, independent reproductions and earlier references are welcome.
