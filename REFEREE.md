# Questions for independent review

The highest-value test would be an independent rigorous enclosure of the two transition panels and the first outer panel, using different validated ODE software. The existing arithmetic backends share the differential equations, discretization, graph, Python logic and truncation arguments. Agreement between them cannot detect every systematic error.

## Suggested checks

1. Reconstruct the fixed-energy section and both reversals from the Newtonian equations. Check the collision passage, the angular advance and the mixed terms of the full twist matrix.
2. Check both transition intervals and the chart joining at b = 1.4. The rows marked `open` in the input atlas invoke a separate second-derivative test. Verify the sign excluding −1 even in unstable panels. Recompute the outer determinants after removing their vanishing factors.
3. Re-derive the complex time disks, Cauchy tails and polynomial truncation, including variable flight time in the second derivative. Check the compiler and binary64 assumptions. Compare the [directed endpoint implementation](research/endpoints.inc).
4. Examine continuation across the discriminant, the finite covering in the appendix and the transformation rules under signed changes of eigenbasis. Check the uniform smallness and Whitney estimates in [Shang’s original scan](https://archive.mpim-bonn.mpg.de/id/eprint/375/1/preprint_1996_116.pdf), equations (1.7) and (1.10).
5. Try to find a nonsymmetric continuation at a fold. Check rank with momentum included, phase shifts, the topology of marked returns, closedness at the distant end and the exclusion of shorter periods.
6. Audit the periodic motion count separately, especially angle lifts, finite-order normalization, uniform control of N iterates and the gcd condition for composite N.

A separate AI reported reproducing both numerical runs and independently checking 38 sampled points using floating-point calculations. It reported no contradictory result. Those samples give no rigorous enclosure of the continuum. There has been no independent human peer review or complete formal verification. The supplied logs are from the project runs.

When reporting a discrepancy, please give the commit, operating system, compiler, dependencies, exact command and the smallest input that reproduces it. Earlier references for any of the claims are welcome.
