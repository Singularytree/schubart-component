# Verification guide

## Quick checks

On Windows extract the whole project first and double-click **Verify.cmd**. Choose N after the offline checks to stop there, or Y to run the primary computation in WSL2. If using the command line from the project root, run

    python -B verify.py

This uses Python 3.10+ and its standard library. It checks the SHA-256 manifest, atlas structure and archived log summaries and recalculates both momentum ranges exactly, assuming the boxes from the ODE proof. A successful quick check does not re-integrate the orbits. The offline checks do not publish anything.

## Full primary replay

On x86-64 Linux, use CPython 3.12 with g++ and venv. The measured environment used CPython 3.12.16 and g++ 14.2.0. From the repository root run

    sha256sum -c SHA256SUMS
    cd research
    python3 -m venv ~/schubart-venv
    source ~/schubart-venv/bin/activate
    python -m pip install --only-binary=:all: -r requirements.txt
    python -B -u verify.py

The repository manifest covers files in the root and research/. The research driver works in a temporary directory. It regenerates the certificate, compares its enclosures to return.json, checks the cubic twist, computes the reversal route, repeats scalar shooting separately, verifies both charts over all 50 intervals, runs controls and exits nonzero on failure. The default is six processes for continuation. Set SCHUBART_WORKERS=2 on smaller machines. From the same research/ folder the optional commands below add two nonrigorous numerical comparisons.

    python -m pip install numpy==2.3.5 scipy==1.17.0
    python -B -u verify.py --diagnostic

The optional Windows replay runs these same Linux tools inside WSL2 Ubuntu with Python 3.12, g++ and python3-venv already installed. It was prepared on Linux and has not been tested on Windows. Public dependency installation requires access to the package index. The verification programs themselves are offline. From a separate build directory the PDF builds with pdflatex on Schubart_Component.tex under TeX Live with AMS, geometry, xcolor and fancyhdr.

## What to inspect

- flow.py and transport.cpp define the interval Taylor graph and step bounds. build.py links the FLINT library in the pinned binary wheel. The kernel assumes the LP64 48-byte real ball layout used by that wheel. Check the ABI and decimal conversions before porting. For the seed the proof uses Arb balls and exact rational inequalities. The continuation adds a separate outward interval kernel described on page 23.
- section.py builds the input constraints, post-flow time adjustment and exchange. main.py performs the proof calculation. In return.json each of the four rows holds 35 real balls in increasing total degree, then combinations with replacement of indices 0 to 3 in lexicographic order. The order of variables is (a−2,b,c,g). Angular derivatives are computed live. The stored jet alone is insufficient to identify a physical solution.
- twist.py evaluates the normal form on the regenerated jet. reversal.py reconstructs the jet via a quarter arc, an inverse and two reversals. These two methods share the interval transport and normal form software. other_root.py independently encloses the scalar shooting solution with Python FLINT, without C++. controls.py uses known integrable rotations and corrupt jets.
- diagnostic.py is optional. It solves a fresh shooting problem and estimates the twist by complex circle sampling, Fourier decomposition and polarization. It imports no interval solver. propose.py optionally regenerates the original starting guess with mpmath 1.3.0. Neither program is part of the proof.
- replay.log records the integrated run with diagnostics before packaging. reversal.log records the original reversal result. Times include elapsed seconds and peak child KiB on Linux. Expect machine variation. Digest checks establish integrity only.
- atlas.json stores the continuation predictors, mesh, radii, model degrees, step counts, orders and inner stability tests. See p. 21 for conventions. continuum.py builds box.cpp and runs join.py, models.py, panels.py, folds.py, outer.py and tail_test.py. The two rows marked open invoke a second derivative check. They identify unique crossings rather than leaving those rows undecided. falsify.py corrupts the mesh and a predictor after the digest check.
- check_physical.py runs a floating comparison in physical coordinates. physical.log and continuation.log are separate runs. Scripts under exploratory/ are optional numerical tools for generating predictors. No fit or sample is trusted. The supplied atlas is input to the verification.

## New checks in Revision 3

The central change in panels.py makes the minus-one exclusion obligatory even on unstable arcs. See sections 22–26 for its use. From research/ run the supporting checks below in addition to the main driver.

    python momenta.py
    python -m pip install sympy==1.14.0
    python rank.py
    python limits.py

momenta.py verifies rational ranges from the input polynomials. It assumes the root inclusions computed by verify.py. rank.py tests identities using an independent symplectic parametrization and an unstable control. limits.py checks the exact leading coefficients at the outer end, two intentional mutations, and finite examples of the winding count. See their matching .log files. These checks complement the arguments on paper. The previous_ logs and the standalone continuation.log, physical.log, reversal.log, arithmetic.log are historical controls from revision 2. Current runs are in replay.log, second.log, Lean/Lean.log and the three files named above.

## Additional arithmetic checks

From research/ in the same Linux environment, run

    python arithmetic_test.py
    python second.py

The first compiles and tests five primitives per backend against exact rational inequalities. The second builds a temporary copy of the segment kernel with endpoints.inc substituted for the scalar arithmetic and repeats the entire continuation plus two corruptions. It requires GCC on x86-64 with SSE2. It sets MXCSR to upward rounding only during each segment and restores it on exit. This path shares the time recurrence, truncation arguments and Python checks with the primary implementation. The main driver does not invoke these extra runs. See arithmetic.log and second.log.

## Lean

research/Lean/ contains the partial supplement. In that directory with elan, git, Python and Lake available, use

    lake update
    lake exe cache get
    lake env lean Branch.lean
    lake env lean Component.lean
    lake env python3 check.py

Alternatively set PATH to the Lean 4.24.0 bin directory and LEAN_PATH to the Mathlib v4.24.0 and dependency build libraries and run python3 check.py directly. This direct route was used on Linux. Lean/Lean.log contains the result. The driver requires rejection of a false stronger inequality and a broken recurrence. Five Component.lean results cover finite telescoping, rank, injectivity, block surjectivity and propagation of the primitive-period condition. The other five results cover abstract propagation, transfer, a conditional determinant inequality, spectral factorization and uniqueness of a zero under a monotonicity assumption. See pages 14 and 33 for their scope. Lean imports Mathlib and trusts the kernel and the standard propext, Classical.choice and Quot.sound principles. The analytic and computational parts of the theorem require external review.

## Expected results and limits

The expected output includes `PASS 41 inner and 9 outer panels, bridge, two folds and tail`, rejection of the altered mesh and predictor, and `PASS computations`. The two transition panels have additional tests. A row printed as `open` during the initial sign test is handled by the subsequent fold calculation. The chart at q = 0 represents limiting equations only.

The primary replay with diagnostics took 543.87 seconds on a Linux x86-64 Xeon Platinum 8370C with six continuation workers. Peak reported individual child RSS including the compiler was 228,440 KiB. The alternate arithmetic run took 280.72 seconds, with a peak child RSS of 124,084 KiB. These measurements include machine contention. Times will vary. See [the recorded primary run](research/replay.log), [the alternate run](research/second.log) and [the Lean log](research/Lean/Lean.log).

Use a clean checkout for integrity checks. Build paper outputs outside the repository. Avoid replacing a saved proof log with your own output. On Windows, if you need to run Linux commands manually, open Ubuntu inside the extracted folder and use the Linux instructions above. Native Windows compilation and other CPU architectures have not been tested.

The public edition retains the reviewed research programs and their data byte for byte. Documentation and the authorship and review disclosures on pages 13 and 33 were edited for release. See [REFEREE.md](REFEREE.md) for the strongest open verification questions.
