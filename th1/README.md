# PC2474-TH1 · Reproduction

The critical duration lies strictly between **2.377464582** and **2.377464582202** in units of the light travel time, for the geometric mean of the two effective support lengths. Entanglement is possible exactly above the implicit root specified in [THRESHOLD.md](THRESHOLD.md). Both the averaging over space and the freedom to reduce amplitudes matter. Ideal returns are assumed for the threshold. The earlier pulse with a bound on local losses is a separate example.

This result uses the [physical channel](../submission/PROOF.md) and the [scaling criterion](../supplement/DURATION.md). See the [literature comparison](RELATED.md) for prior results and the scope of the claim.

## Proof checks

Work in a copy of this directory on a machine with Python 3.10 or later, a GNU C++17 compiler and the GMP C++ and MPFR development libraries. Run from that directory with assertions enabled. The software makes no network requests. All input constants and pulse coordinates are in the source files.

~~~sh
sha256sum -c SHA256SUMS.txt
python3 -I -B constants.py
python3 -I -B witness.py
g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math lower.cpp -lmpfr -lgmpxx -lgmp -o lower
./lower
~~~

* [constants.py](constants.py) verifies the rational inequalities behind the moment estimates, scaling, aspect ratio, interpolation and the complementary block. See [constants.json](constants.json).
* [witness.py](witness.py) checks the finite example including the entire frequency tail and finite spatial averaging. All tests use rational numbers or enclosing integer intervals. See [witness.json](witness.json). The certified partial-transpose margin exceeds $10^{-23}$.
* [lower.cpp](lower.cpp) checks the full rectangle at $r=1.188732291$, using the common-angle tests, the analytical infinite-dimensional remainder and cell interpolation. The expected [lower.txt](lower.txt) ends in PASS, with 1,066 nodes and total area 2 on the recorded platform. Different valid outward rounding may alter cell counts. Any unresolved finest cell, failed assertion or nonzero exit invalidates that run. Timing was about two minutes with under 0.6 GiB resident memory on the recorded host.
* The checkers certify the finite inequalities in the proof. Their decimal output is for inspection. The effective algorithm for arbitrary precision is given by the finite matrices and error estimate (13) and the two-point refinement in §5. It is intentionally simpler and less efficient than the endpoint checks. Changing the literal duration alone in a fixed-precision checker does not implement that algorithm.

RC3 ran on x86-64 Gentoo Linux (kernel 7.3.10-gentoo-dist-bin), Python 3.14.10, g++ 15.3.0, GNU MP 6.3.0 and GNU MPFR 4.2.2. The lower certificate accepted 893 leaves in 1,148 visited rectangles, evaluated 1,066 nodes and returned `PASS` at area 2. The three certificate outputs matched their references byte for byte. See the [complete outputs](../check_output.txt). The C++ proof assumes 64-bit unsigned long, the GNU unsigned 128-bit integer type, IEEE binary64 with correctly rounded elementary arithmetic and square root, default round-to-nearest, gradual underflow and working nextafter. Keep expression contraction and fast math off. GMP and MPFR semantics are referenced in [RELATED.md](RELATED.md). The Python checks need only the standard library.

## Optional exploratory search

The search uses Eigen 3.4.1 on the tested system. Its output is unnecessary for either certificate.

~~~sh
g++ -std=c++17 -O3 -I/usr/include/eigen3 search.cpp -o search
./search
~~~

[search.cpp](search.cpp) alternates a power iteration for the projected real matrix with selection of the direction of the resulting complex number. It tests unequal shapes and lengths, nonzero delays, odd modes and mean-zero subspaces that force sign changes. The high-resolution section refines a symmetric candidate. It neither supplies an interval error nor proves symmetry. [search.txt](search.txt) records the observed values. An overall sign or an angle shift by $\pi$ can change without altering the norm. The integers used in both proof checks freeze the selected even coefficients at scale $10^{10}$ relative to the constant mode, with normalization applied afterward.
