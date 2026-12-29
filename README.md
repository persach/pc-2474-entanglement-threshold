# Gravitational phases from visibility scans and a sharp entanglement threshold

**Oleg Grudinov · Independent researcher**  
[OpenRSI Physics Commons · PC-2474](https://openrsi.foundation/openrsi-physics/commons/p/PC-002474/) · Partial theoretical result

For matched physical preparations, controls and measurements in linearized gravity, harmonic quantization and a description with the constraints solved and two transverse-traceless polarizations give the same register statistics. The scalar potential contributes to the measured phase. These statistics cannot identify an independent scalar excitation.

## When can the two registers first become entangled?

Consider two aligned sources in the Minkowski vacuum. Each laboratory has a single fixed center and a radial generator of the conserved branch difference, including the control stresses. The enclosing balls are disjoint. Let $D$ be the center separation and $T_A,T_B$ the lengths of the smallest closed intervals containing the effective temporal supports after spatial averaging.

Assume ideal factorized local returns and the freedom to reduce both source amplitudes by a common factor. At actual duration $t=c\sqrt{T_AT_B}/D$, an entangled output from some separable input exists **if and only if** $t>t_*$. The [threshold theorem](th1/THRESHOLD.md) gives

$$
2.377464582<t_*<2.377464582202.
$$

The threshold is twice the unique root of $\lim_{n\to\infty} F_n(r)=1$ on $1\le r\le6/5$. Section 4 defines the finite matrices and bounds their error. Section 5 gives an algorithm for arbitrary precision. At equality the maximum normalized response in the supported energy space is one, and every separable input remains separable. Compact programs with a square-integrable axial stress difference in either lab can approach that response only as a limit. Section 5.1 shows how to fill each prescribed duration above the threshold. The lower certificate covers independent profiles of either sign, unequal durations and arbitrary delays. Symmetry of an optimizer is not assumed or established.

The [earlier pulse](supplement/DURATION.md) at $t\le2.378$ works for both factorized local return moduli at least $0.999996$. This tolerance is specific to that example. The exact threshold with unavoidable return losses or fixed amplitudes is outside the result.

## Measurements and scope

The [main manuscript](submission/PROOF.md) reconstructs both directed gravitational phases from a continuous finite-delay scan of two joint coherence magnitudes on an enclosing sphere. Stability holds mode by mode. One placement suffices for the aligned single-center family. Two independently driven centers give a counterexample at one placement. Cross-noise extraction by the log ratio has a [two-qubit spectroscopy precedent, Eq. (5)](https://arxiv.org/pdf/1507.03897v1#page=2).

The translating splitters in [Qian's geometry](https://github.com/OpenRSI-Foundation/physics-commons/issues/3112) are a different experiment. For a finite cycle including recoil, switching, retardation and radiation, the centered Pauli witness exceeds $1.799$ at local return moduli of at least $0.9$, with separable bound $1$. The single-center threshold does not cover this geometry. All claims concern prescribed histories. Experimental realizability and the wider PC-4 question remain open.

## Reproduction

From the unpacked candidate root, use Python 3.10+ and assertions enabled. The global lower certificate additionally needs a 64-bit GNU/Linux environment meeting the [arithmetic assumptions](th1/README.md), a GNU C++17 compiler and development libraries for GMP, GMP C++ and MPFR.

```sh
out=$(mktemp -d)
sha256sum -c SHA256SUMS.txt &&
(cd submission && python3 -I -B check.py) > "$out/main.json" &&
(cd supplement && python3 -I -B threshold.py) > "$out/duration.json" &&
(cd th1 && sha256sum -c SHA256SUMS.txt) &&
(cd th1 && python3 -I -B constants.py) > "$out/constants.json" &&
(cd th1 && python3 -I -B witness.py) > "$out/witness.json" &&
(cd th1 && g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math lower.cpp -lmpfr -lgmpxx -lgmp -o "$out/lower") &&
(cd "$out" && ./lower) > "$out/lower.txt"
```

Compare [main](submission/results.json), [duration](supplement/threshold.json), [constants](th1/constants.json), [finite witness](th1/witness.json) and [lower certificate](th1/lower.txt). Compare exact fractions as rational numbers. Diagnostic decimals, subdivision counts and line endings can depend on the platform. The lower certificate must cover the entire rectangle with no unresolved cells and print `PASS`. The [RC3 check output](check_output.txt) contains the full recorded stdout, exit status, stderr and reference comparison for each check. The optional Eigen search is exploratory. The programs are author checks and rely on the analytic arguments.

See the [main references](submission/RELATED.md), [duration analysis](supplement/DURATION.md), [threshold references](th1/RELATED.md) and [reproduction details](submission/README.md).
