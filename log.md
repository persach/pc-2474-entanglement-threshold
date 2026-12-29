# PC-2474 · Research record

This retrospective summary draws on research notes and separate local session records. Times are UTC on 29 December 2026 where known. The first local study is documented by a cleaned contemporaneous journal. Coverage of its full original export has not been established.

## Initial local study

The cleaned research journal spans 08:04:31–08:33:35 UTC. Its copy in the archived research package and the retained text agreed byte for byte. The shell hypothesis came from an earlier planning discussion. The following entries are selected from that journal.

| UTC | Work and outcome |
|---|---|
| 08:04–08:11 | Compared the problem with Qian's conserved splitters and the published gauge calculations. The exterior axial kernel led to a proposed inverse from two visibility magnitudes. Spherical harmonics extended the construction to relative translations on a sphere. |
| 08:13–08:15 | Exact rational substitutions gave the finite switching, phase and vacuum-loss bounds for moving splitters. A smoother spatial density replaced the first spline example. Angular quadrature and direct time-domain values tested a finite numerical scan. |
| 08:16–08:22 | Derived the channel for matched preparations. Two independently driven centers defeated the proposed general one-position inverse. The one-position theorem was restricted to the aligned radial family. The calculation also treated a spherical branch difference and a reference-assisted readout. |
| 08:23–08:26 | A clamped-beam estimate gave the obstruction at two light travel times. A trial half-width of 1.2 did not pass the phase-only test. At half-width 1.24 the polynomial program with finite spatial smearing gave the bound 2.48002. |
| 08:27–08:28 | An independent spectral check missed the half weight at zero frequency. Halving the two endpoint weights restored agreement with the exact point phase to within $2\times10^{-15}$ rad. The analytic value was retained. |
| 08:28–08:33 | Identified the earlier axial susceptibility in Hu et al. and checked the Oxford copy of the published reference-assisted proposal after the publisher returned HTTP 403. The final unoptimized Python run reproduced the archived JSON. |

## ChatGPT discussion and duration supplement

The transfer of the initial archive failed. Five scientific files were available for the discussion. The early times are approximate. Around 09:13–09:17 the weighted moment estimates and a shorter finite pulse gave 2.28 and 2.378. The first pulse calculation assumed ideal local returns. The covariance term was needed for the certificate. By 09:21:28 both local return moduli could be as low as 0.999996. A trial loss of $5\times10^{-6}$ failed to give a positive lower bound. The two texts were prepared separately for review around 09:22–09:24.

## Review of the main manuscript and supplement

The first independent local Codex review (GPT-6.2 Astra, Max) recorded its main-text finding at 09:52:55 before opening the supplement. It supported the finite bounds and required attribution of the two-coherence cancellation to Szańkowski, Trippenbach and Cywiński, Eq. (5). The additional continuous scan recovers both directed phases. The reviewer also identified printed inequalities stronger than the assertions then in the main program. Trace binding at 10:12:21 required a later recovery. The recovered review contains shortened outputs.

## Threshold investigation

The author requested an investigation of the exact threshold before submission. A possible reduction to real operator norms was proposed in ChatGPT at the planning stage. The following entries refer to a separate local Codex investigation using GPT-6.3 Astra (Max).

| UTC | Step |
|---|---|
| 11:39–11:41 | Started the record and reproduced the duration supplement. Investigated strict crossing under a joint dilation of the profiles and delay. |
| 11:41–11:44 | Searched over independent shapes. Developed a frequency sampling argument by periodizing in the delay and bounding distant copies. |
| 11:45–11:46 | A degree-22 pulse at radius $10^{-11}D$ gave an upper bound of 2.37746459002. A later symmetric numerical search suggested 2.37746458208. The search did not establish optimality. |
| 11:48 | A conversion of a large integer to binary64 failed. Division was moved ahead of conversion. A first lower certificate used 1061 nodes. |
| 11:49–11:52 | An extended degree-80 pulse of radius $10^{-12}D$ gave 2.377464582202. Two lower-bound attempts left cells unresolved. The truncation parameters near level changes were refined. |
| 11:52–11:59 | The global obstruction was checked at 2.377464582. The analysis separated regularity of maximizers from entanglement at equality. A finite-matrix characterization and an effective error bound were written down. |
| 12:00–12:06 | The final lower program checked 1066 nodes. The upper program checked the finite amplitude. A Jacobian was corrected in the separate distributional discussion. |

## Independent review of TH1

A new local Codex session using GPT-6.2 Astra (Max) ran from 12:34:59 to 12:58:15. It reproduced the four TH1 outputs, checked the geometry of all 893 accepted cells, and independently evaluated the tightest node and the finite example. The other nodes rely on the inspected and rerun author verifier. The review identified an ambiguity in the argument of $F$. Section 5.1 now specifies $F(t'/2)>1$ for an intermediate duration $t'$. These activities are AI-assisted checks, separate from the discovery record.

The technical handoffs describe shortened tool outputs in the TH1 research and review exports. The first study has a cleaned journal and a documented interim snapshot. For the ChatGPT discussion the available record includes dated notes and later handoffs. This chronology is selective.

## RC3 editorial work and reproduction

The RC3 Codex session (GPT-6.2 Astra, Max) verified the 22 input hashes before editing. The direct rational comparisons added to `gate` and `fast_gate` check the published phase, noise, duration and witness bounds. Between 13:56:49 and 13:58:50 UTC the two main Python programs and the three TH1 certificate programs ran with assertions enabled. The lower program used the recorded GNU C++17 flags. All five exited successfully. Four outputs matched byte for byte. The duration supplement differed only in 42 line endings. Its JSON values matched exactly. The lower run covered area 2 with 893 accepted leaves, 1,148 visited rectangles and 1,066 nodes. The earlier independent Eigen run remains the record for the exploratory search.

RC3 checked the definitions of delay, block signs, stress regularity and the energy after spatial averaging against the reviewed manuscript. The theoretical statement and both numerical endpoints were retained. The [recorded outputs](check_output.txt) and [reproduction commands](README.md) document this replay. The discovery and two reviews are dated separately above.
