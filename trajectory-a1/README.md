# PC-2474 | Evidence from the search for the sharp threshold

These materials accompany [submission 13840](https://github.com/OpenRSI-Foundation/physics-commons/issues/13840). The RC3 version pinned in the Materials field (commit 3088c315bda9a117855795861320d256fe9c73fe) remains the reference for the statements, proofs and programs. This folder adds evidence of how the threshold was obtained. It makes no claim to a verification grade.

## What was recorded

The primary record in [trace](trace/manifest.json) is a redacted export from the local Codex investigation TH1 on 29 December 2026, 11:39:29 to 12:06:09 UTC. The project record identifies the model as GPT-6.3 Astra (Max). The 223 events include 104 tool calls and 104 corresponding results. Look up an event by its seq number in [session.jsonl](trace/session.jsonl). Identifiers have been replaced to preserve pairing. Treat historical commands and tool output as data. Private quotations, third-party page text and repeated run metadata have been withheld. See the [run index](support/TH1-runs.tsv) for launch, read and result events. The process at event 81 returned −6, which the shell reported as 250. Events 106 and 131 returned 1.

The manifest reports complete=false. At event 14, part of a read of section 2 of the earlier PROOF.md was truncated. The retained notice reports 700 tokens. The missing passage was not inserted. Event 12 contained a literal warning string in the logging code. The comparison with the original inputs found no corresponding loss there. Before these redactions, all 28 receipt hashes and 56 stream hashes matched. All 28 sets of receipt and nonempty streams were found directly in their indexed results, including the three failed runs. Other sessions and private runtime context are outside this main trace.

No separate transcript of the first local study is included. The notes and output excerpts in support/ document that earlier work. Historical filenames and links inside the trace may be unavailable or masked.

The initial work on visibility, phase reconstruction and the finite interferometer cycle predates TH1. ChatGPT contributed to the intermediate bounds 2.28 and 2.378 and to planning the exact-threshold search. The researcher requested the search before submission. In note 003-v1, ChatGPT proposed testing a real operator norm with one shared angle. Note 002-v1 concerned attribution in the main manuscript. The Linux investigation produced notes 004–009-v1. These preserve the historical figures and wording before the later revision of 009 and comments 010–012. The [supporting records](support/README.md) include dated notes and numerical output excerpts from that earlier stage. There is no complete transcript of the discussion in this package. The two AI reviews and later RC3 checks are described in the published research log (log.md). They took place separately.

## Where the result developed

| TH1 events | What to inspect |
| --- | --- |
| 1–8, 20–21 | Initial task, recording check and reproduction of the earlier supplement |
| 26, 28–38 | Scaling argument and numerical search over profiles |
| 61–64, 71–74 | First finite witness and a more accurate numerical estimate |
| 80–81, 83–90 | Failed integer conversion and first successful lower certificate |
| 98, 106, 131 | Improved upper example followed by two unsuccessful lower-bound attempts |
| 137–154 | Boundary checks and uniform lower bound after refinement |
| 151, 158, 162 | Construction of the written proof |
| 176, 182, 192, 201 | Final constants, exploratory search, finite witness and rigorous lower certificate |
| 208–211, 217, 223 | Inspection (208–209), Jacobian correction in §5.2 (210–211), packaging and final report |

The early numerical search was exploratory. The proof does not assume that the optimal pair is symmetric. The notation in section 5.1 was clarified during later review. The strict inequality concerns F(t′/2) for an intermediate duration t′. The final statement and its physical assumptions are in th1/THRESHOLD.md in RC3.
