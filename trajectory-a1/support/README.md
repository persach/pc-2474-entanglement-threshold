# PC-2474 | Supporting records, 29 December 2026

These are historical notes, selected outputs and an index for the TH1 discovery run. They are supplementary evidence. A session record requires the underlying timestamped messages, tool calls and results.

## Before TH1

- [audit-log.ru.md](audit-log.ru.md) is the ChatGPT working log for the duration supplement, with the original caveat about approximate early times. It explains the move from 2 and 2.48002 to 2.28 and 2.378. The trial with a local loss of 0.000005 failed to certify a positive bound. That alone does not establish separability.
- [lower-bound-output.txt](lower-bound-output.txt) and [pulse-scan-output.txt](pulse-scan-output.txt) are surviving excerpts of exploratory output. Only the latter contains its own absolute timestamp. No timestamps have been added to the former.
- The published chronology (log.md in the fixed version linked from [issue 13840](https://github.com/OpenRSI-Foundation/physics-commons/issues/13840)) gives context for the first study, the two reviews and editorial checks.

## Threshold search

[CHRONOLOGY.ru.md](CHRONOLOGY.ru.md) and the [six Russian idea notes](ideas/) are original files from the author’s TH1 package, preserved byte for byte. Their historical values and open questions are retained.

| Note | Development |
| --- | --- |
| 004-v1 | Strict crossing under joint dilation |
| 005-v1 | Frequency discretization by periodizing the delay response |
| 006-v1 | First finite-source upper bound, later improved |
| 007-v1 | Two angular tests and interpolation for the lower bound |
| 008-v1 | Distinction between attainment in the energy space and regularity of physical sources |
| 009-v1 | Effective limiting construction and the narrower interval |

## Execution index

[TH1-runs.tsv](TH1-runs.tsv) is a projection of the retained 28-run audit. Columns identify the UTC start and end, launch call, output-reading call, result event, exit status, numerical command, stream lengths and digests. The interpreter placeholder @python means the Python executable used by the local wrapper. Some processes were polled. A row is a run, so a call can appear in more than one row. The three early failures at events 81, 106 and 131 are intentional entries. The first is a conversion failure. The next two left unresolved cells.

The five marked output comparisons use the RC3 files at commit 3088c315bda9a117855795861320d256fe9c73fe. Events 176, 182, 192 and 201 match the published bytes. The event 21 digest matches after converting the 42 CRLF line endings of supplement/threshold.json to LF. This comparison checks recorded output identity. It does not rerun or certify the scientific argument.
