# ModEcho: running log
Status: in progress
Started: 2026-12-23

## Design
- `src/modecho/reads.py`: modBAM to a molecules x sites matrix of probabilities, so the confidence cut-off can change without re-reading files. Unknown is kept apart from unmodified, because treating "not looked at" as "unmodified" would invent links.
- `src/modecho/links.py`: association for every pair of sites, in both directions.
- `src/modecho/null.py`: technical association by distance, and the five labels.
- `experiment/baselines.py`: published rules rebuilt from their Methods, to compare against.
- `experiment/`: the protocol's data and scoring. It is not part of the installed package, so the tool never depends on one dataset.

## Log
- 2026-12-23: first preflight run (51422288824) failed after 18 s: the archive server dropped the connection and the download code took that for the end of the file. No data were read. Fixed with `experiment/download.py`, which resumes at the same byte and stops with an error if the file changes or the server stays down.
- 2026-12-23: protocol draft 2. The main question is now false exclusion, tested in both directions against the September 2026 rRNA preprint's method. Simulation showed 500 molecules could miss a real hiding artefact, so the main depth is 2,000 and a "rare" answer also needs a small measured effect.
- 2026-12-24: second preflight (51422663082) hit its 240 min limit with nothing saved. Third (51469295208) finished 2 of 33 samples, then stopped after 8 failed attempts in a row on the archive server. Now: 8 connections, up to an hour of waiting without progress, each sample saved as it finishes, and the calls kept so the full run does not download again. No rates were computed.

## Next step
Read the preflight result, then lock docs/PROTOCOL.md, then the full run.
