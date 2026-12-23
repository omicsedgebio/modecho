# ModEcho: running log
Status: in progress
Started: 2026-12-23

## Design
- `src/modecho/reads.py`: modBAM to a molecules x sites matrix. Unknown is kept apart from unmodified, because treating "not looked at" as "unmodified" would invent links.
- `src/modecho/links.py`: association for every pair of sites.
- `src/modecho/null.py`: technical association by distance, and the four labels.
- `experiment/`: the protocol's data and scoring. It is not part of the installed package, so the tool never depends on one dataset.

## Next step
Run the preflight workflow, then lock docs/PROTOCOL.md, then the full run.
