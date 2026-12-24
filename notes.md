# ModEcho: running log
Status: in progress
Started: 2026-12-23

## Design
- `src/modecho/reads.py`: modBAM to a molecules x sites matrix of probabilities, so the confidence cut-off can change without re-reading files. Unknown is kept apart from unmodified, because treating "not looked at" as "unmodified" would invent links.
- `src/modecho/links.py`: association for every pair of sites, in both directions.
- `src/modecho/null.py`: technical association by distance, and the five labels.
- `src/modecho/cli.py`: the `modecho` command. It judges the whole file at once, so the 5% limit on false discoveries covers the table. It refuses calls from a model whose false signal was not measured.
- `experiment/baselines.py`: published rules rebuilt from their Methods, to compare against.
- `experiment/`: the protocol's data and scoring. It is not part of the installed package, so the tool never depends on one dataset.

## Log
- 2026-12-23: first preflight run (51422288824) failed after 18 s: the archive server dropped the connection and the download code took that for the end of the file. No data were read. Fixed with `experiment/download.py`, which resumes at the same byte and stops with an error if the file changes or the server stays down.
- 2026-12-23: protocol draft 2. The main question is now false exclusion, tested in both directions against the September 2026 rRNA preprint's method. Simulation showed 500 molecules could miss a real hiding artefact, so the main depth is 2,000 and a "rare" answer also needs a small measured effect.
- 2026-12-24: second preflight (51422663082) hit its 240 min limit with nothing saved. Third (51469295208) finished 2 of 33 samples, then stopped after 8 failed attempts in a row on the archive server. Now: 8 connections, up to an hour of waiting without progress, each sample saved as it finishes, and the calls kept so the full run does not download again. No rates were computed.
- 2026-12-24: fourth preflight (51476749463) saved 32 of 33 samples, then ended with an error: the BAM of barcode 26 (m6A) could not be read to the end. Cause not established. All samples, m6A ones included, hold only pseudouridine calls. Protocol draft 3 therefore covers pseudouridine only; its 18 samples are complete. The analysis now refuses an incomplete set of files. No rates were computed.
- 2026-12-24: protocol locked (draft 3, unchanged apart from the status line).
- 2026-12-24: full run 51491979977. False exclusion: unclear (5.6%). G1, G2 and G3 pass. Repeating it on another computer gave identical numbers. See docs/RESULTS.md.
- 2026-12-24: command-line tool. On the real BAM of barcode 43, all 28,761 pairs had the same counts as the files used in the planned test.
- 2026-12-24: looked at the human files of the same study: they are ribosomal RNA. Counting testable sites in replicate 1 (no links computed) showed that limiting reads per transcript starves long RNAs whose reads are short pieces. The limit now applies to depth at each position. Test plan 2 drafted.
- 2026-12-24: test plan 2 locked, with its scoring code (`experiment/natural.py`) tested on simulated and synthetic data only.
- 2026-12-24: natural run 51495549374 passed. False alarms 1.5% on human rRNA (usual test 6.6%), answers for 96.5% of pairs. See docs/RESULTS_2_natural_rna.md.
- 2026-12-24: counted testable pairs in human messenger RNA (HEK293, ENA PRJEB111137, chromosome 19, two replicates; no links computed). Pairs 4 to 50 nt apart: m6A with m6A 175 and 193, m6A with pseudouridine 55 and 65, pseudouridine with pseudouridine 15 and 21. m6A is therefore the next mark to add.
- 2026-12-24: m6A trial prepared (`notebooks/m6a_trial_colab.ipynb`). The archive holds m6A at known levels only as raw signal, in 22 GB files. `experiment/raw_slice.py` takes the first reads of one of them without downloading the rest.

## Next step
Run the m6A trial, then decide whether to measure the m6A false signal.
