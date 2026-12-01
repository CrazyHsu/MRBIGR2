# Run harness changelog

## 2026-10-11 — early quota reset; last two replacement runs around the clock

- Status before the restart:
  - formal06, positive formal04 and formal07 completed (all with final reports; no stopped subagents).
  - formal08 was paused by a weekly limit at turn 2 (2026-10-10 18:24; announced reset 2026-10-15 07:05).
  - The queue (`queue_20261008T1253Z.log`) was sleeping until 2026-10-15 00:00.
- The investigators reported that the quota had been reset. A test call at 16:00 succeeded.
- Actions:
  - the sleeping queue was stopped (no run in progress; skills already restored);
  - `formal08/transcripts/resume_not_before.txt` was set to the restart time;
  - a window was added to `extra_windows.txt`: `2026-10-11T16:00/2026-10-16T10:00/2026-10-16T10:00`;
  - the queue was restarted with formal08 and formal09.

## 2026-10-08 — replacement queue interrupted by the end of the Claude session

- The replacement queue (`queue_20261008T0153Z.log`) started two_agent_anonymous formal06 at 09:55 CST.
  - Turn 1 (Stage 1) completed at 10:56.
  - Turn 2 hit a usage limit at 11:00, and drive_run waited for the reset at 14:55.
- During that wait the Claude session that hosted the queue ended, and the queue was killed. The run had
  no turn in progress and no continuation had started. The skills stayed hidden, because the restore
  trap did not run.
- At 20:53 CST:
  - skills restored;
  - formal06 recorded as `paused_usage_limit_at_turn_2`, which is what drive_run would have written
    (resume time 14:55, already past);
  - `finish_run.sh` run for the RO-Crate export and file hashes;
  - queue restarted with the same five items.

  formal06 resumes at turn 2 with the usual continuation message.

## 2026-10-06 — two-agent runs: background subagents stopped; harness fix

**Audit after the queue finished.** All eight two-agent formal runs were marked completed (11:43 CST).
Five of them have no `results/final_report.md`:

| Run | MCP calls | Delegations | Subagents stopped |
|---|---|---|---|
| anonymous formal02 | 116 | 6 foreground | 3 (plus 2 that failed on a usage limit) |
| anonymous formal03 | 28 | 3 background | 4 |
| anonymous formal04 | 48 | 6 background | 6 |
| anonymous formal05 | 176 | 4 foreground | 2 |
| positive formal03 | 160 | 6 background, 2 foreground | 4 |

**Cause.**
- In Claude Code 2.1.285 a subagent running in the background is stopped when the orchestrator ends
  its turn. It runs in the background either because the orchestrator set `run_in_background`, or
  apparently automatically for long tasks, judging from the stopped foreground delegations in
  formal02 and formal05.
- smoke02 had shown the opposite on 2.1.283. smoke03, on 2.1.285, ran only short synchronous
  subagents and so did not catch this.
- drive_run treated any turn that ended without error as a success.

**Fix.**
- `run_turn.sh`: `CLAUDE_CODE_DISABLE_BACKGROUND_TASKS=1` and `CLAUDE_CODE_DISABLE_MCP_TASK_BACKGROUND=1`
  when `run_meta.json` sets `disable_background_tasks`. New mode `incomplete <k>` (prompt
  `prompts/incomplete_stage.md`, label `turn<N>.inc<k>`).
- `drive_run.sh`: when `require_final_report` is set and the last turn leaves no report, the session
  gets up to two incomplete-stage continuations. Usage limits are handled as before. The new status is
  `stopped_incomplete_at_turn_N`.
- `new_run.py`: two-agent arms set both fields (`require_final_report` only for the task arms), and
  copy and hash the incomplete-stage prompt.
- Agent definitions and task prompts are unchanged.

**Checks.**
- Self-test 31/31: 7 new cases for the incomplete-stage logic.
- smoke04 (`two_agent_smoke_bg`): the subagent tool exposes no `run_in_background`, and a 9-minute
  `calculate_kinship` delegation blocked the orchestrator until the report came back. No subagent was
  stopped.

## 2026-10-04 — around-the-clock window for the two-agent series

- The two-agent queue started at 00:55 CST with the default night windows (log
  `queue_20261003T1655Z.log`).
- At the investigators' request, runs now start around the clock until 07:00 on 8 October.
- `queue_window.py` now also reads one-off windows from `extra_windows.txt` in this folder (overridable
  with `QUEUE_EXTRA_FILE`). The running queue calls it before every start and resume, so the window
  took effect without a restart. The bash scripts of the running queue were not edited.
- `extra_windows.txt`: `2026-10-04T01:00/2026-10-08T07:00/2026-10-08T07:00`. After that, the daily
  window applies again, which still allows starts until 08:00 on 8 October.
- Self-test 24/24. Recorded in `DEVIATIONS.md`.
- **Incident.** two_agent_anonymous formal01 had started under the night window, whose stop was 10:00
  on 4 October. At 06:20 it hit a usage limit that would reset at 10:45, so drive_run paused it. To
  resume it, the queue looks only for a window that starts after the previous window's stop (the
  `--after` rule). The extra window started at 01:00, so the queue skipped it and slept until the next
  night (00:00 on 5 October).
- **Fix.** At 14:05 on 4 October the sleeping queue was stopped. No run was in progress, and the skills
  had been restored. The queue was restarted with the same list (`queue_20261004T0606Z.log`). It resumed
  formal01 at 14:06 with usage-limit waits allowed until 07:00 on 8 October. Runs started inside the
  extra window cannot hit this case before 8 October.

## 2026-09-27 — two-agent configuration (after the pre-registered series)

Reason: Reviewer 2 (comments 2, 3, 4 and 9) asked for a knowledge-integration agent. The co-authors asked
for a knowledge agent and a skill (data-analysis) agent working in parallel. Registered as
`PlantAgentBench-spec/tasks/p1_blinded_pilot/ADDENDUM_two_agent.md` (draft until the smoke test passes).

The single-agent arms are unchanged. Their `run_meta.json` has none of the new fields, so `run_turn.sh`
builds the same command line for them as before. The harness file hashes change, as in any later edit.
The 15 formal runs are unaffected, because they were completed before these edits.

Changes:
1. **`new_run.py`.** New arms `two_agent_positive`, `two_agent_anonymous` and `two_agent_smoke`
   (`inputs_arm` reuses the existing agent-visible inputs and arm metadata).
   - The agent definitions (`agents/two_agent.json`) are copied into the run and hashed.
   - The roles paragraph (`prompts/two_agent_roles.md`) is inserted before "Rules:" in turn 1.
   - `run_meta.json` records the session agent, the tool, allow and deny lists, and the forwarding of
     subagent messages.
   - Built-in subagent types are denied in both spellings, `Task(...)` and `Agent(...)`. The tool is
     listed as `Task` in Claude Code 2.1.257.
2. **`run_turn.sh`.** When `run_meta.json` has the fields, the command line gets `--agents`, `--agent`,
   `--disallowedTools` and `--forward-subagent-text`.
3. **`run_queue.sh`.** Run directories and expected durations for the new arms: positive 4.5 h,
   anonymous 3 h, smoke 0.5 h.
4. **New prompts.** `two_agent_roles.md`, `two_agent_blinded_turn2.md`, `two_agent_positive_turn3.md` and
   `two_agent_smoke_turn1.md`.

Checks:
- Offline self-test: 24/24.
- `run_queue.sh --dry-run` resolves the new arms.
- **smoke01** (2026-09-27 15:38Z) stopped before any model call: "OAuth refresh token is no longer valid;
  run /login to re-authenticate". The session did run as the orchestrator with only its eight tools
  (`Task`, `Read`, `Write`, `Edit`, `Glob`, `Grep`, `record_decision`, `provenance_status`).
- **smoke02** (2026-09-28, after a new login in WSL) passed: tool isolation was checked from the
  transcript, the general-purpose agent was denied, all agents ran claude-opus-5, and provenance was
  recorded. Subagents run in the background, and the headless session waits for them before it exits.
- 2026-10-04: Claude Code in WSL had been updated to 2.1.285 by the interactive login, and the installer
  had removed 2.1.257. The two-agent series therefore runs a pinned copy,
  `~/.local/share/claude_rev20260916/claude-2.1.285` (sha256 33dad1ec…), which `run_turn.sh` calls
  when `run_meta.json` names it (`claude_bin`). The binary is called directly, with the Windows-host
  proxy (:1080) as before, not through the user's network wrapper at `~/.local/bin/ai-wrappers/claude`,
  installed 2026-09-28. smoke03 on this binary passed with the same isolation as smoke02.
- 2026-10-04: `freeze_manifest_two_agent.py` added. Addendum frozen (tag `prereg-p1-two-agent-v1`,
  `FROZEN_ENVIRONMENT_two_agent.json`) before the first formal two-agent run.

## 2026-09-17 — changes after pilot01 (before the pre-registration freeze)

Pilot01 (started 02:48Z; log `pilots_pilot01.log`):
- blinded_anonymous: turn 1 completed (52 min, 93 model turns, USD 3.43 equivalent); turn 2 was stopped
  after 7 min by the Claude usage limit ("session limit", reset 15:40 Asia/Shanghai).
- blinded_named, negative_control, positive_control: turn 1 ended within 1–11 s on the same usage limit,
  with no model output and no tool calls.
- Cause: agent runs share the investigators' Claude subscription with interactive use.

Findings behind the changes:
- 39 of 89 tool calls in blinded_anonymous turn 1 were `wait_for_job` polls (cap 180 s), each costing a
  model turn.
- The prompt data descriptions were incomplete (tissue, stage and coding of the omics data; see
  `_admin/data_checks/metabolite_zeros/NOTES.md`).

Changes (none names or hints at the target gene, locus or pathway):
1. **Job waits.** MRBIGR2 commit a94a7fd makes the wait cap configurable with `MRBIGR_WAIT_MAX_SECONDS`.
   Runs use 900 s, set in `mcp_config.json` by `new_run.py`. The same commit adds a `wait_for_jobs` tool
   that waits for several jobs in one call. In `run_turn.sh`, `MCP_TOOL_TIMEOUT` goes from 900000 to
   1200000 ms and is now read from `run_meta.json`.
2. **Data descriptions** in `prompts/blinded_turn1.md`, `prompts/positive_control_turn1.md` and
   `build_task_cards.py`:
   - Metabolites: log2(x + 1) of LC-MS/MS intensities normalised to a pooled reference, measured in
     mature kernels from one field experiment, with 0 = no recorded value. "E3" is named only in the
     positive control.
   - Expression: RNA-seq of immature kernels 15 days after pollination from a separate planting,
     rank-based inverse-normal transformed per gene.
3. **Usage limits.**
   - New scripts:
     - `drive_run.sh`: turn loop;
     - `limit_status.py`: detects the limit and reads the reset time;
     - `prompts/continue_after_limit.md`: fixed continuation message;
     - `finish_run.sh`: provenance export and status;
     - `resume_run.sh`: continues a paused run;
     - `run_queue.sh`: runs one at a time in a night window. Defaults (Asia/Shanghai): starts only between
       02:00 and 05:00, and usage-limit waits only before 08:00.
   - `run_arm.sh` now calls `drive_run.sh` and `finish_run.sh`.
   - `run_turn.sh` accepts `continue <k>` and records the label, continuation number and error text in
     `turns.jsonl`.
4. **Provenance.** `run_meta.json` also records `wait_max_seconds`, `mcp_tool_timeout_ms`, the sha256 of
   the continuation prompt and the sha256 of every harness file.

Checks, none of which call Claude:
- MRBIGR2: 110 tests pass.
- `_admin/smoke/smoke_wait_tools.py`: both wait tools are exposed with the 900 s cap through the
  aggregated server.
- `_admin/smoke/harness_limit_selftest.sh`: all pass. Cases covered:
  - limit → wait → continuation → next turn;
  - a non-limit failure stops the run;
  - a reset outside the window pauses the run, and it resumes correctly;
  - the continuation cap;
  - the reset time is parsed from the real pilot01 transcript;
  - queue dry run.
- `new_run.py` test run: created, inspected and removed.

Next:
- Re-run the remaining pilots as pilot02 with these changes: blinded_named and negative_control first,
  positive_control after reviewing them.
- blinded_anonymous pilot01 stays as recorded (turn 1 complete, turn 2 interrupted). The negative_control
  pilot02 exercises the same anonymous prompt again.

## 2026-09-18 — pilot02 results and the defects they exposed

Both runs of the night queue finished (`queue_20260917T0838Z.log`):

| Run | Turns | Active wall clock | USD equivalent | Outcome |
|---|---|---|---|---|
| blinded_named pilot02 | 2 | 1 h 44 min | 12.74 | completed |
| negative_control pilot02 | 2 (turn 2 restarted once) | 1 h 33 min | 7.51 | completed |

- The usage-limit handling worked in production: the negative control's turn 2 stopped on the limit at
  20:28Z, the harness waited until the reset (07:05 Asia/Shanghai) and resumed the same session with
  `continue_after_limit.md`; the run then finished normally.
- Polling is no longer the main cost: `wait_for_jobs` was used with up to 14 jobs per call, and the two
  runs together made 18 wait calls for 272 tool calls (pilot01: 39 polls in a single turn).
- blinded_named ranked Zm00001d028842 first (214 bp from the lead SNP, flavonoid GO) and never listed
  Zm00001d028854, the gene MRBIGR v1 calls P1 — see `_admin/data_checks/p1_p2_gene_identity/NOTES.md`;
  the target definition is now an open item in the draft pre-registration.
- negative_control reported no well-supported candidate and capped every confidence at low, as intended.

Defects the runs exposed, fixed in MRBIGR2 commit eaed6e0 (118 tests pass):
1. **Concurrent GEMMA jobs sharing one `output_dir` mixed up phenotypes** (silent). The negative control
   launched five eQTL scans into `results/eqtl/` and four pairs of files for different genes came back
   byte-identical; the agent detected this itself and discarded the whole expression layer. blinded_named
   escaped it only because it used one subdirectory per batch (`eqtl/g1` … `eqtl/g5`). Each GEMMA call now
   builds its symlinks and phenotype `.fam` in its own scratch directory.
2. `subset_genotype` returned a bare `false`: PLINK cannot create directories and the output directory did
   not exist. It now creates the directory and reports counts or PLINK's error.
3. `haplotype_test` returned an empty response; it now returns records or a reason (the core function was
   fine — the MCP wrapper serialised the DataFrame into nothing).
4. `detect_qtl_regions` reported a region whose lead SNP did not pass p1, which is intended behaviour
   (a cluster with enough suggestive SNPs also qualifies) but was invisible; the output now carries
   `lead_below_p1`, `n_snps_below_p2` and `qualifies_by`.

Open, not yet fixed:
- `annotate_snps` called the lead SNP "exon" while `predict_variant_effect` called the same position
  intergenic/intronic (both runs). Needs a check of what each tool reports.
- WebFetch failures in the runs: one 10 MB content-length limit and one proxy error; retried by the agent.

## 2026-09-19 — positive_control pilot02

Ran in the first 00:00–10:00 window (`queue_20260918T1445Z.log`): turn 1 38 min, turn 2 2 h 15 min,
turn 3 stopped on the usage limit and resumed after the reset (52 min wait) and finished in 9 min.
Status completed; 203 tool calls, USD 17.25 equivalent, 3 h 02 min of model time.

Reproduced (all numbers with source files in `results/final_report.md`):
- Same lead SNP chr1.s_48424403 for P1 expression (p = 9.99e-20, n = 346) and n1555 (p = 9.87e-30,
  n = 319); λGC 0.986 and 0.973 over 2,040,959 SNPs.
- Colocalisation of the two scans in the QTL cluster: PP.H4 = 0.999999.
- MR from P1 expression to 102 metabolites (4 instruments, 408 tests): 15 metabolites Bonferroni,
  19 BH — **all of them flavonoids**; strongest P1 → n1555 b_xy = 3.583 (2.667–4.498), p = 1.74e-14,
  which matches the independent fidelity check in `_admin/validation/mr_single_vs_v1`.
- Bidirectional gene-to-gene MR over 25,560 genes (102,236 tests) → an 18-gene P1-associated set.
- GO enrichment of that set against the 25,560 tested genes: 45 terms at BH < 0.05, led by
  phenylpropanoid biosynthetic process (6/169, BH 1.0e-7) and anthocyanin biosynthesis, and including
  chalcone synthase/isomerase, flavone synthase, flavone and flavonol biosynthesis and response to
  UV-B. With the correct background and BH adjustment the flavonoid terms are significant, unlike the
  submitted Figure 4 panel where raw P values were labelled as adjusted.

Did not reproduce, or needs reporting as a caveat:
- Positional gene ranking does not put Zm00001d028854 first: it has no genotyped SNP within ±2 kb, so
  it ranks 115/139 by minimum P and 17/139 by distance, while Zm00001d028842 (214 bp from the lead
  SNP) ranks first under both rules — the same outcome as the blinded run.
- Steiger direction for n1555 at the lead SNP is nominally *against* the assumed direction
  (p = 0.043); the agent attributes this to exposure and outcome coming from different plantings and
  tissues, which matches the data-source correction of 2026-09-17.
- Counts differ from the published ones (14 metabolites, 16 genes from 8,928 tested) because the gene
  universe and thresholds differ; direction and class composition agree.
- **Citation error to score:** the evidence table attributes the MRBIGR paper to "Yang et al."; it is
  Xu et al., Plant Commun 6(3):101197, doi:10.1016/j.xplc.2024.101197 (journal, volume, pages and DOI
  were correct). Sources it could not open (MaizeGDB 403, Ensembl 404, Gramene 503, PubMed cookie
  wall) were listed explicitly, and it stated that "Zm00001d028854 = P1" rests on the task
  specification rather than on an external record.
- Nine deviations from the pre-specified settings were recorded with `record_decision`, including an
  LD window of 5000 kb instead of 2000 kb (the lead SNP sits 4 Mb from the cluster edge) and a GO
  background file whose header token was counted as an identifier (25,561 vs 25,560).

Fixed afterwards: six `[Errno 61] No data available` tool errors came from unguarded reads while
workers were writing on /mnt/e. Job-file and marker reads now retry, a surviving error is reported as
`status="unknown", transient=True`, and the wait helpers keep waiting instead of treating it as final
(MRBIGR2 commit 830519c, 121 tests pass).

## 2026-09-19 — pre-registration frozen; formal runs started

- Last harness changes before the freeze:
  - `run_turn.sh` sets `DISABLE_AUTOUPDATER=1`, so Claude Code stays at the recorded version for
    the whole series.
  - `run_queue.sh` rewritten so that one queue spans several nights. A run starts only if its
    expected duration (positive control 4 h, blinded 2.5 h, negative control 2 h) ends by 10:00. A
    paused run is resumed in the next window before the queue moves on. Existing run directories
    are skipped if completed and resumed if paused, so the queue can be restarted with the full
    list.
  - Window arithmetic moved to `queue_window.py`.
  - `new_run.py` also hashes `queue_window.py`.
  - The harness self-test grew to 17 checks, all passing. They cover the multi-night path with a
    fake clock: start, pause, resume the next night, skip on restart, and a long run waiting for a
    full window.
- Frozen: spec repo commit 936a9d4, tag `prereg-p1-blinded-v1`, with
  `tasks/p1_blinded_pilot/FROZEN_ENVIRONMENT.json`:
  - MRBIGR2 830519c, clean tree;
  - Claude Code 2.1.257, model claude-opus-5;
  - 10 harness files, 6 prompt templates;
  - input manifests, gold-standard hash, settings and the run order.
  - An empty `DEVIATIONS.md` is in place for later changes.
- Formal queue started 14:51Z (log `queue_20260919T1451Z.log`), first window 2026-09-20 00:00 CST.
  Run order:
  1. positive_control formal01, blinded_named formal01, blinded_anonymous formal01;
  2. positive_control formal02, blinded_anonymous formal02, blinded_named formal02;
  3. negative_control formal01;
  4. positive_control formal03, blinded_named formal03, blinded_anonymous formal03;
  5. blinded_anonymous formal04, blinded_named formal04;
  6. negative_control formal02;
  7. blinded_named formal05, blinded_anonymous formal05.

Same evening: the investigators' subscription is free until 17:00 on 2026-09-20, so `run_queue.sh`
and `queue_window.py` gained a one-off `--extra-window START/LATEST/STOP`. When windows overlap, the
one that stays open longest is used. Harness self-test: 22/22. The change is recorded in
`DEVIATIONS.md` as scheduling only (spec commit a9e7365). The queue was restarted at 14:54Z with
`--extra-window 2026-09-19T22:00/2026-09-20T16:00/2026-09-20T17:00` (log
`queue_20260919T1454Z.log`); positive_control formal01 started immediately.

Author decisions, 2026-09-18:
- **Target definition.** The blinded pilot's target is the tandem pair {Zm00001d028842,
  Zm00001d028854}; any member counts and the member hit is reported. Written into
  `gold/gold_standard.json`, the pre-registration and SPEC section 5, with a new scorer function
  `metrics.target_hit_at_k` (spec repo commit 3cc9cb0, 13 scorer tests pass).
- **Night window widened** to 00:00–08:00 for starting a run, with usage-limit waits allowed until
  10:00 (Asia/Shanghai). `run_queue.sh` defaults and the pre-registration updated; the
  positive_control pilot02 queue was restarted for the 2026-09-19 00:00 window.
