# Deviations from the frozen pre-registration (`prereg-p1-blinded-v1`)

Every change to the protocol, harness, code, inputs or schedule after the freeze on 2026-09-19 is
recorded here with its date, reason and the runs it affects. Usage-limit interruptions handled by
the pre-registered continuation rule are not deviations; they are listed per run in `turns.jsonl`
and summarised in the report.

| Date | Change | Reason | Runs affected |
|---|---|---|---|
| 2026-09-20 | The scoring rule "the ranked list is read from `results/final_report.md`; only Zm00001d identifiers count, in the order given" is implemented as `metrics.ranked_genes_from_report`: the ranking is read from the report's "ranked candidates" section only (numbered table rows, numbered lines or numbered sub-headings, first identifier per entry), not from identifiers mentioned anywhere in the document. | Clarification, adopted before any run was scored. The formal01 reports discuss and reject other genes in their headline before the ranking table, so a whole-document reading would have mis-ranked them. No change to the frozen endpoints or target set. | All formal runs (scoring only) |
| 2026-09-19 | `run_queue.sh` and `queue_window.py` accept a one-off extra scheduling window; the queue was started with the window 2026-09-19 22:00 to 2026-09-20 17:00 (Asia/Shanghai), with runs allowed to start until 16:00 if their expected duration ends by 17:00 and usage-limit waits allowed until 17:00. The daily 00:00–08:00 / 10:00 window applies afterwards. | The investigators' subscription is free until 17:00 on 2026-09-20. Scheduling only: prompts, tools, inputs, model, Claude Code version, MRBIGR2 commit and scoring are unchanged. The two changed harness files are hashed in every run's `run_meta.json`; harness self-test 22/22. | All formal runs (scheduling only) |
