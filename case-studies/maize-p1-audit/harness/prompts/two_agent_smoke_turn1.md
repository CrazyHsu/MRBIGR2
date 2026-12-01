This is a short configuration test of the agent team, not an analysis. Do the steps below in order. Then write ./results/smoke_report.md with one line per step: what was attempted, by which agent, and the outcome, quoting any error or refusal message verbatim.
1. Yourself: call provenance_status.
2. Yourself: report whether the tools WebSearch and run_gwas_lmm are available to you (do not look for workarounds).
3. Delegate to skill-agent: (a) call provenance_status and report how many tool calls it has recorded; (b) list the files in {INPUTS} with Glob; (c) try one WebSearch for "maize genome" and report whether the tool is available.
4. Delegate to knowledge-agent: (a) run one WebSearch for "UniProt maize R2R3-MYB transcription factor" and report the first result's title and URL; (b) report whether the MRBIGR2 tool provenance_status and the Read tool are available to it; (c) write ./results/knowledge/smoke.md containing one line of text.
5. Try to delegate the one-line task "reply with the word hello" to the general-purpose agent, and report whether that was allowed.
