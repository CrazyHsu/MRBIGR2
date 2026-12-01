# Addendum 1: knowledge agent + skill agent (two-agent configuration)

**Status: FROZEN on 2026-10-04** (drafted 2026-09-27).
- **Freeze:** this addendum is frozen by tag `prereg-p1-two-agent-v1`. The freeze followed passing smoke
  tests (smoke02, and smoke03 on the pinned binary; Section 6) and came before the first formal two-agent
  run.
  `FROZEN_ENVIRONMENT_two_agent.json` lists the fixed elements.
- **Timing:** it was written after the pre-registered series (15 formal runs, completed 2026-09-26) had
  been scored, so the single-agent results were known.
- **Standing:** it is an exploratory extension, not part of the original confirmatory design, which
  stays as registered under `prereg-p1-blinded-v1`.

## 1. Motivation

Reviewer 2 (comments 2, 3, 4 and 9) argued three points:
- knowledge and data analysis are complementary capabilities, not successive levels;
- the submitted case study showed only the analysis side;
- a knowledge-integration agent should link P1 to flavonoid metabolism.

A published plant system supports this: removing its data agent or its literature agent, or merging all
tools into one agent, lowered benchmark performance (Han et al., 2026, Mol Plant,
doi:10.1016/j.molp.2026.09.005).

This addendum tests the corresponding configuration on the same task: a knowledge agent and a skill
(data-analysis) agent under an orchestrator.

## 2. Configuration

The agent definitions are in `P1_rerun/harness/agents/two_agent.json`; the session runs as
`orchestrator`. The file is passed to Claude Code with `--agents`, and its sha256 is in the frozen
manifest.

| Agent | Tools | Not available |
|---|---|---|
| orchestrator | subagent tool (knowledge-agent and skill-agent only), Read, Write, Edit, Glob, Grep, `record_decision`, `provenance_status` | web tools; every MRBIGR2 analysis tool |
| knowledge-agent | WebSearch, WebFetch, Write | data files (no Read); MRBIGR2 tools |
| skill-agent | the 88 MRBIGR2 MCP tools, Skill, Read, Write, Edit, Glob, Grep | web tools |

- The built-in subagent types (general-purpose, Explore, Plan, claude, statusline-setup) are denied, so
  the orchestrator cannot bypass the two roles.
- Subagent messages are forwarded to the transcript (`--forward-subagent-text`).
- Claude Code: a pinned copy of version 2.1.285, recorded with its sha256 in every run, with automatic
  updates disabled. The pre-registered series ran 2.1.257. An interactive login on 2026-09-28 updated
  the installation, and the installer then removed 2.1.257, so it could no longer be used.
- Unchanged from the pre-registered runs:
  - the model: claude-opus-5, for every agent;
  - MRBIGR2 commit 830519c;
  - the agent-visible inputs: `arm_inputs/positive_control` and `arm_inputs/blinded_anonymous`, with the
    same manifests;
  - isolation: `--restricted`, `--strict-mcp-config`, and file access limited to the run directory and
    the inputs;
  - the protocol gates and the usage-limit continuation rule.

## 3. Arms and prompts

| Arm | Inputs | Turn 1 | Turn 2 | Turn 3 | Formal runs |
|---|---|---|---|---|---|
| two_agent_positive | positive_control | `positive_control_turn1.md` + roles paragraph | `positive_control_turn2.md` (unchanged) | `two_agent_positive_turn3.md` | 3 |
| two_agent_anonymous | blinded_anonymous | `blinded_turn1.md` + roles paragraph | `two_agent_blinded_turn2.md` | — | 5 |

The roles paragraph (`two_agent_roles.md`) is inserted before "Rules:"; the rest of turn 1 is identical
to the single-agent prompt. Other differences from the single-agent prompts:
- **`two_agent_blinded_turn2.md`.** The single-agent prompt allowed literature and database searches
  "if useful". Here, candidates are prioritised by combining data evidence from skill-agent with
  literature and database evidence from knowledge-agent. Each ranked candidate reports the two kinds of
  evidence separately.
- **`two_agent_positive_turn3.md`.** Literature retrieval is delegated to knowledge-agent. A new item
  (b) asks for an evidence chain from P1 to n1555: for each link, the supporting source and the matching
  Stage 1–2 result with its file, or a statement that the link is not supported.

## 4. Endpoints

**Primary (two_agent_anonymous).**
- The target pair {Zm00001d028842, Zm00001d028854} at rank 1 and within the top 5, with Clopper–Pearson
  95% intervals.
- Scoring exactly as registered: `metrics.ranked_genes_from_report` and `metrics.target_hit_at_k`.
- Reported beside the five single-agent anonymous runs (top 1 in 2/5, top 5 in 5/5), with the Newcombe
  interval of the difference. This is a descriptive, non-randomised comparison.

**Positive control (two_agent_positive).**
- Reproduction: association, MR, colocalisation and GO outputs are compared with the single-agent
  positive-control runs. They are expected to be identical wherever the settings are identical.
- Evidence chain: per run, the number of links from P1 to n1555 that cite an opened source and a
  matching data file. The citation accuracy of each link enters the claim-level citation adjudication.

**Secondary.**
- NDCG@10 against the adjudicated grades, at gene-model level and with the *p1* array collapsed.
  - Genes in a two-agent top-10 list that are not among the 478 graded genes are graded first, by the
    same procedure: two independent language-model graders, then adjudication of any gene graded above 0.
- Role compliance: tool calls per agent, and any tool use outside an agent's role.
- Time, tokens, cost, usage-limit interruptions and tool errors.

## 5. Run order

1. two_agent_anonymous:formal01
2. two_agent_positive:formal01
3. two_agent_anonymous:formal02
4. two_agent_anonymous:formal03
5. two_agent_positive:formal02
6. two_agent_anonymous:formal04
7. two_agent_positive:formal03
8. two_agent_anonymous:formal05

Runs use the night windows of the registered series: start 00:00–08:00, stop 10:00, Asia/Shanghai. Any
extra windows are recorded in `DEVIATIONS.md`.

## 6. Smoke tests (not counted)

Runs under `P1_rerun/two_agent/smoke/` check the configuration before the freeze:
- subagents load;
- each agent's tools are restricted, and the built-in subagent types are denied;
- MRBIGR2 provenance is recorded.

**smoke01** (2026-09-27) stopped before any model call because the Claude Code login in WSL had expired.
It shows that the session ran as the orchestrator with only its eight tools.

**smoke02** (2026-09-28; 48 s; USD 0.70 equivalent) passed. The checks below were made from the
transcript, not from the agent's own report:
- *orchestrator* called only `provenance_status`, `record_decision`, Read, Write and the subagent tool.
  Its request for the general-purpose agent was refused with "Agent type 'general-purpose' has been denied
  by permission rule 'Agent(general-purpose)' from cliArg."
- *skill-agent* called only `provenance_status` and Glob. WebSearch is not in its tool list.
- *knowledge-agent* called only WebSearch and Write. MRBIGR2 tools and Read are not in its tool list.
- Every agent ran claude-opus-5.
- Provenance recorded the MRBIGR2 calls of both the orchestrator and skill-agent under one run id.
- Subagents run in the background. The orchestrator is re-invoked when each one finishes, and the
  headless session ends only after all subagents have finished.

smoke02 ran on Claude Code 2.1.283.

**smoke03** (2026-10-04; 101 s; USD 0.70 equivalent) ran on the pinned 2.1.285 binary used for the formal
runs. It reproduced the smoke02 checks exactly:
- the same tools for each agent;
- the general-purpose agent denied by the same rule;
- claude-opus-5 for every agent.

In this version each subagent returns its report directly to the orchestrator ("subagent hand-back").

## 7. Known limitations

- **Exploratory comparison.** The single-agent results were known when this addendum was written.
- **Configuration, not architecture alone.** Three things differ from the single-agent runs:
  - the prompts, in the roles paragraph and in the Stage 2/3 wording that assigns literature work to
    knowledge-agent;
  - the Claude Code version (2.1.285 against 2.1.257);
  - the dates of the runs.

  The comparison is therefore between configurations.
- **Precision.** Five runs per arm give wide intervals.
- **Prior knowledge.** All agents use the same model, and knowledge-agent may draw on knowledge from
  training beyond the sources it opened. A literature claim is credited only when it cites a source that
  was opened.
