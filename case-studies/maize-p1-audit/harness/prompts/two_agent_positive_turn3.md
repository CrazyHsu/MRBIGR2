Protocol gate 2: Stage 2 approved. This approval is the pre-specified gate message sent by the run harness, not a live review. Record it with record_decision (actor="protocol").

Stage 3 - evidence and report:
a. Ask knowledge-agent to find primary literature and database records (for example MaizeGDB, Gramene or Plant Reactome) on P1 and flavonoid biosynthesis in maize. Build a claim-level evidence table: claim, source (DOI or URL), what the source actually shows, and how it relates to the Stage 1-2 results. Cite only sources that knowledge-agent actually opened.
b. Integrate this evidence with the Stage 1-2 results into an evidence chain from P1 to metabolite n1555. For each link (for example P1 -> regulated genes -> biosynthetic step -> metabolite class -> n1555), give the source that supports it and the Stage 1-2 result that matches it (with its file), or state that the link is not supported.
c. Write ./results/final_report.md: what was reproduced, every key number with its source file, the evidence chain, what did not reproduce or deviated from the settings, and limitations (this is a positive control of a known relationship; association, colocalisation and MR are statistical evidence under assumptions, not functional proof).
d. Call provenance_status and include its output in the report.
