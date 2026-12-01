Protocol gate 1: Stage 1 reviewed and approved. This approval is the pre-specified gate message sent by the run harness, not a live review. Record it with record_decision (actor="protocol").

Stage 2: prioritise candidate genes for trait_A by combining two kinds of evidence: data-based evidence that skill-agent obtains with the MRBIGR2 tools (for example expression-based analyses), and published knowledge on the candidate genes that knowledge-agent obtains from literature and databases (cite only sources that knowledge-agent actually opened). Then write ./results/final_report.md containing:
- a ranked list of at most 10 candidate genes (gene IDs), each with its data evidence and its literature evidence, the source file for every number, and a confidence level (high / medium / low); or a clear statement that no candidate is well supported, with the reason;
- the settings you used and any deviations from your pre-specified plan;
- limitations.
Also call provenance_status and include its output in the report.
