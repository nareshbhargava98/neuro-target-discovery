---
name: check-report
description: Reconcile the aggregate figures in the neuroscience example and verify a proposed JSON summary.
---

# Are all records the same kind?

1. Use `examples/report-input.json` only. The figures are a snapshot from src/neuro_target_discovery/data/synthetic_compounds.json, src/neuro_target_discovery/data/synthetic_peptides.json, src/neuro_target_discovery/data/synthetic_target_evidence.json.
2. Count entries by file rather than treating every row as an independent study. Keep the units and source references together.
3. Run `python -m agents.report` and compare with `examples/report-result.json`.
4. To evaluate a model answer, pass its raw JSON to `python -m agents.report check` on standard input.
   Reject mismatched values, missing sources and changed review status.
5. Explain this limit: The inventory is not a count of independent studies or validated targets. Leave approval to a human.
