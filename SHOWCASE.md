# Neuroscience: Are all records the same kind?

Count entries by file rather than treating every row as an independent study.

**Source:** src/neuro_target_discovery/data/synthetic_compounds.json, src/neuro_target_discovery/data/synthetic_peptides.json, src/neuro_target_discovery/data/synthetic_target_evidence.json in `neuro-target-discovery`. The download includes the aggregate snapshot,
not the underlying dataset. These are synthetic project examples or software checks.

| Measure | Value |
| --- | ---: |
| Entries across files | 44 |
| Evidence entries | 24 |

**Calculation:** 24 ÷ 44 × 100 = 54.55%

The other files contain 12 compound entries and 8 peptide entries. These collections use different units. **Limit:** The inventory is not a count of independent studies or validated targets.

## Reproduce the calculation

From the extracted folder or repository root, use Python 3.11 or later. No dependencies or API keys are needed.

```console
python -m agents.report
python -m agents.report prompt
```

The first command calculates the [result](examples/report-result.json) from the
[source snapshot](examples/report-input.json). It does not rerun the underlying study.
The second prints the [model prompt](examples/report-prompt.txt) locally.

## Check a Claude or ChatGPT answer

Optionally paste only the supplied prompt into a new chat. Save the JSON reply without
Markdown fences as `reply.json`. Use `Get-Content -Raw reply.json | python -m agents.report check`
in PowerShell or `python -m agents.report check < reply.json` in a POSIX shell.
Try removing a source in a copy: the checker should reject it. No data is sent automatically.
Agreement checks arithmetic and provenance, not scientific validity.

[Review skill](skills/check-report/SKILL.md) · Research and education only. Human review required.
