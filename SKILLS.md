# Skill index

The existing [AGENTS.md](AGENTS.md) defines the operating contract. These
playbooks are documentation for a human or compatible assistant; their
presence does not mean an autonomous runtime is running.

- [Aggregation Liability Review](skills/aggregation-liability-review.md)
- [Bbb Triage](skills/bbb-triage.md)
- [Cns Candidate Dossier](skills/cns-candidate-dossier.md)
- [Evidence Handoff Review](skills/evidence-handoff-review.md)
- [Target Portfolio Ranking](skills/target-portfolio-ranking.md)

The evidence-handoff example is a deterministic, offline metadata check.
Bundled examples are synthetic and not validated for clinical or regulatory use.

<!-- review-case -->
## Neuroscience example

[Where did the claim come from?](skills/review-evidence-source/SKILL.md) · [Metadata exercise](examples/evidence_case.json) · [Expected JSON](examples/expected-handoff.json)

Ask the author for the original citation rather than citing the slide deck as independent support.

<!-- report-review -->
## Report review

[Are all records the same kind?](SHOWCASE.md) · [Skill](skills/check-report/SKILL.md) · [Offline reviewer](agents/report.py)

The inventory is not a count of independent studies or validated targets.
