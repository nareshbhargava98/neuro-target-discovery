---
name: target-portfolio-ranking
description: Rank CNS targets from an evidence table with explicit pillar weights and produce an auditable justification for each ranking decision.
---

# Skill: target portfolio ranking

Use when a portfolio of candidate targets must be ordered, or when a ranking
needs to be defended to a review committee.

## Inputs required

An evidence table (bundled synthetic table by default) where each record has:
`gene_symbol`, `target_class`, `indication`, `brain_expression_tpm`,
`peripheral_expression_tpm`, `cell_type_specificity`, `genetic_association`,
`perturbation_effect`, `tractability_tier`, `has_structure`, `known_ligands`,
`essentiality_score`, `safety_flags`.

Optional pillar weights: `specificity`, `tractability`, `causal`, `safety`.
They are normalised internally, so only their ratios matter.

## Procedure

1. Confirm the schema. Reject records with an unknown tractability tier or an
   unknown safety flag instead of coercing them.
2. Run `neuro-target prioritise --top <n>` (add `--evidence <path>` for a custom
   table, and `--w-*` flags to change the weights).
3. Report the ranked table, then the full pillar breakdown for the top three.
4. Run a **weight sensitivity sweep**: repeat the ranking with safety-led
   (`--w-safety 0.7`) and tractability-led (`--w-tractability 0.7`) weights.
   Any target that stays in the top five under all three weightings is reported
   as robust; any target that moves more than three places is reported as
   weight-sensitive.
5. For every target in the top five, name the single evidence field whose
   improvement would raise the composite the most.
6. State explicitly that the bundled evidence is synthetic.

## Output template

```
Weighting: specificity <w> / tractability <w> / causal <w> / safety <w>
Ranked: 1. <gene> <score> (<tier>) ... 
Robust under re-weighting: <genes>
Weight-sensitive: <genes>
Top target rationale: <pillar breakdown, one line per pillar>
Highest-value next experiment: <field> for <gene>
Data provenance: synthetic, seeded generator
Disclaimer: research and educational use only; not validated for clinical or
regulatory use.
```

## Refuse when

The user asks to present the synthetic rankings as real portfolio evidence, or
to attribute the table to a named organisation.
