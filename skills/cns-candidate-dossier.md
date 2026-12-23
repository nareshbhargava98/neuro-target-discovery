---
name: cns-candidate-dossier
description: Combine BBB desirability, aggregation liability and target ranking into a single go/no-go dossier for one CNS programme.
---

# Skill: CNS candidate dossier

Use at a programme checkpoint, when exposure, modality liability and target
quality must be judged together rather than separately.

## Inputs required

- One target record (or a gene symbol present in the evidence table).
- One or more compound descriptor sets for the small-molecule arm.
- Optionally one peptide sequence for the biologic or peptide arm.

## Procedure

1. **Target pillar** -- run the ranking skill restricted to the programme
   target; record its composite, tier and limiting pillar.
2. **Exposure pillar** -- score every compound with the BBB triage skill;
   record the best CNS MPO score in the series and the property that limits it.
3. **Liability pillar** -- if a peptide arm exists, run the aggregation review;
   record the maximum window score and hot-spot coverage.
4. **Integrate** using this rule set, and state which rule fired:
   - *Go* -- target composite >= 60 **and** best CNS MPO >= 4.0 **and**
     (no peptide arm **or** peptide maximum window score < 0.70).
   - *Conditional go* -- exactly one of the three criteria fails, and the
     failing one has a named, testable mitigation.
   - *No go* -- two or more criteria fail, or any safety flag with a penalty of
     0.30 or more is present on the target.
5. Give the single most informative next experiment for the weakest pillar.
6. Re-run step 4 with the target weights set to safety-led. If the call flips,
   label the dossier *weight-sensitive* and say so in the headline.

## Output template

```
Programme: <target> / <indication>
Target pillar:    composite <x>/100, tier <tier>, limiting pillar <name>
Exposure pillar:  best CNS MPO <x>/6 (<compound>), limiting property <name>
Liability pillar: max window score <x>, coverage <pct>% (<peptide> or n/a)
Call: GO | CONDITIONAL GO | NO GO   (rule fired: <rule>)
Mitigation: <one concrete action>
Next experiment: <one experiment>
Stability: robust | weight-sensitive
Disclaimer: research and educational use only; not validated for clinical or
regulatory use. All bundled evidence is synthetic.
```

## Refuse when

The dossier is requested as a regulatory submission artefact, a clinical
recommendation, or evidence about a real marketed product.
