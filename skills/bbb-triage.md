---
name: bbb-triage
description: Triage a small-molecule series for central nervous system exposure using CNS MPO desirability scoring and transparent property rules.
---

# Skill: blood-brain-barrier triage

Use when someone asks whether a compound or a series is likely to reach the
brain, or which property to fix first.

## Inputs required

| Field | Type | Notes |
| --- | --- | --- |
| `name` | string | Compound label |
| `mw` | float | Molecular weight, Da |
| `clogp` | float | Calculated logP of the neutral species |
| `clogd` | float, optional | logD at pH 7.4; estimated from `clogp` and `pka` when absent |
| `tpsa` | float | Topological polar surface area, A^2 |
| `hbd` | int | Hydrogen bond donor count |
| `pka` | float, optional | pKa of the most basic centre; absent means non-basic |

Descriptors are plain numbers. Never require a cheminformatics toolkit; if the
user supplies only a structure, ask for the calculated descriptors.

## Procedure

1. Validate every descriptor is present and physically plausible
   (`mw > 0`, `tpsa >= 0`, `hbd >= 0`).
2. Run `neuro-target bbb --name ... --mw ... --clogp ... --tpsa ... --hbd ...`
   (add `--clogd` / `--pka` when known), or call `cns_mpo_score` directly.
3. Read the per-property desirability breakdown. Identify every property with
   desirability below 0.5 -- these are the optimisation handles.
4. Report the rule-of-thumb flags separately; they are a coarse cross-check,
   not part of the composite.
5. For each weak property, state the smallest change that would lift its
   desirability to 1.0 (for example "reduce TPSA from 116 to <= 90 A^2").
6. If the series contains more than three compounds, rank them and report the
   property that most separates the top from the bottom of the ranking.

## Output template

```
Compound: <name>
CNS MPO: <total> / 6  (<interpretation>)
Weakest properties: <property> (d=<value>), <property> (d=<value>)
Suggested change: <one concrete design change>
Rule flags: <list or "none">
Method: CNS MPO, Wager et al., ACS Chem. Neurosci. 2010, 1(6):435-449
Limitation: descriptor-based desirability only; efflux transport, metabolic
stability and free-fraction effects are not modelled.
Disclaimer: research and educational use only; not validated for clinical or
regulatory use.
```

## Refuse when

The request asks whether a drug is safe for a patient, or asks for a dose. Say
that this skill scores physicochemical desirability only and direct clinical
questions to a qualified clinician.
