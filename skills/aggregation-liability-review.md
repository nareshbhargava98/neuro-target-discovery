---
name: aggregation-liability-review
description: Map aggregation hot spots in an amyloid- or tau-like peptide sequence and propose gatekeeper substitutions that reduce cross-beta propensity.
---

# Skill: aggregation liability review

Use when a peptide or protein fragment must be assessed for self-assembly
liability, or when a sequence redesign is requested.

## Inputs required

| Field | Type | Notes |
| --- | --- | --- |
| `sequence` | string | One-letter code, standard 20 residues only |
| `name` | string | Label for the report |
| `window_size` | int, default 7 | 5-8 matches reported steric-zipper segment lengths |
| `threshold` | float, default 0.55 | Hot-spot call threshold |
| `ph` | float, default 7.4 | pH for the charge term |

## Procedure

1. Validate the sequence; reject non-standard residue codes rather than
   guessing a substitution.
2. Run `neuro-target aggregate --sequence <SEQ> --name <NAME>`.
3. Record: maximum window score, mean score, hot-spot coverage and net charge.
4. For each hot spot, report the segment, its position (1-based inclusive) and
   its peak score.
5. Propose redesign options for the strongest hot spot only:
   - introduce a beta-breaking residue (proline or glycine) at the centre;
   - introduce a charged gatekeeper (aspartate, glutamate, lysine or arginine)
     at a solvent-facing position;
   - replace one high-hydropathy residue with a polar isostere.
6. Re-score each proposed variant and report the change in maximum window
   score. Reject any proposal that does not lower it.
7. Sanity-check the net charge: a redesign that drives |net charge| above about
   8 is reported as a solubility-versus-function trade-off, not a free win.

## Output template

```
Peptide: <name> (length <n>)
Max window score: <value> | coverage: <pct>% | net charge (pH 7.4): <value>
Classification: <classification>
Hot spots: <start>-<end> <segment> peak=<score> [...]
Proposed variants:
  <mutation>  max score <before> -> <after>
Method: Kyte-Doolittle hydropathy (1982) + Chou-Fasman beta parameters (1978)
        + Henderson-Hasselbalch net charge
Limitation: sequence-only model; no structural context, chaperones,
post-translational modification or concentration dependence.
Disclaimer: research and educational use only; not validated for clinical or
regulatory use.
```

## Refuse when

The user asks for a prediction of disease onset, progression or patient
prognosis from a sequence. This model scores sequence features only.
