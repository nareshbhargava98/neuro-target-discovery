# Neuroscience | Are all records the same kind?

Count entries by file rather than treating every row as an independent study.

[![Entries across files: 44 · Evidence entries: 24](media/review.gif)](media/showcase.mp4)

**24 ÷ 44 × 100 = 54.55%** · Entries across files: 44 · Evidence entries: 24

The other files contain 12 compound entries and 8 peptide entries. These collections use different units. The inventory is not a count of independent studies or validated targets.

[See the calculation](SHOWCASE.md) · [Source figures](examples/report-input.json) · [Result](examples/report-result.json) · [HD video](media/showcase.mp4) · [Still image](media/showcase-poster.png)

Run `python -m agents.report` locally or [check an answer from Claude or ChatGPT](SHOWCASE.md#check-a-claude-or-chatgpt-answer).
[Agents](AGENTS.md) · [Skill library](SKILLS.md) · [Report skill](skills/check-report/SKILL.md)

Synthetic project example or software check. The 3D artwork is illustrative. Research and education only.

## Original toolkit: neuro-target-discovery
<!-- review-end -->

![Python](https://img.shields.io/badge/python-3.11%2B-blue)
![License](https://img.shields.io/badge/license-MIT-green)
![Status](https://img.shields.io/badge/status-active-success)
![Tests](https://img.shields.io/badge/tests-pytest-informational)
![Data](https://img.shields.io/badge/data-synthetic-lightgrey)

A transparent reasoning toolkit for central nervous system (CNS) drug
discovery. Three independent modules score the questions that most often kill
CNS programmes, and every score comes with the arithmetic that produced it.

## Problem statement

CNS programmes fail more often, and later, than programmes in other therapeutic
areas. Three recurring reasons are addressable with simple, auditable models
long before a compound reaches an animal:

1. **The compound never reaches the brain.** The blood-brain barrier filters on
   size, lipophilicity, polarity, hydrogen-bonding and basicity. A medicinal
   chemist can read these from a structure, but a single pass/fail rule hides
   *which* property is the problem.
2. **The modality aggregates.** Amyloid- and tau-like sequences self-assemble
   through short, hydrophobic, beta-sheet-compatible stretches. Finding those
   stretches early tells you where to put a gatekeeper residue.
3. **The target was the wrong choice.** Expression specificity, tractability,
   causal human evidence and safety liabilities pull in different directions,
   and a ranking that cannot be explained cannot be defended at a portfolio
   review.

This repository implements each of the three as an explicit, inspectable
calculation rather than a black box. Nothing is fitted to proprietary data;
every rule is a published one, named in [Methods](#methods-and-citations).

## Architecture

```mermaid
flowchart TD
    subgraph Inputs
        A1[Physicochemical descriptors<br/>MW, cLogP, cLogD, TPSA, HBD, pKa]
        A2[Peptide sequence<br/>one-letter code]
        A3[Target evidence table<br/>synthetic JSON]
    end

    subgraph Core["src/neuro_target_discovery"]
        B1[bbb.py<br/>CNS MPO desirability]
        B2[aggregation.py<br/>sliding-window cross-beta scoring]
        B3[prioritisation.py<br/>four-pillar composite]
        S[scales.py<br/>Kyte-Doolittle + Chou-Fasman tables]
        D[datasets.py<br/>bundled synthetic loaders]
    end

    subgraph Outputs
        C1[0-6 composite + per-property breakdown]
        C2[Hot spots, coverage, net charge]
        C3[Ranked targets + pillar contributions]
    end

    A1 --> B1 --> C1
    A2 --> B2 --> C2
    A3 --> B3 --> C3
    S --> B2
    D --> B1
    D --> B2
    D --> B3
    C1 --> R[report.py / cli.py<br/>text or JSON report]
    C2 --> R
    C3 --> R
    G[scripts/generate_synthetic_data.py<br/>seed 20260101] --> A3
```

## Quickstart

```bash
git clone <local path>
cd neuro-target-discovery
python -m venv .venv && .venv\Scripts\activate   # Windows
pip install -e .

# full demo over the bundled synthetic data
neuro-target demo
python main.py demo          # equivalent, no installation required

# score one compound
neuro-target bbb --name "lead-7" --mw 342 --clogp 2.6 --tpsa 58 --hbd 1 --pka 8.4

# score one peptide
neuro-target aggregate --sequence VVIIVVFFIIVVLLIIVVFFIIVV --name design-A

# rank the target portfolio, safety-led weighting
neuro-target prioritise --top 10 --w-safety 0.7

# machine-readable output for any subcommand
neuro-target --json prioritise --top 5
```

Requirements: Python 3.11+, `numpy` and `scipy` only. RDKit is an **optional**
extra (`pip install -e .[chem]`) used solely by the convenience helper
`descriptors_from_smiles`; every core function takes plain numeric descriptors,
so the toolkit runs fully without it.

Regenerate the bundled synthetic data at any time:

```bash
python scripts/generate_synthetic_data.py
```

## Data schemas

### Compound descriptors (`synthetic_compounds.json`, CLI `bbb`)

| Field | Type | Units | Required | Meaning |
| --- | --- | --- | --- | --- |
| `name` | str | - | yes | Compound label |
| `mw` | float | Da | yes | Molecular weight |
| `clogp` | float | log units | yes | Calculated logP, neutral species |
| `clogd` | float | log units | no | logD at pH 7.4; estimated from `clogp`/`pka` if absent |
| `tpsa` | float | A^2 | yes | Topological polar surface area |
| `hbd` | int | count | yes | Hydrogen bond donors |
| `pka` | float | pKa units | no | Most basic centre; absent = non-basic |

Output: `CNSMPOResult` with `cns_mpo_total` (0-6), `fraction`, `interpretation`,
`rule_flags` and one `properties` entry per descriptor carrying `value`,
`desirability` (0-1) and the `rule` that produced it.

### Peptides (`synthetic_peptides.json`, CLI `aggregate`)

| Field | Type | Required | Meaning |
| --- | --- | --- | --- |
| `name` | str | yes | Peptide label |
| `sequence` | str | yes | One-letter code, 20 standard residues |
| `design` | str | no | Provenance note |

Output: `AggregationProfile` with `net_charge_ph7_4`, `mean_window_score`,
`max_window_score`, `hotspot_coverage`, `classification` and a `hotspots` list
of `{start, end, segment, peak_score, mean_score}` (1-based inclusive in
reports, 0-based end-exclusive in the dataclasses).

### Target evidence (`synthetic_target_evidence.json`, CLI `prioritise`)

| Field | Type | Range | Meaning |
| --- | --- | --- | --- |
| `gene_symbol` | str | - | Record key (synthetic `SYNTnn` placeholders) |
| `target_class` | str | - | Protein family label |
| `indication` | str | - | CNS indication |
| `brain_expression_tpm` | float | >= 0 | Simulated CNS transcript abundance |
| `peripheral_expression_tpm` | float | >= 0 | Simulated non-CNS abundance |
| `cell_type_specificity` | float | 0-1 | Share of CNS signal from the dominant cell type |
| `genetic_association` | float | 0-1 | Human genetic evidence strength |
| `perturbation_effect` | float | 0-1 | Normalised perturbation effect size |
| `tractability_tier` | str | enum | `clinical_precedent`, `structure_enabled`, `ligandable`, `biologic_only`, `challenging` |
| `has_structure` | bool | - | Experimental structure available |
| `known_ligands` | int | >= 0 | Reported chemical starting points |
| `essentiality_score` | float | 0-1 | Fitness dependency (higher = riskier) |
| `safety_flags` | list[str] | enum | `cardiac_expression`, `hepatic_liability`, `immune_modulation`, `developmental_essential`, `renal_expression`, `off_target_family_homology` |

Output: `PrioritisedTarget` with `rank`, `composite` (0-100), `tier` and four
`pillars`, each with `score`, `weight`, `contribution` and a `rationale` string.

## Demo output (captured)

Captured verbatim from `python main.py demo` on the bundled synthetic data:

```text
==============================================================================
Blood-brain-barrier desirability (CNS MPO, 0-6)
==============================================================================

NTD-C01: 5.35 / 6  [##################..]
  high CNS desirability; descriptor profile consistent with good brain exposure
    Molecular weight                   427.40  d=0.52
    cLogP                                1.40  d=1.00
    cLogD (pH 7.4)                       1.39  d=1.00  (estimated from cLogP and pKa)
    Topological polar surface area      73.80  d=1.00
    Hydrogen bond donors                 1.00  d=0.83
    pKa of most basic centre             5.61  d=1.00

NTD-C04: 1.50 / 6  [#####...............]
  low CNS desirability; brain penetration unlikely without redesign
    Molecular weight                   506.60  d=0.00
    cLogP                                5.21  d=0.00
    cLogD (pH 7.4)                       0.91  d=1.00  (estimated from cLogP and pKa)
    Topological polar surface area     127.20  d=0.00
    Hydrogen bond donors                 2.00  d=0.50
    pKa of most basic centre            11.70  d=0.00
  Rule-of-thumb flags:
    - MW 507 Da exceeds the ~450 Da CNS guideline
    - TPSA 127 A^2 exceeds the ~90 A^2 CNS guideline

==============================================================================
Peptide aggregation propensity
==============================================================================

NTD-P03  (length 32, window 7)
  max window score 0.654 | mean 0.417 | hot-spot coverage 47% | net charge -2.09
  moderate aggregation propensity: marginal hot spots, context dependent
  Hot spots (1-based inclusive):
     15-21  YNNFNVL                  peak=0.568
     17-29  NFNVLNYTFMTMS            peak=0.654

==============================================================================
CNS target prioritisation
==============================================================================

  #  gene     indication                    score  tier
------------------------------------------------------------------------------
  1  SYNT14   neuroinflammation              74.6  priority candidate
  2  SYNT11   epilepsy                       74.3  priority candidate
  3  SYNT12   Alzheimer disease              72.6  priority candidate
  4  SYNT09   tauopathy                      71.2  priority candidate
  5  SYNT17   tauopathy                      69.7  priority candidate

1. SYNT14 -- SYNT14 scores 74.6/100 for neuroinflammation. Strongest pillar is
   expression specificity (27.1 pts); the limiting pillar is safety (6.2 pts).
    expression specificity score=0.90 w=0.30 ->  27.1 pts
      brain/peripheral log2 ratio +4.80 (normalised 0.97); dominant cell type accounts for 78% of CNS signal
    tractability           score=0.66 w=0.25 ->  16.4 pts
      tier 'ligandable' (0.60), experimental structure available, 22 reported chemical starting points
    causal evidence        score=0.83 w=0.30 ->  24.9 pts
      genetic association 0.89, perturbation effect size 0.73
    safety                 score=0.41 w=0.15 ->   6.2 pts
      liability flags: developmental_essential; essentiality 0.37; total penalty 0.59
```

## Tests

```bash
python -m pytest -q
```

60 tests cover the published desirability knots (MW 430 Da -> 0.5, TPSA 105 A^2
-> 0.5, pKa 9 -> 0.5), score bounds and monotonicity, the
Henderson-Hasselbalch logD and net-charge relationships, window geometry and
hot-spot contiguity, gatekeeper effects, pillar additivity, ranking determinism
and the CLI contract.

## Methods and citations

The implementations below were written from the published descriptions of the
methods. No third-party source code, tables of prose or figures were copied.

- **CNS MPO desirability (0-6 composite).** Wager T.T., Hou X., Verhoest P.R. &
  Villalobos A. *Moving beyond rules: the development of a central nervous
  system multiparameter optimization (CNS MPO) approach.* ACS Chemical
  Neuroscience, 2010, 1(6):435-449. Six properties, each mapped through a
  piecewise-linear desirability transform onto [0, 1].
- **CNS property guidelines** used for the rule-of-thumb flags. Pajouhesh H. &
  Lenz G.R. *Medicinal chemical properties of successful central nervous system
  drugs.* NeuroRx, 2005, 2(4):541-553.
- **Hydropathy scale.** Kyte J. & Doolittle R.F. *A simple method for displaying
  the hydropathic character of a protein.* Journal of Molecular Biology, 1982,
  157(1):105-132.
- **Beta-sheet conformational parameters.** Chou P.Y. & Fasman G.D.
  *Empirical predictions of protein conformation.* Advances in Enzymology,
  1978, 47:45-148.
- **Net charge.** Henderson-Hasselbalch ionisation applied to consensus
  side-chain and terminal pKa values.
- **Hydrophobic moment.** Vector-sum amphipathicity measure after Eisenberg D.
  et al., *The hydrophobic moment detects periodicity in protein hydrophobicity*,
  PNAS, 1984, 81(1):140-144.
- **Target prioritisation pillars.** An original weighted composite written for
  this repository, using the tractability-tier vocabulary common to public
  target-assessment frameworks. The weights are defaults, not fitted values.

## Data provenance

All bundled data is **synthetic**. It is produced by
`scripts/generate_synthetic_data.py` with seed `20260101` and consists of
invented gene symbols (`SYNTnn`), invented compound labels (`NTD-Cnn`) and
randomly generated peptide sequences (`NTD-Pnn`). No real patient data, no real
assay measurements and no proprietary database content are included or implied.

## Disclaimer

**Research and educational use only.** This software is not a medical device.
It is not validated for clinical, diagnostic or regulatory use, and its outputs
must not be used to make decisions about the care of any person. All bundled
data is simulated.

## Author

**Naresh Vallakati** -- computational pharmacologist working at the interface of
pharmacology, toxicology and scientific software.

- MS in Pharmacology & Toxicology, Wright State University, Dayton, OH
  (2025-present)
- B.Pharm, JNTU Hyderabad
- GitHub: [nareshbhargava98](https://github.com/nareshbhargava98)
- Email: nareshbhargava98@gmail.com

## License

MIT. Copyright (c) 2026 Naresh Vallakati. See [LICENSE](LICENSE).


<!-- agent-showcase -->
## Synthetic agent showcase

See [SHOWCASE.md](SHOWCASE.md) for the source-linked report, animated walkthrough, and [SKILLS.md](SKILLS.md) index. The example is synthetic and not validated for clinical or regulatory use.
