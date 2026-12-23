"""Tests for the explainable target prioritisation module."""

from __future__ import annotations

import math
from dataclasses import replace

import pytest

from neuro_target_discovery.prioritisation import (
    PriorityWeights,
    TargetEvidence,
    load_target_evidence,
    prioritise_targets,
    score_target,
)


def make(**overrides: object) -> TargetEvidence:
    base: dict[str, object] = {
        "gene_symbol": "SYNX1",
        "target_class": "kinase",
        "indication": "tauopathy",
        "brain_expression_tpm": 40.0,
        "peripheral_expression_tpm": 5.0,
        "cell_type_specificity": 0.7,
        "genetic_association": 0.6,
        "perturbation_effect": 0.5,
        "tractability_tier": "ligandable",
        "has_structure": True,
        "known_ligands": 20,
        "essentiality_score": 0.2,
        "safety_flags": (),
    }
    base.update(overrides)
    return TargetEvidence(**base)  # type: ignore[arg-type]


def test_composite_equals_sum_of_contributions_and_is_bounded() -> None:
    composite, pillars = score_target(make())
    assert len(pillars) == 4
    assert composite == pytest.approx(sum(p.contribution for p in pillars))
    assert 0.0 <= composite <= 100.0
    assert sum(p.weight for p in pillars) == pytest.approx(1.0)
    assert all(0.0 <= p.score <= 1.0 for p in pillars)


def test_brain_enrichment_matches_log2_ratio() -> None:
    evidence = make(brain_expression_tpm=49.0, peripheral_expression_tpm=4.0)
    assert evidence.brain_enrichment_log2() == pytest.approx(math.log2(50.0 / 5.0))
    assert make(brain_expression_tpm=5.0, peripheral_expression_tpm=5.0).brain_enrichment_log2() == 0.0


def test_higher_brain_enrichment_raises_the_composite() -> None:
    low, _ = score_target(make(brain_expression_tpm=6.0))
    high, _ = score_target(make(brain_expression_tpm=400.0))
    assert high > low + 5.0


def test_safety_flags_and_essentiality_reduce_the_composite() -> None:
    clean, _ = score_target(make())
    flagged, pillars = score_target(make(safety_flags=("cardiac_expression",)))
    essential, _ = score_target(make(essentiality_score=0.9))
    assert flagged < clean
    assert essential < clean
    safety = next(p for p in pillars if p.name == "safety")
    assert "cardiac_expression" in safety.rationale


def test_safety_pillar_floors_at_zero() -> None:
    _, pillars = score_target(
        make(
            safety_flags=(
                "cardiac_expression",
                "hepatic_liability",
                "developmental_essential",
                "immune_modulation",
            ),
            essentiality_score=1.0,
        )
    )
    safety = next(p for p in pillars if p.name == "safety")
    assert safety.score == pytest.approx(0.0)
    assert safety.contribution == pytest.approx(0.0)


def test_tractability_tier_ordering_is_respected() -> None:
    tiers = ["challenging", "biologic_only", "ligandable", "structure_enabled",
             "clinical_precedent"]
    scores = [score_target(make(tractability_tier=t))[0] for t in tiers]
    assert all(a < b for a, b in zip(scores, scores[1:]))


def test_ranking_is_ordered_dense_and_deterministic() -> None:
    records = load_target_evidence()
    ranked = prioritise_targets(records)
    assert len(ranked) == len(records)
    assert [t.rank for t in ranked] == list(range(1, len(ranked) + 1))
    scores = [t.composite for t in ranked]
    assert all(a >= b for a, b in zip(scores, scores[1:]))
    again = prioritise_targets(records)
    assert [t.gene_symbol for t in again] == [t.gene_symbol for t in ranked]


def test_ties_break_alphabetically_by_symbol() -> None:
    a = make(gene_symbol="SYNB2")
    b = replace(a, gene_symbol="SYNA1")
    ranked = prioritise_targets([a, b])
    assert ranked[0].composite == pytest.approx(ranked[1].composite)
    assert [t.gene_symbol for t in ranked] == ["SYNA1", "SYNB2"]


def test_top_n_truncates_without_changing_order() -> None:
    records = load_target_evidence()
    full = prioritise_targets(records)
    top = prioritise_targets(records, top_n=5)
    assert len(top) == 5
    assert [t.gene_symbol for t in top] == [t.gene_symbol for t in full[:5]]


def test_weights_shift_the_ranking() -> None:
    records = load_target_evidence()
    safety_first = prioritise_targets(
        records, weights=PriorityWeights(specificity=0.1, tractability=0.1, causal=0.1, safety=0.7)
    )
    leader = safety_first[0]
    safety_pillar = next(p for p in leader.pillars if p.name == "safety")
    assert safety_pillar.weight == pytest.approx(0.7)
    assert safety_pillar.score >= 0.8


def test_bundled_table_is_valid_and_serialisable() -> None:
    records = load_target_evidence()
    assert len(records) == 24
    assert len({r.gene_symbol for r in records}) == len(records)
    payload = prioritise_targets(records, top_n=1)[0].as_dict()
    assert payload["rank"] == 1
    assert len(payload["pillars"]) == 4
    assert 0.0 <= float(payload["composite"]) <= 100.0


def test_invalid_records_are_rejected() -> None:
    with pytest.raises(ValueError):
        make(tractability_tier="unobtainium")
    with pytest.raises(ValueError):
        make(genetic_association=1.4)
    with pytest.raises(ValueError):
        make(safety_flags=("not_a_flag",))
    with pytest.raises(ValueError):
        make(brain_expression_tpm=-1.0)
