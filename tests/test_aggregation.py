"""Tests for the peptide aggregation propensity module."""

from __future__ import annotations

import numpy as np
import pytest

from neuro_target_discovery.aggregation import (
    AggregationWeights,
    beta_profile,
    charge_fraction_ionised,
    hydropathy_profile,
    hydrophobic_moment,
    net_charge_at_ph,
    score_aggregation,
)
from neuro_target_discovery.datasets import load_peptides
from neuro_target_discovery.scales import CHOU_FASMAN_BETA, KYTE_DOOLITTLE

BETA_RICH = "VVIIVVFFIIVVLLIIVVFFIIVV"
CHARGED = "KKEEKKEEDDRRKKEEDDRRKKEE"


def test_profiles_match_the_published_scales() -> None:
    sequence = "AVLIK"
    assert hydropathy_profile(sequence).tolist() == [KYTE_DOOLITTLE[r] for r in sequence]
    assert beta_profile(sequence).tolist() == [CHOU_FASMAN_BETA[r] for r in sequence]


def test_net_charge_signs_and_single_residue_value() -> None:
    expected_alanine = 1.0 / (1.0 + 10.0 ** (7.4 - 9.6)) - 1.0 / (1.0 + 10.0 ** (2.3 - 7.4))
    assert net_charge_at_ph("A") == pytest.approx(expected_alanine, abs=1e-9)
    assert net_charge_at_ph("KKKKK") > 4.0
    assert net_charge_at_ph("DDDDD") < -4.0
    assert net_charge_at_ph("GGGGG") == pytest.approx(expected_alanine, abs=1e-9)


def test_net_charge_decreases_monotonically_with_ph() -> None:
    charges = [net_charge_at_ph("KDHEYRC", ph=ph) for ph in (2.0, 5.0, 7.4, 9.0, 12.0)]
    assert all(a > b for a, b in zip(charges, charges[1:]))


def test_charge_fraction_ionised_is_half_at_the_pka() -> None:
    assert charge_fraction_ionised(pka=7.0, ph=7.0, basic=True) == pytest.approx(0.5)
    assert charge_fraction_ionised(pka=7.0, ph=7.0, basic=False) == pytest.approx(0.5)
    assert charge_fraction_ionised(pka=10.5, ph=7.4, basic=True) > 0.99


def test_window_geometry_and_score_bounds() -> None:
    profile = score_aggregation(BETA_RICH, name="beta", window_size=6)
    assert len(profile.windows) == len(BETA_RICH) - 6 + 1
    assert all(w.end - w.start == 6 for w in profile.windows)
    assert all(0.0 <= w.score <= 1.0 for w in profile.windows)
    assert all(profile.sequence[w.start : w.end] == w.segment for w in profile.windows)
    assert profile.max_score == pytest.approx(float(np.max(profile.score_array())))


def test_hydrophobic_beta_sequence_outscores_charged_sequence() -> None:
    beta = score_aggregation(BETA_RICH, name="beta")
    charged = score_aggregation(CHARGED, name="charged")
    assert beta.max_score > charged.max_score + 0.3
    assert beta.hotspot_coverage > charged.hotspot_coverage
    assert beta.hotspots and not charged.hotspots
    assert "high aggregation propensity" in beta.classification


def test_proline_gatekeeper_lowers_the_local_score() -> None:
    without = score_aggregation(BETA_RICH, window_size=6)
    with_breaker = score_aggregation(BETA_RICH[:10] + "P" + BETA_RICH[11:], window_size=6)
    assert with_breaker.mean_score < without.mean_score
    # the windows that span the substituted position must each lose score
    for plain, mutated in zip(without.windows[5:11], with_breaker.windows[5:11]):
        assert mutated.score < plain.score
        assert mutated.breaker_fraction > plain.breaker_fraction


def test_hotspots_are_contiguous_and_within_bounds() -> None:
    profile = score_aggregation(BETA_RICH, window_size=5, threshold=0.6)
    assert profile.hotspots
    for hotspot in profile.hotspots:
        assert 0 <= hotspot.start < hotspot.end <= len(profile.sequence)
        assert hotspot.segment == profile.sequence[hotspot.start : hotspot.end]
        assert hotspot.peak_score >= hotspot.mean_score >= 0.6
        assert hotspot.length >= 5
    starts = [h.start for h in profile.hotspots]
    assert starts == sorted(starts)


def test_weights_change_the_score_predictably() -> None:
    neutral = score_aggregation(CHARGED, weights=AggregationWeights(charge=0.0))
    penalised = score_aggregation(CHARGED, weights=AggregationWeights(charge=1.0))
    assert neutral.mean_score > penalised.mean_score


def test_scoring_is_deterministic() -> None:
    first = score_aggregation(BETA_RICH).score_array()
    second = score_aggregation(BETA_RICH).score_array()
    assert np.array_equal(first, second)


def test_hydrophobic_moment_is_zero_for_a_symmetric_window() -> None:
    assert hydrophobic_moment("AAAAAAAAAAAA", angle_degrees=180.0) == pytest.approx(0.0, abs=1e-9)
    assert hydrophobic_moment("VVVVKKKKVVVV", angle_degrees=180.0) > 0.0


def test_invalid_inputs_are_rejected() -> None:
    with pytest.raises(ValueError):
        score_aggregation("VVIIX")
    with pytest.raises(ValueError):
        score_aggregation("")
    with pytest.raises(ValueError):
        score_aggregation("VVII", window_size=9)
    with pytest.raises(ValueError):
        score_aggregation(BETA_RICH, threshold=0.0)


def test_bundled_peptides_profile_and_serialise() -> None:
    peptides = load_peptides()
    assert len(peptides) == 8
    profiles = [score_aggregation(p["sequence"], name=p["name"]) for p in peptides]
    assert all(0.0 <= p.max_score <= 1.0 for p in profiles)
    payload = profiles[0].as_dict()
    assert payload["length"] == len(profiles[0].sequence)
    assert "classification" in payload
