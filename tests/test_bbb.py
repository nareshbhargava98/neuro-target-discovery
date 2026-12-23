"""Tests for the CNS MPO blood-brain-barrier desirability module."""

from __future__ import annotations

import math

import pytest

from neuro_target_discovery.bbb import (
    MPO_FUNCTIONS,
    PhysChemDescriptors,
    cns_mpo_score,
    cns_rule_flags,
    rdkit_available,
)
from neuro_target_discovery.datasets import load_compounds


def make(**overrides: float | int | str | None) -> PhysChemDescriptors:
    base: dict[str, object] = {
        "name": "test",
        "mw": 350.0,
        "clogp": 2.5,
        "tpsa": 60.0,
        "hbd": 1,
        "clogd": 2.0,
        "pka": 7.5,
    }
    base.update(overrides)
    return PhysChemDescriptors(**base)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ("key", "value", "expected"),
    [
        ("mw", 360.0, 1.0),
        ("mw", 430.0, 0.5),
        ("mw", 500.0, 0.0),
        ("mw", 650.0, 0.0),
        ("clogp", 3.0, 1.0),
        ("clogp", 4.0, 0.5),
        ("clogp", 5.0, 0.0),
        ("clogd", 3.0, 0.5),
        ("tpsa", 20.0, 0.0),
        ("tpsa", 30.0, 0.5),
        ("tpsa", 40.0, 1.0),
        ("tpsa", 90.0, 1.0),
        ("tpsa", 105.0, 0.5),
        ("tpsa", 120.0, 0.0),
        ("hbd", 0.0, 1.0),
        ("hbd", 2.0, 0.5),
        ("hbd", 4.0, 0.0),
        ("pka", 8.0, 1.0),
        ("pka", 9.0, 0.5),
        ("pka", 10.5, 0.0),
    ],
)
def test_desirability_knots_and_midpoints(key: str, value: float, expected: float) -> None:
    """Each transform must reproduce its published knots and linear midpoints."""
    assert MPO_FUNCTIONS[key](value) == pytest.approx(expected, abs=1e-9)


def test_total_is_sum_of_six_desirabilities_and_bounded() -> None:
    result = cns_mpo_score(make())
    assert len(result.properties) == 6
    assert result.total == pytest.approx(sum(p.desirability for p in result.properties))
    assert 0.0 <= result.total <= 6.0
    assert all(0.0 <= p.desirability <= 1.0 for p in result.properties)
    assert result.fraction == pytest.approx(result.total / 6.0)


def test_perfect_and_worst_case_profiles_hit_the_bounds() -> None:
    best = cns_mpo_score(make(mw=300.0, clogp=2.0, clogd=1.0, tpsa=60.0, hbd=0, pka=6.0))
    worst = cns_mpo_score(make(mw=700.0, clogp=7.0, clogd=6.0, tpsa=200.0, hbd=8, pka=12.0))
    assert best.total == pytest.approx(6.0)
    assert worst.total == pytest.approx(0.0)
    assert "high CNS desirability" in best.interpretation
    assert "low CNS desirability" in worst.interpretation


def test_score_is_monotonically_non_increasing_in_molecular_weight() -> None:
    totals = [cns_mpo_score(make(mw=mw)).total for mw in (300, 360, 400, 450, 500, 600)]
    assert all(a >= b - 1e-12 for a, b in zip(totals, totals[1:]))
    assert totals[0] > totals[-1]


def test_missing_pka_is_scored_as_non_basic() -> None:
    result = cns_mpo_score(make(pka=None, clogd=2.0))
    pka_property = next(p for p in result.properties if p.key == "pka")
    assert pka_property.desirability == pytest.approx(1.0)
    assert "no basic centre" in pka_property.note


def test_clogd_estimated_by_henderson_hasselbalch_when_absent() -> None:
    descriptors = make(clogd=None, clogp=3.0, pka=9.4)
    expected = 3.0 - math.log10(1.0 + 10.0 ** (9.4 - 7.4))
    assert descriptors.effective_clogd() == pytest.approx(expected, abs=1e-9)
    assert expected < 3.0  # basic centre must lower the distribution coefficient


def test_rule_flags_fire_on_published_cns_thresholds() -> None:
    flags = cns_rule_flags(make(mw=520.0, tpsa=140.0, hbd=5, clogd=4.5))
    joined = " | ".join(flags)
    assert len(flags) == 4
    assert "450" in joined and "90" in joined and "donors" in joined
    assert cns_rule_flags(make()) == ()


def test_invalid_descriptors_are_rejected() -> None:
    with pytest.raises(ValueError):
        make(mw=0.0)
    with pytest.raises(ValueError):
        make(hbd=-1)
    with pytest.raises(ValueError):
        make(tpsa=-5.0)


def test_bundled_compounds_score_and_serialise() -> None:
    compounds = load_compounds()
    assert len(compounds) == 12
    results = [cns_mpo_score(c) for c in compounds]
    assert all(0.0 <= r.total <= 6.0 for r in results)
    payload = results[0].as_dict()
    assert payload["cns_mpo_max"] == 6.0
    assert len(payload["properties"]) == 6
    cns_biased = [r.total for r, c in zip(results, compounds) if c.mw < 420]
    peripheral = [r.total for r, c in zip(results, compounds) if c.mw >= 480]
    assert cns_biased and peripheral
    assert sum(cns_biased) / len(cns_biased) > sum(peripheral) / len(peripheral)


def test_core_scoring_never_requires_rdkit() -> None:
    """The scoring path must work regardless of the optional chem extra."""
    assert isinstance(rdkit_available(), bool)
    assert cns_mpo_score(make()).total > 0
