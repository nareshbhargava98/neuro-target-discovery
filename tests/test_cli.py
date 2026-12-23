"""Tests for the CLI surface and report rendering."""

from __future__ import annotations

import json

import pytest

from neuro_target_discovery.cli import main
from neuro_target_discovery.datasets import dataset_disclaimer


def test_demo_runs_and_covers_all_three_modules(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["demo"]) == 0
    out = capsys.readouterr().out
    assert "Blood-brain-barrier desirability" in out
    assert "Peptide aggregation propensity" in out
    assert "CNS target prioritisation" in out
    assert "not validated for clinical" in out


def test_json_output_is_machine_readable(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["--json", "prioritise", "--top", "3"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert len(payload) == 3
    assert [row["rank"] for row in payload] == [1, 2, 3]


def test_bbb_subcommand_with_explicit_descriptors(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(
        ["--json", "bbb", "--name", "Q1", "--mw", "320", "--clogp", "2.2",
         "--clogd", "1.5", "--tpsa", "55", "--hbd", "0", "--pka", "7.0"]
    ) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload[0]["compound"] == "Q1"
    assert payload[0]["cns_mpo_total"] == pytest.approx(6.0, abs=1e-6)


def test_bbb_subcommand_requires_descriptors_or_dataset() -> None:
    with pytest.raises(SystemExit):
        main(["bbb", "--mw", "320"])


def test_aggregate_subcommand_reports_hotspots(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["--json", "aggregate", "--sequence", "VVIIVVFFIIVVLLIIVVFFIIVV"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload[0]["hotspots"]
    assert payload[0]["hotspots"][0]["start"] >= 1


def test_dataset_disclaimer_marks_data_as_synthetic() -> None:
    assert "Synthetic data" in dataset_disclaimer()
