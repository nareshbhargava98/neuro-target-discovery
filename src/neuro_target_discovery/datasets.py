"""Loaders for the bundled synthetic datasets."""

from __future__ import annotations

import json
from importlib import resources
from pathlib import Path
from typing import Any

from .bbb import PhysChemDescriptors

__all__ = ["load_json_resource", "load_compounds", "load_peptides", "dataset_disclaimer"]


def load_json_resource(filename: str, path: str | Path | None = None) -> dict[str, Any]:
    """Read a bundled JSON dataset, or a user-supplied file when ``path`` is given."""
    if path is not None:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    resource = resources.files("neuro_target_discovery.data") / filename
    return json.loads(resource.read_text(encoding="utf-8"))


def dataset_disclaimer(filename: str = "synthetic_target_evidence.json") -> str:
    """Return the provenance disclaimer stored in a dataset's ``_meta`` block."""
    payload = load_json_resource(filename)
    return str(payload.get("_meta", {}).get("disclaimer", "synthetic data"))


def load_compounds(path: str | Path | None = None) -> list[PhysChemDescriptors]:
    """Return the synthetic compound descriptor sets as dataclasses."""
    payload = load_json_resource("synthetic_compounds.json", path)
    records = payload["compounds"] if isinstance(payload, dict) else payload
    return [
        PhysChemDescriptors(
            name=str(record["name"]),
            mw=float(record["mw"]),
            clogp=float(record["clogp"]),
            tpsa=float(record["tpsa"]),
            hbd=int(record["hbd"]),
            clogd=None if record.get("clogd") is None else float(record["clogd"]),
            pka=None if record.get("pka") is None else float(record["pka"]),
        )
        for record in records
    ]


def load_peptides(path: str | Path | None = None) -> list[dict[str, str]]:
    """Return the synthetic peptide records as plain dictionaries."""
    payload = load_json_resource("synthetic_peptides.json", path)
    records = payload["peptides"] if isinstance(payload, dict) else payload
    return [
        {
            "name": str(record["name"]),
            "design": str(record.get("design", "")),
            "sequence": str(record["sequence"]),
        }
        for record in records
    ]
