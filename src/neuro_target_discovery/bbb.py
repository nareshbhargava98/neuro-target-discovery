"""Blood-brain-barrier desirability scoring from physicochemical descriptors.

The composite score implemented here follows the *CNS multiparameter
optimisation* (CNS MPO) design described by Wager, Hou, Verhoest & Villalobos,
*ACS Chemical Neuroscience* (2010) 1(6):435-449. Six calculated properties --
molecular weight, cLogP, cLogD(7.4), topological polar surface area, hydrogen
bond donor count and the pKa of the most basic centre -- are each transformed
through a piecewise-linear desirability function onto ``[0, 1]`` and summed to
give a composite on ``[0, 6]``.

Descriptors are accepted as plain numbers, so no cheminformatics toolkit is
required. An optional RDKit-backed helper is provided for convenience and
degrades gracefully when RDKit is not installed.

For research and educational use only; not validated for clinical use.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Final, Sequence

__all__ = [
    "PhysChemDescriptors",
    "PropertyDesirability",
    "CNSMPOResult",
    "DesirabilityFunction",
    "cns_mpo_score",
    "cns_rule_flags",
    "descriptors_from_smiles",
    "rdkit_available",
    "MPO_FUNCTIONS",
]

Breakpoints = tuple[tuple[float, float], ...]


def _piecewise_linear(x: float, breakpoints: Breakpoints) -> float:
    """Interpolate ``x`` through an ordered set of ``(value, desirability)`` knots.

    Values below the first knot take the first desirability; values above the
    last knot take the last desirability. This reproduces the flat-then-ramp
    (and hump) shapes used by the CNS MPO desirability functions.
    """
    if len(breakpoints) < 2:
        raise ValueError("a desirability function needs at least two breakpoints")
    xs = [p[0] for p in breakpoints]
    if any(b <= a for a, b in zip(xs, xs[1:])):
        raise ValueError("breakpoint x-values must be strictly increasing")

    if x <= breakpoints[0][0]:
        return float(breakpoints[0][1])
    if x >= breakpoints[-1][0]:
        return float(breakpoints[-1][1])
    for (x0, y0), (x1, y1) in zip(breakpoints, breakpoints[1:]):
        if x0 <= x <= x1:
            if x1 == x0:
                return float(y1)
            fraction = (x - x0) / (x1 - x0)
            return float(y0 + fraction * (y1 - y0))
    raise AssertionError("unreachable: x lies outside every interval")


@dataclass(frozen=True, slots=True)
class DesirabilityFunction:
    """A named, transparent piecewise-linear desirability transform."""

    name: str
    units: str
    breakpoints: Breakpoints
    shape: str

    def __call__(self, value: float) -> float:
        return _piecewise_linear(float(value), self.breakpoints)

    def describe(self) -> str:
        knots = ", ".join(f"({x:g} -> {y:g})" for x, y in self.breakpoints)
        return f"{self.name} [{self.units}], {self.shape}: {knots}"


#: Desirability transforms for the six CNS MPO properties.
MPO_FUNCTIONS: Final[dict[str, DesirabilityFunction]] = {
    "mw": DesirabilityFunction(
        name="Molecular weight",
        units="Da",
        breakpoints=((360.0, 1.0), (500.0, 0.0)),
        shape="monotonically decreasing",
    ),
    "clogp": DesirabilityFunction(
        name="cLogP",
        units="log units",
        breakpoints=((3.0, 1.0), (5.0, 0.0)),
        shape="monotonically decreasing",
    ),
    "clogd": DesirabilityFunction(
        name="cLogD (pH 7.4)",
        units="log units",
        breakpoints=((2.0, 1.0), (4.0, 0.0)),
        shape="monotonically decreasing",
    ),
    "tpsa": DesirabilityFunction(
        name="Topological polar surface area",
        units="A^2",
        breakpoints=((20.0, 0.0), (40.0, 1.0), (90.0, 1.0), (120.0, 0.0)),
        shape="hump (optimum 40-90)",
    ),
    "hbd": DesirabilityFunction(
        name="Hydrogen bond donors",
        units="count",
        breakpoints=((0.5, 1.0), (3.5, 0.0)),
        shape="monotonically decreasing",
    ),
    "pka": DesirabilityFunction(
        name="pKa of most basic centre",
        units="pKa units",
        breakpoints=((8.0, 1.0), (10.0, 0.0)),
        shape="monotonically decreasing",
    ),
}


@dataclass(frozen=True, slots=True)
class PhysChemDescriptors:
    """Plain numeric descriptors for one compound.

    Attributes
    ----------
    name:
        Free-text compound label used in reports.
    mw:
        Molecular weight in daltons.
    clogp:
        Calculated octanol/water partition coefficient of the neutral species.
    clogd:
        Calculated distribution coefficient at pH 7.4. When omitted it is
        approximated from ``clogp`` and ``pka`` (see :meth:`effective_clogd`).
    tpsa:
        Topological polar surface area in square angstroms.
    hbd:
        Number of hydrogen bond donors.
    pka:
        pKa of the most basic centre. ``None`` means "no basic centre", which
        the CNS MPO convention scores as maximally desirable.
    """

    name: str
    mw: float
    clogp: float
    tpsa: float
    hbd: int
    clogd: float | None = None
    pka: float | None = None

    def __post_init__(self) -> None:
        if self.mw <= 0:
            raise ValueError("mw must be positive")
        if self.tpsa < 0:
            raise ValueError("tpsa cannot be negative")
        if self.hbd < 0:
            raise ValueError("hbd cannot be negative")

    def effective_clogd(self) -> float:
        """Return cLogD(7.4), approximated when it was not supplied.

        For a mono-basic compound the Henderson-Hasselbalch relationship gives
        ``logD = logP - log10(1 + 10**(pKa - pH))``. When no basic centre is
        present the neutral species dominates and ``logD == logP``.
        """
        if self.clogd is not None:
            return float(self.clogd)
        if self.pka is None:
            return float(self.clogp)
        import math

        return float(self.clogp - math.log10(1.0 + 10.0 ** (self.pka - 7.4)))


@dataclass(frozen=True, slots=True)
class PropertyDesirability:
    """Per-property contribution to the composite score."""

    key: str
    label: str
    value: float
    desirability: float
    rule: str
    note: str = ""


@dataclass(frozen=True, slots=True)
class CNSMPOResult:
    """Composite CNS MPO outcome with a full per-property breakdown."""

    compound: str
    total: float
    properties: tuple[PropertyDesirability, ...]
    interpretation: str
    rule_flags: tuple[str, ...] = field(default_factory=tuple)

    @property
    def maximum(self) -> float:
        """Maximum attainable composite score (one desirability unit per property)."""
        return float(len(self.properties))

    @property
    def fraction(self) -> float:
        """Composite score expressed on ``[0, 1]``."""
        return self.total / self.maximum if self.properties else 0.0

    def as_dict(self) -> dict[str, object]:
        """Return a JSON-serialisable view of the result."""
        return {
            "compound": self.compound,
            "cns_mpo_total": round(self.total, 3),
            "cns_mpo_max": self.maximum,
            "fraction": round(self.fraction, 3),
            "interpretation": self.interpretation,
            "rule_flags": list(self.rule_flags),
            "properties": [
                {
                    "key": p.key,
                    "label": p.label,
                    "value": round(p.value, 3),
                    "desirability": round(p.desirability, 3),
                    "rule": p.rule,
                    "note": p.note,
                }
                for p in self.properties
            ],
        }


def _interpret(total: float) -> str:
    """Map a composite score onto a plain-language likelihood statement."""
    if total >= 4.5:
        return "high CNS desirability; descriptor profile consistent with good brain exposure"
    if total >= 4.0:
        return "favourable CNS desirability; typical of marketed CNS drugs"
    if total >= 3.0:
        return "borderline CNS desirability; optimisation of the weakest properties advised"
    return "low CNS desirability; brain penetration unlikely without redesign"


def cns_rule_flags(descriptors: PhysChemDescriptors) -> tuple[str, ...]:
    """Return transparent rule-of-thumb warnings for CNS exposure.

    The thresholds are the widely used CNS property guidelines summarised by
    Pajouhesh H. & Lenz G.R., *NeuroRx* (2005) 2(4):541-553: molecular weight
    below ~450 Da, TPSA below ~90 A^2 and no more than three hydrogen bond
    donors. They complement, rather than replace, the CNS MPO composite.
    """
    flags: list[str] = []
    if descriptors.mw > 450:
        flags.append(f"MW {descriptors.mw:.0f} Da exceeds the ~450 Da CNS guideline")
    if descriptors.tpsa > 90:
        flags.append(f"TPSA {descriptors.tpsa:.0f} A^2 exceeds the ~90 A^2 CNS guideline")
    if descriptors.hbd > 3:
        flags.append(f"{descriptors.hbd} hydrogen bond donors exceeds the <=3 CNS guideline")
    if descriptors.effective_clogd() > 4:
        flags.append(
            f"cLogD(7.4) {descriptors.effective_clogd():.2f} is high; "
            "non-specific binding and clearance risk"
        )
    return tuple(flags)


def cns_mpo_score(descriptors: PhysChemDescriptors) -> CNSMPOResult:
    """Compute the 0-6 CNS MPO composite score with a per-property breakdown.

    Reference: Wager T.T., Hou X., Verhoest P.R. & Villalobos A., *ACS Chemical
    Neuroscience* (2010) 1(6):435-449.
    """
    clogd = descriptors.effective_clogd()
    pka_value = descriptors.pka if descriptors.pka is not None else 0.0
    pka_note = (
        "" if descriptors.pka is not None else "no basic centre supplied; scored as non-basic"
    )
    clogd_note = "" if descriptors.clogd is not None else "estimated from cLogP and pKa"

    raw: Sequence[tuple[str, float, str]] = (
        ("mw", float(descriptors.mw), ""),
        ("clogp", float(descriptors.clogp), ""),
        ("clogd", clogd, clogd_note),
        ("tpsa", float(descriptors.tpsa), ""),
        ("hbd", float(descriptors.hbd), ""),
        ("pka", float(pka_value), pka_note),
    )

    properties: list[PropertyDesirability] = []
    for key, value, note in raw:
        fn = MPO_FUNCTIONS[key]
        properties.append(
            PropertyDesirability(
                key=key,
                label=fn.name,
                value=value,
                desirability=fn(value),
                rule=fn.describe(),
                note=note,
            )
        )

    total = float(sum(p.desirability for p in properties))
    return CNSMPOResult(
        compound=descriptors.name,
        total=total,
        properties=tuple(properties),
        interpretation=_interpret(total),
        rule_flags=cns_rule_flags(descriptors),
    )


def rdkit_available() -> bool:
    """Return ``True`` when the optional RDKit extra is importable."""
    try:  # pragma: no cover - depends on optional install
        import rdkit  # noqa: F401
    except ImportError:
        return False
    return True


def descriptors_from_smiles(
    smiles: str,
    name: str | None = None,
    pka: float | None = None,
) -> PhysChemDescriptors:
    """Build descriptors from a SMILES string using the optional RDKit extra.

    This is a convenience path only. The core scoring functions never require
    RDKit; supply :class:`PhysChemDescriptors` directly when it is unavailable.

    Raises
    ------
    RuntimeError
        If RDKit is not installed, or if the SMILES cannot be parsed.
    """
    try:  # pragma: no cover - exercised only with the optional extra installed
        from rdkit import Chem
        from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
    except ImportError as exc:  # pragma: no cover - default environment path
        raise RuntimeError(
            "SMILES input requires the optional 'chem' extra (pip install "
            "neuro-target-discovery[chem]). Pass PhysChemDescriptors with numeric "
            "values instead to run without RDKit."
        ) from exc

    mol = Chem.MolFromSmiles(smiles)  # pragma: no cover - optional path
    if mol is None:  # pragma: no cover - optional path
        raise RuntimeError(f"could not parse SMILES: {smiles!r}")
    return PhysChemDescriptors(  # pragma: no cover - optional path
        name=name or smiles,
        mw=float(Descriptors.MolWt(mol)),
        clogp=float(Crippen.MolLogP(mol)),
        tpsa=float(rdMolDescriptors.CalcTPSA(mol)),
        hbd=int(rdMolDescriptors.CalcNumHBD(mol)),
        pka=pka,
    )
