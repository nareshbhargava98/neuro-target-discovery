"""Aggregation propensity scoring for amyloid- and tau-like peptide sequences.

The model is deliberately transparent and built only from published numeric
property scales:

* Kyte-Doolittle hydropathy (Kyte & Doolittle, *J. Mol. Biol.* 1982,
  157:105-132) captures the buried-hydrophobic character of amyloidogenic
  stretches.
* Chou-Fasman beta-sheet conformational parameters (Chou & Fasman,
  *Adv. Enzymol.* 1978, 47:45-148) capture cross-beta compatibility.
* Net charge is computed with the Henderson-Hasselbalch equation from
  consensus side-chain pKa values; high charge density opposes self-assembly,
  the "gatekeeper" effect long described for charged and proline residues.

A sliding window combines the three terms into a per-window score on
``[0, 1]``; contiguous high-scoring windows are merged into aggregation
hot spots.

For research and educational use only; not validated for clinical use.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Final, Sequence

import numpy as np

from .scales import (
    ANIONIC_RESIDUES,
    BETA_MAX,
    BETA_MIN,
    C_TERMINUS_PKA,
    CATIONIC_RESIDUES,
    CHOU_FASMAN_BETA,
    KD_MAX,
    KD_MIN,
    KYTE_DOOLITTLE,
    N_TERMINUS_PKA,
    SIDE_CHAIN_PKA,
    validate_sequence,
)

__all__ = [
    "AggregationWeights",
    "AggregationWindow",
    "AggregationHotspot",
    "AggregationProfile",
    "net_charge_at_ph",
    "hydropathy_profile",
    "beta_profile",
    "score_aggregation",
]

#: Beta-breaking residues that act as structural gatekeepers against cross-beta packing.
BETA_BREAKERS: Final[frozenset[str]] = frozenset({"P", "G"})

#: Charge density (|charge| per residue) at which the charge penalty saturates.
CHARGE_SATURATION: Final[float] = 0.40


@dataclass(frozen=True, slots=True)
class AggregationWeights:
    """Weights of the three additive terms of the window score.

    ``hydropathy`` and ``beta`` are rewards, ``charge`` and ``breaker`` are
    penalties. The reward weights are normalised to sum to one so that the
    score stays interpretable on ``[0, 1]``.
    """

    hydropathy: float = 0.45
    beta: float = 0.55
    charge: float = 0.35
    breaker: float = 0.25

    def __post_init__(self) -> None:
        if self.hydropathy < 0 or self.beta < 0:
            raise ValueError("reward weights must be non-negative")
        if self.hydropathy + self.beta <= 0:
            raise ValueError("at least one reward weight must be positive")
        if self.charge < 0 or self.breaker < 0:
            raise ValueError("penalty weights must be non-negative")


@dataclass(frozen=True, slots=True)
class AggregationWindow:
    """Scores for one sliding window of the sequence (0-based, end-exclusive)."""

    start: int
    end: int
    segment: str
    mean_hydropathy: float
    mean_beta: float
    charge_density: float
    breaker_fraction: float
    score: float


@dataclass(frozen=True, slots=True)
class AggregationHotspot:
    """A merged run of windows whose score exceeds the hot-spot threshold."""

    start: int
    end: int
    segment: str
    peak_score: float
    mean_score: float

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass(frozen=True, slots=True)
class AggregationProfile:
    """Complete aggregation assessment for a peptide sequence."""

    name: str
    sequence: str
    window_size: int
    weights: AggregationWeights
    windows: tuple[AggregationWindow, ...]
    hotspots: tuple[AggregationHotspot, ...]
    net_charge: float
    mean_score: float
    max_score: float
    hotspot_coverage: float
    classification: str

    def score_array(self) -> np.ndarray:
        """Return the window scores as a numpy array."""
        return np.array([w.score for w in self.windows], dtype=float)

    def as_dict(self) -> dict[str, object]:
        """Return a JSON-serialisable view of the profile."""
        return {
            "name": self.name,
            "sequence": self.sequence,
            "length": len(self.sequence),
            "window_size": self.window_size,
            "net_charge_ph7_4": round(self.net_charge, 3),
            "mean_window_score": round(self.mean_score, 4),
            "max_window_score": round(self.max_score, 4),
            "hotspot_coverage": round(self.hotspot_coverage, 4),
            "classification": self.classification,
            "hotspots": [
                {
                    "start": h.start + 1,
                    "end": h.end,
                    "segment": h.segment,
                    "peak_score": round(h.peak_score, 4),
                    "mean_score": round(h.mean_score, 4),
                }
                for h in self.hotspots
            ],
        }


def net_charge_at_ph(sequence: str, ph: float = 7.4) -> float:
    """Return the Henderson-Hasselbalch net charge of a peptide at ``ph``.

    Cationic groups contribute ``1 / (1 + 10**(pH - pKa))`` and anionic groups
    ``-1 / (1 + 10**(pKa - pH))``; the free alpha-amino and alpha-carboxyl
    termini are included.
    """
    seq = validate_sequence(sequence)
    charge = 1.0 / (1.0 + 10.0 ** (ph - N_TERMINUS_PKA))
    charge -= 1.0 / (1.0 + 10.0 ** (C_TERMINUS_PKA - ph))
    for residue in seq:
        pka = SIDE_CHAIN_PKA.get(residue)
        if pka is None:
            continue
        if residue in CATIONIC_RESIDUES:
            charge += 1.0 / (1.0 + 10.0 ** (ph - pka))
        elif residue in ANIONIC_RESIDUES:
            charge -= 1.0 / (1.0 + 10.0 ** (pka - ph))
    return float(charge)


def _residue_charge(residue: str, ph: float) -> float:
    """Return the side-chain charge of a single residue at ``ph``."""
    pka = SIDE_CHAIN_PKA.get(residue)
    if pka is None:
        return 0.0
    if residue in CATIONIC_RESIDUES:
        return 1.0 / (1.0 + 10.0 ** (ph - pka))
    return -1.0 / (1.0 + 10.0 ** (pka - ph))


def hydropathy_profile(sequence: str) -> np.ndarray:
    """Return the per-residue Kyte-Doolittle hydropathy index."""
    seq = validate_sequence(sequence)
    return np.array([KYTE_DOOLITTLE[r] for r in seq], dtype=float)


def beta_profile(sequence: str) -> np.ndarray:
    """Return the per-residue Chou-Fasman beta-sheet conformational parameter."""
    seq = validate_sequence(sequence)
    return np.array([CHOU_FASMAN_BETA[r] for r in seq], dtype=float)


def _normalise(value: float, low: float, high: float) -> float:
    return float(min(1.0, max(0.0, (value - low) / (high - low))))


def _classify(max_score: float, coverage: float) -> str:
    if max_score >= 0.70 and coverage >= 0.20:
        return "high aggregation propensity: multiple strong cross-beta hot spots"
    if max_score >= 0.70:
        return "moderate-high aggregation propensity: a focal cross-beta hot spot"
    if max_score >= 0.55:
        return "moderate aggregation propensity: marginal hot spots, context dependent"
    return "low aggregation propensity: no window reaches the hot-spot threshold"


def _merge_hotspots(
    windows: Sequence[AggregationWindow],
    sequence: str,
    threshold: float,
) -> tuple[AggregationHotspot, ...]:
    hotspots: list[AggregationHotspot] = []
    current: list[AggregationWindow] = []

    def flush() -> None:
        if not current:
            return
        start = current[0].start
        end = current[-1].end
        scores = [w.score for w in current]
        hotspots.append(
            AggregationHotspot(
                start=start,
                end=end,
                segment=sequence[start:end],
                peak_score=float(max(scores)),
                mean_score=float(sum(scores) / len(scores)),
            )
        )

    for window in windows:
        if window.score >= threshold:
            if current and window.start > current[-1].end:
                flush()
                current = []
            current.append(window)
        else:
            flush()
            current = []
    flush()
    return tuple(hotspots)


def score_aggregation(
    sequence: str,
    name: str = "peptide",
    window_size: int = 7,
    threshold: float = 0.55,
    ph: float = 7.4,
    weights: AggregationWeights | None = None,
) -> AggregationProfile:
    """Score the aggregation propensity of a peptide sequence.

    Parameters
    ----------
    sequence:
        One-letter amino-acid sequence (for example the amyloid-beta 1-42
        peptide or a tau repeat-domain fragment).
    name:
        Label used in reports.
    window_size:
        Length of the sliding window. Values of 5-8 residues match the length
        of the steric-zipper segments typically reported for amyloid cores.
    threshold:
        Window score at or above which a window is called a hot spot.
    ph:
        pH used for the Henderson-Hasselbalch charge term.
    weights:
        Optional override of the additive term weights.

    Returns
    -------
    AggregationProfile
        Per-window scores, merged hot spots and a summary classification.
    """
    seq = validate_sequence(sequence)
    if window_size < 3:
        raise ValueError("window_size must be at least 3")
    if window_size > len(seq):
        raise ValueError(
            f"window_size ({window_size}) exceeds sequence length ({len(seq)})"
        )
    if not 0.0 < threshold <= 1.0:
        raise ValueError("threshold must lie in (0, 1]")

    w = weights or AggregationWeights()
    reward_total = w.hydropathy + w.beta

    kd = hydropathy_profile(seq)
    beta = beta_profile(seq)
    charges = np.array([abs(_residue_charge(r, ph)) for r in seq], dtype=float)
    breakers = np.array([1.0 if r in BETA_BREAKERS else 0.0 for r in seq], dtype=float)

    windows: list[AggregationWindow] = []
    for start in range(0, len(seq) - window_size + 1):
        end = start + window_size
        mean_kd = float(kd[start:end].mean())
        mean_beta = float(beta[start:end].mean())
        charge_density = float(charges[start:end].mean())
        breaker_fraction = float(breakers[start:end].mean())

        reward = (
            w.hydropathy * _normalise(mean_kd, KD_MIN, KD_MAX)
            + w.beta * _normalise(mean_beta, BETA_MIN, BETA_MAX)
        ) / reward_total
        penalty = w.charge * min(1.0, charge_density / CHARGE_SATURATION)
        penalty += w.breaker * breaker_fraction
        score = float(min(1.0, max(0.0, reward - penalty)))

        windows.append(
            AggregationWindow(
                start=start,
                end=end,
                segment=seq[start:end],
                mean_hydropathy=mean_kd,
                mean_beta=mean_beta,
                charge_density=charge_density,
                breaker_fraction=breaker_fraction,
                score=score,
            )
        )

    hotspots = _merge_hotspots(windows, seq, threshold)
    covered = {i for h in hotspots for i in range(h.start, h.end)}
    coverage = len(covered) / len(seq)
    scores = [win.score for win in windows]
    max_score = max(scores)

    return AggregationProfile(
        name=name,
        sequence=seq,
        window_size=window_size,
        weights=w,
        windows=tuple(windows),
        hotspots=hotspots,
        net_charge=net_charge_at_ph(seq, ph=ph),
        mean_score=float(sum(scores) / len(scores)),
        max_score=float(max_score),
        hotspot_coverage=float(coverage),
        classification=_classify(max_score, coverage),
    )


def charge_fraction_ionised(pka: float, ph: float, basic: bool) -> float:
    """Return the ionised fraction of a group, used by the charge term.

    Exposed for testing and for reuse by notebooks; ``basic`` selects the
    protonated-cation form rather than the deprotonated-anion form.
    """
    if basic:
        return 1.0 / (1.0 + 10.0 ** (ph - pka))
    return 1.0 / (1.0 + 10.0 ** (pka - ph))


def hydrophobic_moment(sequence: str, angle_degrees: float = 100.0) -> float:
    """Return the Eisenberg-style hydrophobic moment of the whole sequence.

    The moment is the vector sum of per-residue hydropathy values placed at
    fixed angular increments (100 degrees reproduces an ideal alpha-helix,
    180 degrees an ideal beta-strand). It is reported alongside the window
    scores as a global amphipathicity indicator.
    """
    kd = hydropathy_profile(sequence)
    angles = np.deg2rad(angle_degrees) * np.arange(kd.size)
    x = float(np.sum(kd * np.cos(angles)))
    y = float(np.sum(kd * np.sin(angles)))
    return math.hypot(x, y) / kd.size
