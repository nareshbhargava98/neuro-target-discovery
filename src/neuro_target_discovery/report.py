"""Plain-text report rendering for the three reasoning modules."""

from __future__ import annotations

from typing import Iterable, Sequence

from .aggregation import AggregationProfile
from .bbb import CNSMPOResult
from .prioritisation import PrioritisedTarget

__all__ = [
    "render_bbb_report",
    "render_aggregation_report",
    "render_prioritisation_report",
    "banner",
    "DISCLAIMER_LINE",
]

DISCLAIMER_LINE = (
    "Research and educational use only. Synthetic inputs; not validated for "
    "clinical or regulatory use."
)


def banner(title: str, width: int = 78) -> str:
    """Return a titled rule used as a section header."""
    return f"{'=' * width}\n{title}\n{'=' * width}"


def _bar(fraction: float, width: int = 20) -> str:
    filled = int(round(max(0.0, min(1.0, fraction)) * width))
    return "#" * filled + "." * (width - filled)


def render_bbb_report(results: Sequence[CNSMPOResult], width: int = 78) -> str:
    """Render CNS MPO results with the per-property desirability breakdown."""
    lines = [banner("Blood-brain-barrier desirability (CNS MPO, 0-6)", width)]
    for result in sorted(results, key=lambda r: r.total, reverse=True):
        lines.append("")
        lines.append(
            f"{result.compound}: {result.total:.2f} / {result.maximum:.0f}  "
            f"[{_bar(result.fraction)}]"
        )
        lines.append(f"  {result.interpretation}")
        for prop in result.properties:
            note = f"  ({prop.note})" if prop.note else ""
            lines.append(
                f"    {prop.label:<32} {prop.value:>8.2f}  d={prop.desirability:.2f}{note}"
            )
        if result.rule_flags:
            lines.append("  Rule-of-thumb flags:")
            for flag in result.rule_flags:
                lines.append(f"    - {flag}")
    lines.append("")
    lines.append(DISCLAIMER_LINE)
    return "\n".join(lines)


def render_aggregation_report(
    profiles: Sequence[AggregationProfile],
    width: int = 78,
    max_hotspots: int = 4,
) -> str:
    """Render aggregation profiles with their detected hot spots."""
    lines = [banner("Peptide aggregation propensity", width)]
    for profile in sorted(profiles, key=lambda p: p.max_score, reverse=True):
        lines.append("")
        lines.append(
            f"{profile.name}  (length {len(profile.sequence)}, "
            f"window {profile.window_size})"
        )
        lines.append(
            f"  max window score {profile.max_score:.3f} | mean {profile.mean_score:.3f} | "
            f"hot-spot coverage {profile.hotspot_coverage * 100:.0f}% | "
            f"net charge {profile.net_charge:+.2f}"
        )
        lines.append(f"  {profile.classification}")
        if profile.hotspots:
            lines.append("  Hot spots (1-based inclusive):")
            for hotspot in profile.hotspots[:max_hotspots]:
                lines.append(
                    f"    {hotspot.start + 1:>3}-{hotspot.end:<3} {hotspot.segment:<24} "
                    f"peak={hotspot.peak_score:.3f}"
                )
            if len(profile.hotspots) > max_hotspots:
                lines.append(f"    ... {len(profile.hotspots) - max_hotspots} more")
        else:
            lines.append("  No window reached the hot-spot threshold.")
    lines.append("")
    lines.append(DISCLAIMER_LINE)
    return "\n".join(lines)


def render_prioritisation_report(
    targets: Iterable[PrioritisedTarget],
    width: int = 78,
    detail: int = 3,
) -> str:
    """Render the ranked target table plus pillar detail for the leaders."""
    ranked = list(targets)
    lines = [banner("CNS target prioritisation", width)]
    lines.append("")
    lines.append(
        f"{'#':>3}  {'gene':<8} {'indication':<28} {'score':>6}  tier"
    )
    lines.append("-" * width)
    for target in ranked:
        lines.append(
            f"{target.rank:>3}  {target.gene_symbol:<8} "
            f"{target.evidence.indication[:28]:<28} {target.composite:>6.1f}  {target.tier}"
        )
    for target in ranked[:detail]:
        lines.append("")
        lines.append(f"{target.rank}. {target.gene_symbol} -- {target.explanation}")
        for pillar in target.pillars:
            lines.append(
                f"    {pillar.name:<22} score={pillar.score:.2f} "
                f"w={pillar.weight:.2f} -> {pillar.contribution:5.1f} pts"
            )
            lines.append(f"      {pillar.rationale}")
    lines.append("")
    lines.append(DISCLAIMER_LINE)
    return "\n".join(lines)
