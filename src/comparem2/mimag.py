"""The MIMAG quality tiers, as data.

Every bound here is Bowers et al. 2017 (doi:10.1038/nbt.3893), Table 1 on
p. 727, with the comparator the table prints. papers/SUMMARIES.md holds the
verbatim quotes.

**Why a module of its own.** The report needs these bounds in two places that
must not disagree: the colours of the checkm2 section, and the tiers of the
`mimag` view. They did disagree before this module existed. The checkm2
section coloured completeness green at `>= 90`, and its guidance said "≥90%",
while the sentence printed above the same table and the standard itself say
">90%". So a genome at exactly 90.0% was green and was not high quality.

Pure: this module reads no file and imports nothing from the package, so the
report and the tests use the same definitions.
"""

from __future__ import annotations

from enum import Enum

__all__ = ["HIGH_COMPLETENESS", "HIGH_CONTAMINATION", "MEDIUM_COMPLETENESS",
           "TIER_CONTAMINATION", "Tier", "completeness_band",
           "contamination_band"]


class Tier(Enum):
    """A MIMAG draft tier, or none.

    `NONE` is not one of the paper's tiers. Table 1 bounds every tier at "<10%"
    contamination, so a genome at 10% or more is in none of them. The paper's
    "All other SAGs and MAGs ... should be reported as 'low-quality drafts'" can
    be read as a catch-all, and this module does not read it so (DECISIONS.md,
    2026-12-14). Calling such a genome "low" would hide the one thing that
    matters about it.
    """

    HIGH = "high-quality draft"
    MEDIUM = "medium-quality draft"
    LOW = "low-quality draft"
    NONE = "no tier"


# High-quality draft: completeness ">90%", contamination "<5%". Both strict.
HIGH_COMPLETENESS = 90.0
HIGH_CONTAMINATION = 5.0
# Medium-quality draft: completeness "≥50%", which is inclusive.
# Medium and low share contamination "<10%", which is strict.
MEDIUM_COMPLETENESS = 50.0
TIER_CONTAMINATION = 10.0


def completeness_band(completeness: float) -> Tier:
    """The highest tier this completeness alone allows."""
    if completeness > HIGH_COMPLETENESS:  # ">90%"
        return Tier.HIGH
    if completeness >= MEDIUM_COMPLETENESS:  # "≥50%"
        return Tier.MEDIUM
    return Tier.LOW  # "<50%"


def contamination_band(contamination: float) -> Tier:
    """The highest tier this contamination alone allows.

    Never `LOW`: medium and low share one contamination bound, so whatever
    allows low allows medium too, and completeness decides between them.
    """
    if contamination < HIGH_CONTAMINATION:  # "<5%"
        return Tier.HIGH
    if contamination < TIER_CONTAMINATION:  # "<10%"
        return Tier.MEDIUM
    return Tier.NONE
