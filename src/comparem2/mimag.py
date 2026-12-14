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

from dataclasses import dataclass
from enum import Enum

__all__ = ["HIGH_COMPLETENESS", "HIGH_CONTAMINATION", "MEDIUM_COMPLETENESS",
           "RNAs", "RRNA", "STANDARD_AMINO_ACIDS", "TIER_CONTAMINATION",
           "TRNA_AMINO_ACIDS", "Tier", "Verdict", "classify",
           "completeness_band", "contamination_band", "standard_amino_acid"]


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


# --- the rRNA and tRNA criteria ----------------------------------------
# Both belong to high-quality draft only.

# "Presence of the 23S, 16S, and 5S rRNA genes" (Table 1). Nothing in the
# paper says full-length, and a partial gene does not count here, following
# the CheckM2 paper's paraphrase of the criterion as "full-length 16S RNA"
# (DECISIONS.md, 2026-12-14).
RRNA = ("23S", "16S", "5S")

# "tRNAs for at least 18 of the 20 possible amino acids" (main text, p. 728).
# Table 1 says "at least 18 tRNAs" instead, and the paper does not reconcile
# the two. This reads the main text's: it is the more specific, and the only one
# a nearly complete genome can fail, since 116_2 alone carries 68 tRNA genes.
TRNA_AMINO_ACIDS = 18
STANDARD_AMINO_ACIDS = frozenset({
    "Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile",
    "Leu", "Lys", "Met", "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val",
})

# tRNAscan-SE's names for two tRNAs that carry a standard amino acid under
# another label: the initiator, and the isoleucine tRNA that reads AUA.
# Selenocysteine and pyrrolysine are amino acids but not among the 20, so
# `SeC` and `Pyl` count for nothing, and neither does an undetermined tRNA.
_ALIASES = {"fmet": "Met", "ile2": "Ile"}
_BY_KEY = {acid.lower(): acid for acid in STANDARD_AMINO_ACIDS}


def standard_amino_acid(name: str) -> str | None:
    """Which of the 20 a tRNA's amino acid is, or None.

    Case-insensitive, because the spelling is tRNAscan-SE's and Bakta passes it
    through: `fMet`, `Ile2` and `SeC` in Bakta 1.12 output.
    """
    key = name.strip().lower()
    return _ALIASES.get(key) or _BY_KEY.get(key)


@dataclass(frozen=True)
class RNAs:
    """One genome's rRNA and tRNA genes, as the two criteria read them."""

    # Subunits, from `RRNA`, with at least one full-length gene.
    rrna: frozenset[str] = frozenset()
    # Subunits found only as partial genes. Never overlaps `rrna`: one
    # full-length copy settles a subunit, however many fragments sit beside it.
    partial_rrna: frozenset[str] = frozenset()
    # Which of the 20 have at least one tRNA that is not a pseudogene.
    amino_acids: frozenset[str] = frozenset()


# --- the tier --------------------------------------------------------------


@dataclass(frozen=True)
class Verdict:
    """One genome's tier, and why it is not high-quality draft."""

    tier: Tier
    # Every high-quality condition the genome misses, each with the bound it
    # misses, in the order a reader checks them: completeness, contamination,
    # rRNA, tRNA. Empty exactly when the tier is HIGH.
    short_of_high: tuple[str, ...]


def classify(completeness: float, contamination: float, rnas: RNAs) -> Verdict:
    """Apply Table 1 to one genome.

    Contamination is checked before completeness decides between medium and
    low, because both of those require "<10%": at 10% or more the genome is
    in no tier, however complete.
    """
    short: list[str] = []
    if completeness_band(completeness) is not Tier.HIGH:
        short.append(f"completeness {completeness:.2f}%, not >{HIGH_COMPLETENESS:g}%")
    if contamination_band(contamination) is not Tier.HIGH:
        short.append(f"contamination {contamination:.2f}%, not <{HIGH_CONTAMINATION:g}%")
    for subunit in RRNA:
        if subunit in rnas.partial_rrna:
            short.append(f"{subunit} partial")
        elif subunit not in rnas.rrna:
            short.append(f"no {subunit}")
    acids = len(rnas.amino_acids)
    if acids < TRNA_AMINO_ACIDS:
        short.append(f"tRNAs for {acids} of 20 amino acids, not {TRNA_AMINO_ACIDS}")

    if contamination_band(contamination) is Tier.NONE:
        tier = Tier.NONE
    elif not short:
        tier = Tier.HIGH
    else:
        # MEDIUM or LOW: contamination is under 10%, so completeness decides.
        tier = Tier.LOW if completeness_band(completeness) is Tier.LOW else Tier.MEDIUM
    return Verdict(tier, tuple(short))
