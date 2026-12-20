"""Source-specific syntax for mutation annotations in rCRS coordinates."""

import re
from dataclasses import dataclass
from enum import Enum


class MutationKind(str, Enum):
    SUBSTITUTION = "substitution"
    RCRS_RETURN = "rcrs_return"
    AMBIGUOUS = "ambiguous"
    INSERTION = "insertion"
    DELETION = "deletion"
    COMPLEX = "complex"
    PREFIXED = "prefixed"
    UNKNOWN = "unknown"


@dataclass(frozen=True, slots=True)
class Mutation:
    """A source token. Alleles describe syntax and may require resolution."""

    raw: str
    kind: MutationKind
    position: int | None
    ref: str | None = None
    alt: str | None = None
    insertion_index: int | None = None
    annotation: str | None = None


IUPAC = {symbol: frozenset(bases) for symbol, bases in zip(
    "ACGTRYSWKMBDHVN",
    ("A", "C", "G", "T", "AG", "CT", "CG", "AT", "GT", "AC", "CGT", "AGT", "ACT", "ACG", "ACGT"),
)}

_YFULL = re.compile(r"(!?)([ACGT]+)([1-9][0-9]*)([ACGT]+|d)(!*)")
_MITOLEAF_SITE = re.compile(r"([1-9][0-9]*)([ACGTRYSWKMBDHVN-])")
_MITOLEAF_RETURN = re.compile(r"([ACGT])([1-9][0-9]*)")
_MITOLEAF_INSERT = re.compile(r"([1-9][0-9]*)\.([1-9][0-9]*)([ACGTacgt])")
_MITOLEAF_LOWER = re.compile(r"([1-9][0-9]*)([acgt])")
_YFULL_NO_ORIGIN = re.compile(r"([1-9][0-9]*)([ACGT])(!+)")


def parse_yfull(raw: str) -> Mutation:
    """Parse YFull syntax and retain unresolved prefix and suffix marks."""
    match = _YFULL.fullmatch(raw.strip())
    if match is None:
        unresolved = _YFULL_NO_ORIGIN.fullmatch(raw.strip())
        if unresolved is None:
            return Mutation(raw, MutationKind.UNKNOWN, None)
        position, alt, suffix = unresolved.groups()
        return Mutation(raw, MutationKind.UNKNOWN, int(position), alt=alt, annotation=suffix)
    prefix, ref, position, alt, suffix = match.groups()
    if prefix:
        kind = MutationKind.PREFIXED
    elif alt == "d":
        kind = MutationKind.DELETION
    elif len(ref) == len(alt) == 1:
        kind = MutationKind.SUBSTITUTION
    else:
        kind = MutationKind.COMPLEX
    return Mutation(raw, kind, int(position), ref, alt, annotation=prefix + suffix or None)


def parse_mitoleaf(raw: str) -> Mutation:
    """Parse mitoLEAF targets, including explicit returns to the rCRS allele."""
    token = raw.strip()
    if match := _MITOLEAF_SITE.fullmatch(token):
        position, alt = match.groups()
        if alt == "-":
            kind = MutationKind.DELETION
        elif len(IUPAC[alt]) == 1:
            kind = MutationKind.SUBSTITUTION
        else:
            kind = MutationKind.AMBIGUOUS
        return Mutation(raw, kind, int(position), alt=alt)
    if match := _MITOLEAF_RETURN.fullmatch(token):
        alt, position = match.groups()
        return Mutation(raw, MutationKind.RCRS_RETURN, int(position), alt=alt)
    if match := _MITOLEAF_INSERT.fullmatch(token):
        position, index, alt = match.groups()
        return Mutation(raw, MutationKind.INSERTION, int(position), alt=alt, insertion_index=int(index))
    if match := _MITOLEAF_LOWER.fullmatch(token):
        position, alt = match.groups()
        return Mutation(raw, MutationKind.UNKNOWN, int(position), alt=alt)
    return Mutation(raw, MutationKind.UNKNOWN, None)
