"""Shared protein-sequence alignment for renumbering and modeling."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass


@dataclass(frozen=True)
class SequenceAlignment:
    """Placement of each observed residue at a zero-based reference index."""

    positions: tuple[int, ...]
    score: int
    ambiguous: bool
    substitutions: tuple[tuple[int, int, str, str], ...]
    internal_gaps: tuple[tuple[int, int], ...]
    tie_breaker: str | None = None

    @property
    def start(self) -> int:
        return self.positions[0]

    @property
    def end(self) -> int:
        """Exclusive end of the aligned reference interval."""
        return self.positions[-1] + 1


def align_observed_to_reference(
    observed: str,
    reference: str,
    *,
    match_score: int = 2,
    mismatch_score: int = -3,
    gap_open_score: int = -5,
    gap_extend_score: int = -1,
    residue_ids: Sequence[tuple[int | str, str]] | None = None,
    peptide_continuity: Sequence[bool | None] | None = None,
) -> SequenceAlignment | None:
    """Affine semi-global alignment of an observed chain to its reference.

    Every observed residue is consumed. Reference overhangs are free and
    skipped internal reference residues represent missing structural density.
    Sequence score is always primary. Equal-scoring placements first avoid
    inserting missing residues into observed peptide bonds, then avoid splitting
    consecutive author numbering. Remaining ties use the historical leftmost rule.
    """
    observed = observed.upper()
    reference = reference.upper()
    q_len, r_len = len(observed), len(reference)
    if residue_ids is not None and len(residue_ids) != q_len:
        raise ValueError("residue identity evidence must match observed sequence length")
    if peptide_continuity is not None and len(peptide_continuity) != max(0, q_len - 1):
        raise ValueError("peptide continuity evidence must match observed boundaries")
    if not observed or q_len > r_len:
        return None

    penalties = [0] * q_len
    for boundary in range(q_len - 1):
        if peptide_continuity is not None and peptide_continuity[boundary] is True:
            penalties[boundary] += q_len + 1
        if residue_ids is not None:
            left, right = residue_ids[boundary], residue_ids[boundary + 1]
            try:
                first, second = int(left[0]), int(right[0])
            except ValueError:
                continue
            if second == first + 1 or (second == first and left[1].strip() != right[1].strip()):
                penalties[boundary] += 1
    # A contiguous exact hit attains the per-residue upper bound. Only
    # other exact hits (including overlapping ones) can tie under these
    # strict inequalities. None can incur a boundary penalty.
    if ("X" not in observed and match_score > max(0, mismatch_score)
            and gap_open_score < 0 and gap_extend_score <= 0):
        start = reference.find(observed)
        if start >= 0:
            return SequenceAlignment(
                positions=tuple(range(start, start + q_len)),
                score=q_len * match_score,
                ambiguous=reference.find(observed, start + 1) >= 0,
                substitutions=(),
                internal_gaps=(),
            )

    baseline = None
    if any(penalties):
        baseline = align_observed_to_reference(observed, reference,
            match_score=match_score, mismatch_score=mismatch_score,
            gap_open_score=gap_open_score, gap_extend_score=gap_extend_score)
        if baseline is None or not baseline.ambiguous:
            return baseline
    # The complete secondary penalty is less than scale, and any one observed
    # peptide split costs more than all author-numbering hints combined. Integer
    # encoding therefore implements exact lexicographic ranking, not a change
    # to biological sequence scores or an approximate floating-point epsilon.
    scale = (q_len + 1) ** 2 if baseline is not None else 1
    # Offset k places observed[i] at reference[i+k]. It can only increase,
    # and every remaining observed residue needs a reference position.
    # Thus 0..r_len-q_len covers every feasible path, even with custom scores.
    width = r_len - q_len + 1
    scores = [0] * width  # free reference prefix
    multiple = [False] * width
    trace: list[bytearray] = []
    extend = gap_extend_score * scale
    for i, q in enumerate(observed):
        # Fold the preceding row's gaps into the current match. Before
        # overwriting scores[k], save its contribution to the next gap.
        back = bytearray(width)
        trace.append(back)
        opening = gap_open_score * scale - penalties[i - 1] if i else 0
        gap = 0
        gap_multiple = False
        for k in range(width):
            previous, tied = scores[k], multiple[k]
            best = previous
            if i and k:
                # Bit 0: match came from a gap. Prefer match on equality.
                if gap > previous:
                    best = gap
                    multiple[k] = gap_multiple
                    back[k] |= 1
                elif gap == previous:
                    multiple[k] = True
            r = reference[i + k]
            sub = (0 if q == "X" or r == "X" else
                   match_score if q == r else mismatch_score)
            scores[k] = best + sub * scale
            if i and k + 1 < width:
                opened = previous + opening
                extended = gap + extend
                # Bit 1: gap extended. At offset zero only opening is legal.
                if k and extended > opened:
                    gap = extended
                    back[k + 1] = 2
                else:
                    gap = opened
                    gap_multiple = tied or (k > 0 and extended == opened)

    best_score = max(scores)
    k = scores.index(best_score)  # earliest end, free reference suffix
    ambiguous = multiple[k] or scores.count(best_score) > 1
    positions = [0] * q_len
    for i in reversed(range(q_len)):
        positions[i] = i + k
        back = trace[i]
        if back[k] & 1:
            while back[k] & 2:
                k -= 1
            k -= 1

    substitutions = tuple(
        (i, pos, observed[i], reference[pos])
        for i, pos in enumerate(positions)
        if observed[i] != "X" and reference[pos] != "X"
        and observed[i] != reference[pos]
    )
    internal_gaps = tuple(
        (left + 1, right)
        for left, right in zip(positions, positions[1:])
        if right > left + 1
    )
    return SequenceAlignment(
        positions=tuple(positions),
        score=-(-best_score // scale),
        ambiguous=ambiguous,
        substitutions=substitutions,
        internal_gaps=internal_gaps,
        tie_breaker=("observed-peptide/numbering" if baseline is not None
            and (tuple(positions) != baseline.positions or not ambiguous) else None),
    )


def format_alignment_diagnostic(chain: str, result: SequenceAlignment) -> str:
    """Return a compact summary using one-based reference coordinates."""
    gaps = ", ".join(
        f"{start + 1}-{end}" for start, end in result.internal_gaps
    ) or "none"
    suffix = ", ambiguous-best" if result.ambiguous else ""
    if result.tie_breaker:
        suffix += f", tie-break={result.tie_breaker}"
    return (
        f"chain {chain}: reference {result.start + 1}-{result.end}, "
        f"score {result.score}, substitutions {len(result.substitutions)}, "
        f"internal gaps {gaps}{suffix}"
    )
