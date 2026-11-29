

# MARK: Imports & Config


from collections import defaultdict
from dataclasses import dataclass, field
from enum import Enum

import pandas as pd
from Bio import Align
from Bio.Seq import Seq
from scipy.stats import binomtest

ERR_RATE = 0.001          # assumed per-base error rate
P_CUTOFF = 0.01           # binomial p_value threshold

# Pairwise scoring, megablast's match/mismatch with a flat gap cost (no gap opening penalty)
MATCH_SCORE = 1
MISMATCH_SCORE = -2
GAP_SCORE = -3            # just above the -2.5 at which two mismatches tie with a pair of gaps
END_GAP_SCORE = -2        # cheaper than inner gaps so a shorter hit is not spread into fake indels


# MARK: Types


class EventKind(Enum):
    SUBSTITUTION = "sub"       # one reference base read as another i.e. G -> A
    DELETION = "del"           # reference bases missing from the hit
    INSERTION = "ins"          # extra bases in the hit
    AMBIGUOUS = "amb"          # ambiguous call (N, R, Y, ...) at a reference base


@dataclass(frozen=True)
class Event:
    kind: EventKind            # type of difference to the reference
    pos: int                   # 0-based reference position
    ref: str                   # reference base(s) at the position
    alt: str                   # hit base(s) replacing them


@dataclass
class Occurrence:
    event: Event               # the difference observed
    accessions: list[str]      # accessions of the records that carry the event

    @property
    def n_encounters(self):    # get number of occurences this particular mutation has happened
        return len(self.accessions)

@dataclass
class RecordEvents:
    reference: str                         # reference string
    encounters: dict[int,list[Occurrence]] # list of occurences recorded

    align_mode: str = "global"             # hits are already the BLAST-aligned region, so align end to end

    def lookup(self, pos: int) -> tuple[str,list[Occurrence]]:
        """
        Return the reference base of the argument position, with recorded mutations.

        @params:
            - pos: int. The position at which we want to look for mutations
        
        @return:
            - ref: str. The reference base at the position.
            - mutations: list[str]. The list of mutated bases that have been observed.
        """
        # Fallback
        if pos not in self.encounters.keys():
            raise KeyError("pos: int not in the range of the reference sequence length.")

        # Get mutation positions
        return self.reference[pos], self.encounters[pos]

    def _record(self, event: Event, accession: str):
        """
        Log one event carried by a record into encounters: count the record on the occurrence of
        that event, or open a new occurrence if the event has not been seen yet.

        @params:
            - event: Event. The event found in the record.
            - accession: str. The database accession of the record carrying it.
        """
        occurrences = self.encounters.setdefault(event.pos, [])
        occurrence = next((occ for occ in occurrences if occ.event == event), None)
        if occurrence is None:
            occurrences.append(Occurrence(event, [accession]))
        # One record counts once, even if it holds several copies of the region
        elif accession not in occurrence.accessions:
            occurrence.accessions.append(accession)

    def count_mismatches_in_sequence(self, seq: str, accession: str):
        """
        Align a hit sequence to the reference and record every event it carries into encounters:
        substitutions, ambiguous calls, deletions and insertions. Positions are 0-based on the
        reference, same as lookup. Indels are shifted to their leftmost equivalent position.

        @params:
            - seq: str. The hit sequence to compare against the reference.
            - accession: str. The database accession the hit sequence belongs to.
        """
        # The default scoring makes a mismatch free, and affine gaps invent mismatches next to indels
        aligner = Align.PairwiseAligner(
            mode=self.align_mode,
            match_score=MATCH_SCORE, mismatch_score=MISMATCH_SCORE,
            open_gap_score=GAP_SCORE, extend_gap_score=GAP_SCORE,
            open_end_gap_score=END_GAP_SCORE, extend_end_gap_score=END_GAP_SCORE,
        )
        aln = aligner.align(self.reference, seq)[0]

        prev_ref_end = prev_seq_end = None
        matched_from = 0    # first reference position of the matched run before the next gap
        # Walk the gap-free blocks, where every reference base faces a hit base
        for (ref_start, ref_end), (seq_start, seq_end) in zip(*aln.aligned):
            ref_start, ref_end, seq_start, seq_end = int(ref_start), int(ref_end), int(seq_start), int(seq_end)

            # Jump since the previous block, skipped reference bases are deleted, skipped hit bases inserted.
            # Nothing before the first block, as end gaps are a shorter hit and not an event.
            # Indels only slide left over matched bases, never across another event.
            if prev_ref_end is not None:
                match (ref_start - prev_ref_end, seq_start - prev_seq_end):
                    case (0, 0):
                        pass
                    case (_, 0):
                        self._record(_deletion(self.reference, prev_ref_end, ref_start, matched_from), accession)
                    case (0, _):
                        self._record(_insertion(self.reference, prev_ref_end - 1, seq[prev_seq_end:seq_start], matched_from), accession)
                    case _:
                        # Adjacent deletion and insertion, the insertion stays right after the deleted bases
                        self._record(_deletion(self.reference, prev_ref_end, ref_start, matched_from), accession)
                        self._record(_insertion(self.reference, ref_start - 1, seq[prev_seq_end:seq_start], ref_start), accession)
            matched_from = ref_start

            # Compare the facing bases within the block
            for offset in range(ref_end - ref_start):
                pos = ref_start + offset
                ref_base, alt = self.reference[pos], seq[seq_start + offset]
                match alt:
                    case _ if alt == ref_base:
                        continue
                    case "A" | "C" | "G" | "T":
                        self._record(Event(EventKind.SUBSTITUTION, pos, ref_base, alt), accession)
                    case _:
                        # N, R, Y, ... the base caller could not decide on one base
                        self._record(Event(EventKind.AMBIGUOUS, pos, ref_base, alt), accession)
                matched_from = pos + 1

            prev_ref_end, prev_seq_end = ref_end, seq_end


# MARK: Helpers


def _deletion(reference: str, start: int, end: int, floor: int) -> Event:
    """
    Build the deletion event of reference[start:end], shifted to its leftmost equivalent position
    so one indel inside a repeat (i.e. one G of GGGG) always lands on the same position.

    @params:
        - reference: str. The reference sequence.
        - start: int. 0-based first deleted reference position.
        - end: int. 0-based position after the last deleted one.
        - floor: int. Leftmost position the deletion may start at, the start of the matched run before it.

    @return:
        - event: Event. The deletion, ref holds the deleted bases and alt one dash per base.
    """
    # Slide left while the base before the deletion equals its last base, the sequence stays the same
    while start > floor and reference[start - 1] == reference[end - 1]:
        start, end = start - 1, end - 1
    deleted = reference[start:end]
    return Event(EventKind.DELETION, start, deleted, "-" * len(deleted))


def _insertion(reference: str, after: int, inserted: str, floor: int) -> Event:
    """
    Build the insertion event of the hit bases inserted after a reference position, shifted to its
    leftmost equivalent position so one indel inside a repeat always lands on the same position.

    @params:
        - reference: str. The reference sequence.
        - after: int. 0-based reference position the bases are inserted after.
        - inserted: str. The inserted hit bases.
        - floor: int. Leftmost reference base the insertion may slide over, the start of the matched run before it.

    @return:
        - event: Event. The insertion at the position it follows, ref holds one dash per base.
    """
    # Slide left while the base before the insertion equals its last base, rotating the inserted bases
    while after >= max(floor, 1) and reference[after] == inserted[-1]:
        inserted = inserted[-1] + inserted[:-1]
        after -= 1
    return Event(EventKind.INSERTION, after, "-" * len(inserted), inserted)


# MARK: Scoring
                

def binomial_p(k: int, n: int, alt: str) -> float:
    """
    P(seeing >= k occurrences out of n covering sequences by random error alone).
    """
    return binomtest(k, n, ERR_RATE / 3, alternative="greater").pvalue


# MARK: Pipeline


def run_pipeline(ref: str, hits: pd.DataFrame,
                 id_col: str = "id", seq_col: str = "sequence",
                 source_col: str = "taxid") -> pd.DataFrame:
    """
    
    """
    raise NotImplementedError


if __name__ == "__main__":
    import sys
    from Bio import SeqIO
    # to be continued.