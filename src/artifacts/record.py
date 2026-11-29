

# MARK: Imports & Config


from collections import defaultdict
from dataclasses import dataclass, field
from enum import Enum

from Bio import Align
from Bio.Seq import Seq
from scipy.stats import binomtest, false_discovery_control

from shared.hits import BlastHitTable

ERR_RATE = 0.001 / 3      # assumed per-base error rate
INDEL_RATE = 0.001        # assumed insertion-deletion error rate
AMBIGUOUS_RATE = 0.001    # assumed ambiguous error rate
P_CUTOFF = 0.01           # binomial p_value threshold

# Pairwise scoring, megablast's match/mismatch with a flat gap cost (no gap opening penalty)
MATCH_SCORE = 1
MISMATCH_SCORE = -2
GAP_SCORE = -3            # just above the -2.5 at which two mismatches tie with a pair of gaps
END_GAP_SCORE = -2        # cheaper than inner gaps so a shorter hit is not spread into fake indels

# Primers the amplicon was made with, their bases come from the primer and not the organism
FORWARD_PRIMER = "TCCGTAGGTGAACCTGCGG"    # ITS1, read as is at the start of the reference
REVERSE_PRIMER = "GCTGCGTTCTTCATCGATGC"   # ITS2, read reverse-complemented at the end of the reference


# MARK: Types


class EventKind(Enum):
    SUBSTITUTION = "sub"       # one reference base read as another i.e. G -> A
    DELETION = "del"           # reference bases missing from the hit
    INSERTION = "ins"          # extra bases in the hit
    AMBIGUOUS = "amb"          # ambiguous call (N, R, Y, ...) at a reference base


def rate_select(kind: EventKind):
    match kind:
        case EventKind.SUBSTITUTION:
            return ERR_RATE
        case EventKind.DELETION:
            return INDEL_RATE
        case EventKind.INSERTION:
            return INDEL_RATE
        case EventKind.AMBIGUOUS:
            return AMBIGUOUS_RATE
        case _:
            return ERR_RATE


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

    n: int | None = None       # records covering the event's position
    p: float | None = None     # binomial p-value against random error
    q: float | None = None     # Benjamini-Hochberg adjusted p-value
    tested: bool = False       # False for events skipped, i.e. inside a primer site
    significant: bool = False  # q under P_CUTOFF, seen too often to be random error

    @property
    def n_encounters(self):    # get number of occurences this particular mutation has happened
        return len(self.accessions)


# MARK: Record Events

@dataclass
class RecordEvents:
    reference: str                         # reference string
    encounters: dict[int,list[Occurrence]] # list of occurences recorded

    align_mode: str = "global"             # hits are already the BLAST-aligned region, so align end to end
    spans: dict[str, tuple[int, int]] = field(default_factory=dict)  # reference span [start, end) each record covers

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

        # Note the reference span the record covers, from its first to last aligned base, for coverage.
        # A record with several hits covers the union of them.
        if len(aln.aligned[0]):
            start, end = int(aln.aligned[0][0][0]), int(aln.aligned[0][-1][1])
            prev_start, prev_end = self.spans.get(accession, (start, end))
            self.spans[accession] = (min(start, prev_start), max(end, prev_end))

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

    def coverage_table(self) -> list[int]:
        """
        Count, for every reference position, how many records cover it.

        @return:
            - coverage: list[int]. coverage[pos] is the number of distinct records whose aligned
              reference span includes the 0-based position pos.
        """
        coverage = [0] * len(self.reference)
        for start, end in self.spans.values():
            for pos in range(start, end):
                coverage[pos] += 1
        return coverage

    def n_covering(self, occurrence: Occurrence, coverage: list[int]) -> int:
        """
        Return the number of records that could have shown the event, the coverage at its position.

        @params:
            - occurrence: Occurrence. The recorded event to look up.
            - coverage: list[int]. The table built by coverage_table.

        @return:
            - n: int. The number of distinct records covering the event's position.
        """
        pos = occurrence.event.pos
        # An insertion sits after its position, so read the base it is inserted in front of
        if occurrence.event.kind is EventKind.INSERTION:
            pos += 1
        return coverage[pos]

    def count_mismatches_in_table(self, table: BlastHitTable):
        """
        Record the events of every hit in a BLAST hits table, then compute for each recorded event
        how many records carry it (k), how many could have shown it (n), and its binomial p-value.

        @params:
            - table: BlastHitTable. The hits of one search, from the normal (not unique) sheet.
        """
        for hit in table:
            self.count_mismatches_in_sequence(hit.sequence, hit.accession)

        coverage = self.coverage_table()
        template_start, template_end = _template_bounds(self.reference)

        # Test every event outside the primer sites against random error
        tested = []
        for occurrences in self.encounters.values():
            for occurrence in occurrences:
                # Skip events touching a primer site, the primer and not the organism wrote those bases
                start, end = _footprint(occurrence.event)
                if start < template_start or end > template_end:
                    continue

                k = occurrence.n_encounters
                n = self.n_covering(occurrence, coverage)
                pv = rate_select(occurrence.event.kind)
                p = binomial_p(k, n, pv)
                tested.append((occurrence, k, n, p))

        # Adjust the p-values together (Benjamini-Hochberg), as testing many events lets some pass by chance
        q_values = false_discovery_control([p for *_, p in tested], method="bh") if tested else []
        for (occurrence, k, n, p), q in zip(tested, q_values):
            # Store the results on the occurrence, k is already its n_encounters
            occurrence.n = n
            occurrence.p = p
            occurrence.q = float(q)
            occurrence.tested = True

            # Cut on the adjusted q, the raw p would let chance passes through
            occurrence.significant = occurrence.q < P_CUTOFF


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


def apply_events(reference: str, events: list[Event]) -> str:
    """
    Rebuild a sequence by applying events onto the full reference, every other base reads as the reference.

    @params:
        - reference: str. The reference sequence.
        - events: list[Event]. The events of one record, positioned on the reference.

    @return:
        - sequence: str. The reference carrying the events.
    """
    pieces, cursor = [], 0
    # A substitution or deletion goes before an insertion at the same position, the insertion follows its base
    for event in sorted(events, key=lambda e: (e.pos, e.kind is EventKind.INSERTION)):
        match event.kind:
            case EventKind.INSERTION:
                pieces += [reference[cursor:event.pos + 1], event.alt]
                cursor = event.pos + 1
            case EventKind.DELETION:
                pieces.append(reference[cursor:event.pos])
                cursor = event.pos + len(event.ref)
            case _:
                pieces += [reference[cursor:event.pos], event.alt]
                cursor = event.pos + 1
    pieces.append(reference[cursor:])
    return "".join(pieces)


def _template_bounds(reference: str) -> tuple[int, int]:
    """
    Find the stretch of the reference between the primer sites, the bases read from the organism.

    @params:
        - reference: str. The reference sequence.

    @return:
        - start: int. 0-based first position after the forward primer, 0 if the reference does not start with it.
        - end: int. 0-based position where the reverse primer site begins, the reference length if it does not end with it.
    """
    reverse_site = str(Seq(REVERSE_PRIMER).reverse_complement())
    start = len(FORWARD_PRIMER) if reference.startswith(FORWARD_PRIMER) else 0
    end = len(reference) - len(reverse_site) if reference.endswith(reverse_site) else len(reference)
    return start, end


def _footprint(event: Event) -> tuple[int, int]:
    """
    Return the reference positions [start, end) an event touches.

    @params:
        - event: Event. The event to place on the reference.

    @return:
        - start: int. 0-based first touched position.
        - end: int. 0-based position after the last touched one.
    """
    match event.kind:
        case EventKind.DELETION:
            # Every deleted base
            return event.pos, event.pos + len(event.ref)
        case EventKind.INSERTION:
            # The two bases the insertion sits between
            return event.pos, event.pos + 2
        case _:
            # The one base read differently
            return event.pos, event.pos + 1


# MARK: Scoring
                

def binomial_p(k: int, n: int, pv: float, alt: str = "greater") -> float:
    """
    P(seeing >= k occurrences out of n covering sequences by random error alone).
    """
    return binomtest(k, n, pv, alt).pvalue
