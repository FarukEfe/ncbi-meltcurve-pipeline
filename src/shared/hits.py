"""
Typed entries and tables for the BLAST result sheets written by the ncbi pipeline
(`*_selections.csv` and `*_unique.csv`). Field order mirrors the .csv column order.
"""

# MARK: Imports & Globals

# System Imports
from dataclasses import dataclass, field, fields
from typing import ClassVar, Iterator, Self

# Table definitions
LIST_SEP = ";"   # separator for list-valued cells (organisms, accessions)


# MARK: Helpers


def _split(cell: str) -> list[str]:
    """
    Split a list-valued .csv cell into its items, dropping empty ones.

    @params:
        - cell: str. The raw cell value i.e. "MH911416;MZ541952".

    @returns:
        - items: list[str]. The stripped, non-empty items of the cell.
    """
    return [item.strip() for item in cell.split(LIST_SEP) if item.strip()]


# MARK: Entries


@dataclass
class BlastHit:
    accession: str          # GenBank accession of the subject
    organism: str           # genus + species guessed from the description
    misses: int             # mismatches + gaps + unaligned ends
    mismatches: int         # substituted bases in the alignment
    gaps: int               # gap columns in the alignment
    unaligned_ends: int     # query bases left uncovered at either end
    identity_pct: float     # identities / alignment length * 100
    align_length: int       # alignment columns, gaps included
    query_start: int        # 1-based start on the query
    query_end: int          # 1-based end on the query
    evalue: float           # BLAST expect value
    bitscore: float         # BLAST bit score
    subject_start: int      # 1-based start on the subject
    subject_end: int        # 1-based end on the subject (< start on minus strand)
    description: str        # full subject definition line
    sequence: str           # aligned subject region, gaps stripped

    @classmethod
    def columns(cls) -> list[str]:
        """
        Return the .csv column names in table order.
        """
        return [f.name for f in fields(cls)]

    @classmethod
    def from_row(cls, row: dict[str, str]) -> Self:
        """
        Encode one `*_selections.csv` row into a typed entry.

        @params:
            - row: dict[str, str]. The raw row as read by csv.DictReader.

        @returns:
            - hit: BlastHit. The entry with every cell cast to its field type.
        """
        return cls(**{f.name: f.type(row[f.name]) for f in fields(cls)})

    def to_row(self) -> dict[str, str | int | float]:
        """
        Decode the entry back into a row for csv.DictWriter.
        """
        return {name: getattr(self, name) for name in self.columns()}


@dataclass
class BlastHitUnique:
    sequence: str                                        # distinct hit sequence
    length: int                                          # length of the sequence
    misses: int                                          # mismatches + gaps + unaligned ends
    mismatches: int                                      # substituted bases in the alignment
    gaps: int                                            # gap columns in the alignment
    unaligned_ends: int                                  # query bases left uncovered at either end
    hit_count: int                                       # number of hits sharing this sequence
    organisms: list[str] = field(default_factory=list)   # organisms of the sharing hits
    accessions: list[str] = field(default_factory=list)  # accessions of the sharing hits

    @classmethod
    def columns(cls) -> list[str]:
        """
        Return the .csv column names in table order.
        """
        return [f.name for f in fields(cls)]

    @classmethod
    def from_row(cls, row: dict[str, str]) -> Self:
        """
        Encode one `*_unique.csv` row into a typed entry.

        @params:
            - row: dict[str, str]. The raw row as read by csv.DictReader.

        @returns:
            - unique: BlastHitUnique. The entry with scalar cells cast and list cells split.
        """
        return cls(
            sequence=row["sequence"],
            length=int(row["length"]),
            misses=int(row["misses"]),
            mismatches=int(row["mismatches"]),
            gaps=int(row["gaps"]),
            unaligned_ends=int(row["unaligned_ends"]),
            hit_count=int(row["hit_count"]),
            organisms=_split(row["organisms"]),
            accessions=_split(row["accessions"]),
        )

    def to_row(self) -> dict[str, str | int]:
        """
        Decode the entry back into a row for csv.DictWriter, joining list cells.
        """
        row = {name: getattr(self, name) for name in self.columns()}
        row["organisms"] = LIST_SEP.join(self.organisms)
        row["accessions"] = LIST_SEP.join(self.accessions)
        return row


# MARK: Tables


@dataclass
class HitTable[E: (BlastHit, BlastHitUnique)]:
    entry_type: ClassVar[type]                      # entry class the table holds
    entries: list[E] = field(default_factory=list)  # entries in table order
    source: str | None = None                       # .csv path the table was parsed from

    def __len__(self) -> int:
        return len(self.entries)

    def __iter__(self) -> Iterator[E]:
        return iter(self.entries)

    def append(self, entry: E):
        """
        Add one entry to the end of the table.
        """
        self.entries.append(entry)


@dataclass
class BlastHitTable(HitTable[BlastHit]):
    entry_type: ClassVar[type] = BlastHit


@dataclass
class BlastHitUniqueTable(HitTable[BlastHitUnique]):
    entry_type: ClassVar[type] = BlastHitUnique
