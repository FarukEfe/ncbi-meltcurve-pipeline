"""
Pipeline that loads the reference dataset and the BLAST results of each row, records and tests
every event against its reference, then writes the corrected hit tables.
"""

# MARK: Imports & Globals

# System Imports
import csv, os

# Local Imports
from artifacts.record import RecordEvents, EventKind, apply_events
from shared.hits import BlastHitUnique, BlastHitTable, BlastHitUniqueTable
from shared.ingest import HitIngestor


# MARK: Loading


def load_references(dataset_path: str) -> list[str]:
    """
    Read the reference sequences of the dataset the BLAST batch was run on.

    @params:
        - dataset_path: str. The batch .csv i.e. data/jacky_dataset.csv, with a sequence column.

    @return:
        - references: list[str]. One reference per row, in row order, so references[i] belongs
          to the results folder row_{i + 1:04d}.
    """
    with open(dataset_path, newline="", encoding="utf-8-sig") as file:
        reader = csv.DictReader(file)
        # Return an error if the sequence column is missing
        if reader.fieldnames is None or "sequence" not in reader.fieldnames:
            raise ValueError(f"{dataset_path} must include a 'sequence' column")
        return [(row["sequence"] or "").strip() for row in reader]


# MARK: Correction


def correct_hits(record: RecordEvents, hits: BlastHitTable) -> BlastHitTable:
    """
    Rebuild every hit from the reference plus only its significant events, so the insignificant
    ones read as the reference again. The hits are updated in place.

    @params:
        - record: RecordEvents. The tested events of the row, after count_mismatches_in_table.
        - hits: BlastHitTable. The hits of the row.

    @return:
        - hits: BlastHitTable. The same table, its entries corrected.
    """
    for hit in hits:
        # Gather the significant events this record carries, ambiguous calls are not a base to write in.
        # An accession with several hits gets the events of all of them.
        events = [
            occurrence.event
            for occurrences in record.encounters.values()
            for occurrence in occurrences
            if occurrence.significant
            and occurrence.event.kind is not EventKind.AMBIGUOUS
            and hit.accession in occurrence.accessions
        ]

        # Rebuild over the full reference, which also fills the primer bases short hits were missing
        hit.sequence = apply_events(record.reference, events)

        # Recount the columns that describe the sequence, evalue, bitscore and subject span stay as BLAST's
        inserted = sum(len(e.alt) for e in events if e.kind is EventKind.INSERTION)
        hit.mismatches = sum(e.kind is EventKind.SUBSTITUTION for e in events)
        hit.gaps = sum(len(e.ref) for e in events if e.kind in (EventKind.DELETION, EventKind.INSERTION))
        hit.unaligned_ends = 0
        hit.misses = hit.mismatches + hit.gaps
        hit.align_length = len(record.reference) + inserted
        hit.identity_pct = round(100 * (hit.align_length - hit.misses) / hit.align_length, 2)
        hit.query_start, hit.query_end = 1, len(record.reference)

    return hits


def collapse_unique(hits: BlastHitTable) -> BlastHitUniqueTable:
    """
    Group identical corrected sequences into unique entries, as the ncbi pipeline does.

    @params:
        - hits: BlastHitTable. The corrected hits of the row.

    @return:
        - unique: BlastHitUniqueTable. One entry per distinct sequence with its hit count,
          organisms and accessions, fewest misses first, then most hits.
    """
    # Identical sequences give identical melting curves, so collapse them
    entries: dict[str, BlastHitUnique] = {}
    for hit in sorted(hits, key=lambda h: (h.misses, -h.bitscore)):
        entry = entries.setdefault(hit.sequence, BlastHitUnique(
            sequence=hit.sequence,
            length=len(hit.sequence),
            misses=hit.misses,
            mismatches=hit.mismatches,
            gaps=hit.gaps,
            unaligned_ends=hit.unaligned_ends,
            hit_count=0,
        ))
        entry.hit_count += 1
        if hit.organism not in entry.organisms:
            entry.organisms.append(hit.organism)
        entry.accessions.append(hit.accession)

    unique = BlastHitUniqueTable()
    for entry in sorted(entries.values(), key=lambda u: (u.misses, -u.hit_count)):
        entry.organisms.sort()
        unique.append(entry)
    return unique


# MARK: Pipeline


def run_pipeline(dataset_path: str, results_dir: str, output_dir: str):
    """
    Record, test and correct the events of every row of a BLAST batch, and save the corrected tables.

    @params:
        - dataset_path: str. The batch .csv the search was run on i.e. data/jacky_dataset.csv.
        - results_dir: str. The --output-dir of the batch run i.e. results/jacky.
        - output_dir: str. The folder to write the corrected tables in, mirroring the row folders
          and file names of results_dir so HitIngestor.parse_results can read it back.
    """
    ingestor = HitIngestor()
    references = load_references(dataset_path)
    tables = ingestor.parse_results(results_dir)

    for reference, (row_name, (hits, original_unique)) in zip(references, tables.items()):
        # Record every event of the row and test it against random error
        record = RecordEvents(reference, {})
        record.count_mismatches_in_table(hits)

        # Keep only the significant events, then group the corrected hits
        hits = correct_hits(record, hits)
        unique = collapse_unique(hits)

        # Save both under the original names, the original sheets stay as they are
        row_dir = os.path.join(output_dir, row_name)
        ingestor.export(hits, os.path.join(row_dir, os.path.basename(hits.source)))
        ingestor.export(unique, os.path.join(row_dir, os.path.basename(original_unique.source)))


# MARK: Main


# PYTHONPATH=src uv run python -m artifacts.run data/jacky_dataset.csv results/ncbi results/shared
if __name__ == "__main__":
    import sys
    run_pipeline(*sys.argv[1:4])
