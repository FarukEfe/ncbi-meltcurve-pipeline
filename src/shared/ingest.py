"""
Ingestor that parses the ncbi pipeline's result sheets into typed tables and exports
tables back into the same .csv layout.
"""

# MARK: Imports & Globals

# System Imports
import csv, os

# Local Imports
from .hits import BlastHitTable, BlastHitUniqueTable, HitTable

# File naming used by the ncbi pipeline i.e. raw_1_selections.csv, raw_1_unique.csv
HITS_SUFFIX = "_selections.csv"
UNIQUE_SUFFIX = "_unique.csv"


# MARK: Ingestor


class HitIngestor:
    """
    Parse BLAST result sheets into tables of typed entries, and export tables to .csv.
    """

    def parse[T: HitTable](self, path: str, table_type: type[T]) -> T:
        """
        Parse one result sheet into a table of the given type.

        @params:
            - path: str. The .csv file to read.
            - table_type: type[HitTable]. BlastHitTable or BlastHitUniqueTable.

        @returns:
            - table: HitTable. The table with one encoded entry per row.
        """
        entry_type = table_type.entry_type
        table = table_type(source=path)

        with open(path, newline="", encoding="utf-8-sig") as file:
            reader = csv.DictReader(file)
            # Sheets with no hits are written empty, without a header
            if reader.fieldnames is None:
                return table

            # Return an error if the sheet is missing columns of the entry type
            missing = set(entry_type.columns()) - set(reader.fieldnames)
            if missing:
                raise ValueError(f"{path} is missing columns: {', '.join(sorted(missing))}")

            # Encode each row into an entry
            for row_number, row in enumerate(reader, start=1):
                try:
                    table.append(entry_type.from_row(row))
                except ValueError as error:
                    raise ValueError(f"{path} row {row_number}: {error}") from error

        return table

    def parse_hits(self, path: str) -> BlastHitTable:
        """
        Parse a `*_selections.csv` sheet into a BlastHitTable.
        """
        return self.parse(path, BlastHitTable)

    def parse_unique(self, path: str) -> BlastHitUniqueTable:
        """
        Parse a `*_unique.csv` sheet into a BlastHitUniqueTable.
        """
        return self.parse(path, BlastHitUniqueTable)

    def parse_results(self, results_dir: str) -> dict[str, tuple[BlastHitTable, BlastHitUniqueTable]]:
        """
        Parse every row folder of a batch run i.e. results/jacky/row_0001, row_0002, ...

        @params:
            - results_dir: str. The --output-dir of a batch run.

        @returns:
            - tables: dict[str, tuple[BlastHitTable, BlastHitUniqueTable]]. The hits and unique
              tables for each row folder, keyed by folder name, in folder order.
        """
        tables = {}
        for name in sorted(os.listdir(results_dir)):
            row_dir = os.path.join(results_dir, name)
            if not os.path.isdir(row_dir):
                continue

            # Find the sheets of this row folder by their suffix
            files = os.listdir(row_dir)
            hits = [f for f in files if f.endswith(HITS_SUFFIX)]
            unique = [f for f in files if f.endswith(UNIQUE_SUFFIX)]
            if len(hits) != 1 or len(unique) != 1:
                raise ValueError(f"{row_dir} should hold exactly one {HITS_SUFFIX} and one {UNIQUE_SUFFIX}")

            tables[name] = (
                self.parse_hits(os.path.join(row_dir, hits[0])),
                self.parse_unique(os.path.join(row_dir, unique[0])),
            )
        return tables

    def export(self, table: HitTable, path: str):
        """
        Save the current entries of a table into a .csv sheet in the pipeline's layout.

        @params:
            - table: HitTable. The table to save.
            - path: str. The .csv file to write, parent folders are created if missing.
        """
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        with open(path, "w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, fieldnames=table.entry_type.columns())
            writer.writeheader()
            writer.writerows(entry.to_row() for entry in table)
