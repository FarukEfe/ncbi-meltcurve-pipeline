import argparse, csv, os
from ncbi.run import blast_run


# MARK: Parser


def build_parser_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "sequence", nargs="?",
        help="Nucleotide sequence to search (omit when using --csv)",
    )
    parser.add_argument(
        "--csv",
        help="CSV file with sequence and organisms columns for batch processing",
    )
    parser.add_argument(
        "--organisms", nargs="*", default=None,
        help="Optional organism names to include in a single-sequence search",
    )
    parser.add_argument(
        "--output-dir", required=True,
        help="Directory to write the output in",
    )
    parser.add_argument(
        "--hitlist-size", type=int, default=5000,
        help="Max subject sequences NCBI returns per search (web BLAST caps at 5000)",
    )
    return parser, parser.parse_args()


# MARK: Main


# uv run python main.py ACGT --organisms "Homo sapiens" "Mus musculus" --output-dir results
def main():
    # Build parser and arguments
    parser, args = build_parser_args()

    # Either sequence or .csv (for batch process) should be in the namespace
    if (args.sequence is None) == (args.csv is None):
        parser.error("provide either a sequence or --csv, but not both")

    # Run NCBI blastn for a single sequence query
    if args.csv is None:
        blast_run(args.sequence, args.output_dir, "raw", args.organisms or [], args.hitlist_size)
        return

    # Ignore item-wise field in the case of batch processing
    if args.organisms is not None:
        parser.error("--csv (batch) use doesn't require --organisms field. Should be provided in the batch file.")

    # Batch processing on a .csv file
    with open(args.csv, newline="", encoding="utf-8-sig") as csv_file:
        # Read the .csv file
        reader = csv.DictReader(csv_file)
        # Return a parser error if the required columns are mimssing
        required_columns = {"sequence", "organisms"}
        if reader.fieldnames is None or not required_columns.issubset(reader.fieldnames):
            parser.error("CSV must include 'sequence' and 'organisms' columns")

        # Iterate through each row, ensure it is not an empty sequence
        for row_number, row in enumerate(reader, start=1):
            sequence = (row["sequence"] or "").strip()
            if not sequence:
                parser.error(f"CSV row {row_number} has an empty sequence")

            organisms = [
                organism.strip()
                for organism in (row["organisms"] or "").split(";")
                if organism.strip()
            ]
            # Run blast job and save contents for each row
            row_output_dir = os.path.join(args.output_dir, f"row_{row_number:04d}")
            blast_run(sequence, row_output_dir, f"raw_{row_number}", organisms, args.hitlist_size)


if __name__ == "__main__":
    main()
