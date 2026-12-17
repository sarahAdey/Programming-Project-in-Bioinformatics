import argparse
from pathlib import Path
import pandas as pd
import sys
def parse_arguments():
    """Parse command-line arguments for input raw TSV files and output file path."""
    parser = argparse.ArgumentParser(description="Clean and merge UniProt protein TSV files")
    parser.add_argument("--input_files", nargs="+", required=True,
                        type=str, help="Path to two or more raw TSV files (one per protein class)")
    parser.add_argument("--output_file", type=str, default= "data/clean_protein.tsv",
                        help="Path where the combined clean TSV file will be saved")


    return parser.parse_args()

def has_single_top_ec(ec_value):
    """Check that a protein belongs to only one unambiguous top-level EC class."""
    if pd.isna(ec_value) or str(ec_value).strip() == "":
        return False
    ec_list = [e.strip() for e in str(ec_value).split(";") if e.strip()]
    top_classes = {e.split(".")[0] for e in ec_list}
    return len(top_classes) == 1

def load_and_clean_data(file_paths):
    """Load, merge and clean raw protein datasets

    Args:
        file_paths: List of paths to the raw TSV files

    Returns:
        A DataFrame containing cleaned protein sequences
        and their assigned enzyme class labels
    """
    if len(file_paths)<2:
        raise ValueError("Provide at least two TSV files representing different protein classes.")

    # Map enzyme class names to top-level EC numbers
    class_to_ec = {
        "oxidoreductases": "1",
        "transferases": "2",
        "hydrolases": "3",
        "lyases": "4"
    }

    tables = []
    for file_str in file_paths:
        file = Path(file_str)
        if not file.exists():
            raise FileNotFoundError(f"Input file not found: '{file}'")

        if file.stem not in class_to_ec:
            raise ValueError(f"Unknown enzyme class: '{file.stem}'")
        try:
            df = pd.read_csv(file, sep="\t")
        except pd.errors.EmptyDataError:
            raise ValueError(f"Could not parse '{file.name}'. Ensure it is a valid TSV file.")

        if "Sequence" not in df.columns:
            raise ValueError(f"File '{file.name}' is missing the required 'Sequence' column.")

        if "EC number" not in df.columns:
            raise ValueError(f"File '{file.name}' is missing the required 'EC number' column.")

        if "Entry" not in df.columns:
            df["Entry"] = [f"{file.stem}_{i}" for i in range(len(df))]

        # Keep only proteins belonging to the expected EC class
        expected_ec = class_to_ec[file.stem]

        df = df[df["EC number"].apply(has_single_top_ec)]
        df = df[
            df["EC number"].astype(str).str.strip().str.split(".").str[0] == expected_ec
            ]

        df["target_class"] = file.stem
        tables.append(df)

    combined_df = pd.concat(tables, ignore_index=True)

    # Remove missing and duplicates sequences
    combined_df = combined_df.dropna(subset=["Sequence"])
    combined_df["Sequence"] = combined_df["Sequence"].astype(str).str.upper().str.strip()
    combined_df = combined_df.drop_duplicates(subset=["Sequence"])
    combined_df = combined_df.drop_duplicates(subset=["Entry"])


    # Keep only sequences composed of the 20 standard amino acids
    valid_letters = set("ACDEFGHIKLMNPQRSTVWY")
    combined_df = combined_df[
        combined_df["Sequence"].apply(
            lambda seq: len(seq) > 0 and set(seq).issubset(valid_letters)
        )
    ]

    # Ensure at least two enzyme classes remain after cleaning
    if combined_df["target_class"].nunique() < 2:
        raise ValueError("At least two enzyme classes must remain after cleaning.")

    return combined_df

def save_data(df, output_path):
    """Save the cleaned DataFrame to a UTF-8 tab-separated file."""
    out_file = Path(output_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_file, sep="\t", index=False, encoding="utf-8")
    print(f"saved {len(df)} clean proteins across {df['target_class'].nunique()} classes to '{out_file}'.")

def main():
    """Run the complete data preparation pipeline with user-friendly error handling."""
    try:
        args = parse_arguments()
        clean_df = load_and_clean_data(args.input_files)
        save_data(clean_df, args.output_file)
    except Exception as error:
        print(f"Error: {error}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()

