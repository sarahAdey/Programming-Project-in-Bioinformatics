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
    if pd.isna(ec_value) or str(ec_value).strip()== "":
        return True
    ec_list = [e.strip() for e in str(ec_value).split(";") if e.strip()]
    top_classes = {e.split(".")[0] for e in ec_list}
    return len(top_classes) == 1

def load_and_clean_data(file_paths):
    """Load raw TSV files, assign class labels and remove duplicates, multi-EC and invalid sequences."""
    if len(file_paths)<2:
        raise ValueError("Provide at least two TSV files representing different protein classes.")

    tables = []
    for file_str in file_paths:
        file = Path(file_str)
        if not file.exists():
            raise FileNotFoundError(f"Input file not found: '{file}'")

        try:
            df = pd.read_csv(file, sep="\t")
        except pd.errors.EmptyDataError:
            raise ValueError(f"Could not parse '{file.name}'. Ensure it is a valid TSV file.")

        if "Sequence" not in df.columns:
            raise ValueError(f"File '{file.name}' is missing the required 'Sequence' column.")

        if "Entry" not in df.columns:
            df["Entry"] = [f"{file.stem}_{i}" for i in range(len(df))]

        df["target_class"] = file.stem
        tables.append(df)

    combined_df = pd.concat(tables, ignore_index=True)

# Remove missing and duplicates sequences
    combined_df["Sequence"] = combined_df["Sequence"].astype(str).str.upper().str.strip()
    combined_df = combined_df.drop_duplicates(subset=["Sequence"])

# Remove ambiguous multi_class EC proteins
    if "EC number" in combined_df.columns:
        combined_df = combined_df[combined_df["EC number"].apply(has_single_top_ec)]

# Keep only sequences composed of the 20 standard amino acids
        valid_letters = set("ACDEFGHIKLMNPQRSTVWY")
        combined_df = combined_df[
        combined_df["Sequence"].apply(lambda seq: len(seq) > 0 and set(seq).issubset(valid_letters))
]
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

