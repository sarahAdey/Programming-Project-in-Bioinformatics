import argparse
import sys
from pathlib import Path

import pandas as pd
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
accuracy_score,
classification_report,
confusion_matrix
)

def parse_arguments():
    """Parse command-line arguments for protein classification."""
    parser = argparse.ArgumentParser(
        description="Classify protein using machine learning"
    )

    parser.add_argument(
        "--input_file",
        type=str,
        required=True,
        help="Path to the cleaned protein TSV file",
    )

    parser.add_argument(
        "--output_dir",
        type=str,
        default="results",
        help="Directory to store the classification results",
    )

    parser.add_argument(
        "--train_fraction",
        type=float,
        default=0.8,
        help="Fraction of data used for training"
    )

    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for reproducibility"
    )

    parser.add_argument(
        "--n_trees",
        type=int,
        default=100,
        help="Number of trees in the Random forest"
    )

    return parser.parse_args()

def load_data(input_file):
    """Load and validate the cleaned protein dataset."""
    file = Path(input_file)
    if not file.exists():
        raise FileNotFoundError(f"Input file not found: '{file}'")

    df = pd.read_csv(file, sep="\t")

    required_columns = {"Entry", "Sequence", "target_class"}

    if not required_columns.issubset(df.columns):
        raise ValueError("Dataset must contain Entry, Sequence and target_class columns.")

    if df.empty:
        raise ValueError("The dataset is empty.")

    if df[["Entry", "Sequence", "target_class"]].isnull().any().any():
        raise ValueError("Dataset contains missing protein IDs, sequences or class labels.")

    if df["target_class"].nunique() < 2:
        raise ValueError("At least two protein classes are required.")

    return df

def extract_features(sequence):
    """Calculate protein length and amino acid frequencies.

    Args:
        sequence: Protein amino acid sequence.

    Returns:
        A dictionary containing protein length and
        the frequencies of the 20 standard amino acids
    """
    amino_acids = "ACDEFGHIKLMNPQRSTVWY"

    length = len(sequence)

    features = {"length": length}

    for aa in amino_acids:
        features[aa] = sequence.count(aa) / length

    return features

def build_features_matrix(df):
    """Create the feature matrix and target labels

    Args:
        df: DataFrame containing cleaned protein sequences
            and their enzyme class labels

    Returns:
        x: DataFrame containing the 21 numerical features
           for each protein.
        y: Series containing the enzyme class labels
    """
    feature_list = []

    for sequence in df["Sequence"]:
        feature_list.append(extract_features(sequence))

    x = pd.DataFrame(feature_list)
    y = df["target_class"]

    return x, y

def split_data(x, y, train_fraction, seed):
    """Split the dataset into training and testing sets

    Args:
        x: DataFrame containing protein features.
        y: Series containing enzyme class labels.
        train_fraction: Fraction of data used for training.
        seed: Random seed for reproducibility

    Returns:
        Training and testing features and their
        corresponding enzyme class labels
    """

    if not  0 < train_fraction < 1:
        raise ValueError("train_fraction must be between 0 and 1")
    return train_test_split(x,
        y,
        train_size=train_fraction,
        random_state=seed,
        stratify=y,
    )
def train_model(x_train, y_train, n_trees, seed):
    """Train a Random Forest classifier

    Args:
        x_train: DataFrame containing training protein features.
        y_train: Series containing training enzyme class labels.
        n_trees: Number of decision trees in the Random Forest.
        seed: Random seed for reproducibility

    Returns:
        The trained Random Forest classifier
    """

    if n_trees < 1:
        raise ValueError("Number of trees must be at least 1")

    model = RandomForestClassifier(
        n_estimators=n_trees,
        random_state=seed
    )

    model.fit(x_train, y_train)

    return model

def evaluate_model(model, x_test, y_test):
    """Make predictions and evaluate model performance

    Args:
        model: Trained Random Forest classifier.
        x_test: DataFrame containing testing protein features.
        y_test: Series containing actual enzyme class labels.

    Returns:
        Predicted enzyme classes, classification accuracy,
        classification report and confusion matrix
    """

    y_pred = model.predict(x_test)

    accuracy = accuracy_score(y_test, y_pred)

    report = classification_report(y_test, y_pred)

    matrix = confusion_matrix(y_test, y_pred)

    return y_pred, accuracy, report, matrix

def prepare_output_dir(output_dir):
    """Create the output directory if it does not exist"""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    return out_dir

def save_summary(out_dir, accuracy, report, matrix, n_train, n_test):
    """Save model evaluation results to a text file"""

    with open(out_dir / "summary.txt", "w", encoding="utf-8") as f:
        f.write(f"Training proteins: {n_train}\n")
        f.write(f"Testing proteins: {n_test}\n\n")
        f.write(f"Accuracy: {accuracy:.4f}\n\n")
        f.write("Classification report:\n")
        f.write(report)
        f.write("\nConfusion matrix:\n")
        f.write(str(matrix))

def save_predictions(out_dir, y_test, y_pred, df):
    """Save actual and predicted protein classes"""

    predictions = pd.DataFrame({
        "Entry": df.loc[y_test.index, "Entry"],
        "actual_class": y_test,
        "predicted_class": y_pred
    })

    predictions.to_csv(out_dir / "predictions.tsv",
                       sep="\t",
                       index=False,
                       encoding="utf-8"
    )

def save_feature_importance(out_dir, model, x):
    """Save feature importance scores from the trained model"""

    importance = pd.DataFrame({
        "feature": x.columns,
        "importance": model.feature_importances_
    })

    importance = importance.sort_values(
        by="importance", ascending=False)

    importance.to_csv(out_dir / "feature_importance.tsv",
                      sep="\t",
                      index=False,
                      encoding="utf-8")

def main():
    """Run the complete protein classification pipeline"""
    try:
        args = parse_arguments()

        df = load_data(args.input_file)

        x, y = build_features_matrix(df)

        x_train, x_test, y_train, y_test = split_data(
            x, y, args.train_fraction, args.seed)

        model = train_model(
            x_train, y_train, args.n_trees, args.seed)

        y_pred, accuracy, report, matrix= evaluate_model(
            model, x_test, y_test)

        out_dir = prepare_output_dir(args.output_dir)

        save_summary(out_dir, accuracy, report, matrix,
                     len(x_train), len(x_test)
                     )

        save_predictions(out_dir, y_test, y_pred, df)

        save_feature_importance(out_dir, model, x)

        print(f"Accuracy: {accuracy:.4f}")
        print(f"Results saved to '{out_dir}'.")

    except Exception as error:
        print(f"Error: {error}", file=sys.stderr)
        sys.exit(1)

if __name__ == "__main__":
    main()