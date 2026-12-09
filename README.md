# Protein Function Classification Using Machine Learning

## Project description

This project investigates whether protein length and amino acid composition can be used to distinguish between different enzyme classes using a Random Forest classifier.

The program loads and cleans protein sequence data obtained from UniProt, extracts numerical features from the sequences, trains a machine learning model and evaluates its classification performance.

## Research question

Can protein length and amino acid composition be used to distinguish between different enzyme functional classes?

## Installation

The program was developed and tested using Python 3.14.7.

The following external Python packages are required:

- pandas: for loading and processing protein data.
- scikit-learn: for machine learning and model evaluation.
- pytest: for running unit tests.

Install the required packages using:

```bash
pip install -r requirements.txt
```
## Input data

The protein sequences were obtained from reviewed
UniProtKB/Swiss-Prot entries (https://www.uniprot.org/).

Initially, 300 proteins were collected from each of
the following enzyme classes:

- EC 1: Oxidoreductases
- EC 2: Transferases
- EC 3: Hydrolases
- EC 4: Lyases

The input files are stored in the data/ directory
in tab-separated (TSV) format.

The input data should contain the following columns:

- Entry: UniProt protein accession number.
- Sequence: Amino acid sequence of the protein.
- EC number: Enzyme Commission classification number.

The target_class column is generated during data
preparation based on the input filename.

## Data preparation

The prepare_data.py script loads, merges and cleans
the raw protein datasets.

The cleaning process includes:

- Removing missing sequences.
- Removing duplicate protein entries and sequences.
- Removing proteins with ambiguous enzyme classes.
- Removing sequences containing non-standard amino acids.
- Assigning enzyme class labels.

To prepare the EC123 dataset, run:

```bash
python src/prepare_data.py --input_files data/oxidoreductases.tsv data/transferases.tsv data/hydrolases.tsv --output_file data/ec_123.tsv
```

To prepare the EC234 dataset, run:

```bash
python src/prepare_data.py --input_files data/transferases.tsv data/hydrolases.tsv data/lyases.tsv --output_file data/ec_234.tsv
```

After cleaning, the EC123 dataset contains 824 proteins
and the EC234 dataset contains 768 proteins.

## Protein classification

The classifier.py script performs the following steps:

1. Loads the cleaned protein dataset.
2. Extracts 21 numerical features from each protein:
   protein length and 20 amino acid frequencies.
3. Splits the dataset into training and testing sets.
4. Trains a Random Forest classifier.
5. Evaluates the classification performance.
6. Saves the results.

To classify the EC123 dataset, run:

```bash
python src/classifier.py --input_file data/ec_123.tsv --output_dir results/ec_123
```

To classify the EC234 dataset, run:

```bash
python src/classifier.py --input_file data/ec_234.tsv --output_dir results/ec_234
```

By default, 80% of the data is used for training and
20% for testing. The Random Forest uses 100 decision
trees and a random seed of 42.

## Command-line parameters

### prepare_data.py

| Parameter | Description | Default |
|---|---|---|
| --input_files | Paths to the raw TSV files | Required |
| --output_file | Path to the cleaned dataset | data/clean_protein.tsv |

### classifier.py

| Parameter | Description | Default |
|---|---|---|
| --input_file | Path to the cleaned dataset | Required |
| --output_dir | Directory for saving results | results |
| --train_fraction | Fraction of data used for training | 0.8 |
| --seed | Random seed for reproducibility | 42 |
| --n_trees | Number of decision trees | 100 |

The user can change these parameters directly from
the command line without modifying the source code.

## Output files

The classifier generates three output files for
each analysis:

- **summary.txt:** Contains the classification accuracy,
  classification report and confusion matrix.

- **predictions.tsv:** Contains the actual and predicted
  enzyme classes for each protein in the testing dataset.

- **feature_importance.tsv:** Contains the importance
  scores of the 21 features, ranked from highest to lowest.

The results of the two main analyses are stored in:

- results/ec_123/
- results/ec_234/

## Results

The Random Forest classifier was evaluated using
two different protein datasets.

| Dataset | Total proteins | Training | Testing | Accuracy |
|---|---:|---:|---:|---:|
| EC123 | 824 | 659 | 165 | 59.39% |
| EC234 | 768 | 614 | 154 | 58.44% |

Both datasets achieved higher accuracy than uniform
random guessing (approximately 33.33%).

The results suggest that protein length and amino
acid composition contain useful information for
distinguishing enzyme classes but these features
alone are not sufficient for highly accurate
classification in this experiment.

## Testing

The program was tested using both unit tests and
manual tests.

Unit tests were implemented using pytest to test
EC number validation and protein data preparation.

To run the unit tests:

```bash
python -m pytest tests/test_prepare_data.py -v
```

All seven unit tests passed.

Manual testing was performed using two different
datasets, different command-line parameters,
invalid input values, missing input files and
internal output errors.

All planned manual classifier tests passed.

## Limitations

1- The model only considers protein length and
  amino acid composition.
2- Amino acid order, functional motifs and
  three-dimensional protein structure are not considered.
3- Highly similar protein sequences may occur in
  both the training and testing datasets.
4- Only a limited number of proteins and enzyme
  classes were investigated.
5- Model performance was evaluated using a single
  train-test split for each main dataset.
