from src.prepare_data import has_single_top_ec, load_and_clean_data
import pandas as pd

def test_single_ec():
    assert has_single_top_ec("1.2.3.4") == True

def test_same_ec():
    assert has_single_top_ec("1.2.3.4; 1.5.6.7") == True

def test_different_ec():
    assert has_single_top_ec("1.2.3.4; 3.1.2.1") == False

def test_missing_ec():
    assert has_single_top_ec(None) == False


def test_empty_ec():
    assert has_single_top_ec("") == False

def test_load_valid_data(tmp_path):
    file1 = tmp_path / "oxidoreductases.tsv"
    file2 = tmp_path / "hydrolases.tsv"

    df1 = pd.DataFrame({
        "Entry": ["P001"],
        "Sequence": ["MKTAF"],
        "EC number": ["1.2.3.4"]
    })

    df2 = pd.DataFrame({
        "Entry": ["P002"],
        "Sequence": ["AGHKT"],
        "EC number": ["3.1.2.1"]
    })

    df1.to_csv(file1, sep="\t", index=False)
    df2.to_csv(file2, sep="\t", index=False)

    result = load_and_clean_data([file1, file2])

    assert len(result) == 2
    assert result["target_class"].nunique() == 2

def test_duplicate_sequences(tmp_path):
    file1 = tmp_path / "oxidoreductases.tsv"
    file2 = tmp_path / "hydrolases.tsv"

    df1 = pd.DataFrame({
        "Entry": ["P001", "P002"],
        "Sequence": ["MKTAF", "MKTAF"],
        "EC number": ["1.2.3.4", "1.2.3.4"]
    })

    df2 = pd.DataFrame({
        "Entry": ["P003"],
        "Sequence": ["AGHKT"],
        "EC number": ["3.1.2.1"]
    })

    df1.to_csv(file1, sep="\t", index=False)
    df2.to_csv(file2, sep="\t", index=False)

    result = load_and_clean_data([file1, file2])

    assert len(result) == 2
    assert result["Sequence"].is_unique