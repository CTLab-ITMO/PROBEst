# MIT License
#
# Copyright (c) 2025 CTLab-ITMO
#
# Authors: Daniil Smutin, Aleksandr Serdiukov, Vitalii Dravgelis, Artem Ivanov,
# Aleksei Zabashta, Sergey Muravyov, and the CTLab-ITMO university team.
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.


import pytest
import pandas as pd
import numpy as np
from PROBESt.AI import LogisticRegressionModel, PerceptronModel, DeepNeuralNetworkModel
import torch

@pytest.fixture
def sample_data():
    # Create sample data for testing
    np.random.seed(42)
    n_samples = 100
    n_features = 5
    
    X = pd.DataFrame(
        np.random.randn(n_samples, n_features),
        columns=[f'feature_{i}' for i in range(n_features)]
    )
    y = pd.Series(np.random.randint(0, 2, n_samples))
    
    return X, y

def test_logistic_regression(sample_data):
    X, y = sample_data
    model = LogisticRegressionModel()
    
    # Test training
    model.train(X, y)
    
    # Test prediction
    predictions = model.predict(X)
    assert len(predictions) == len(y)
    assert all(pred in [0, 1] for pred in predictions)
    
    # Test probability prediction
    proba = model.predict_proba(X)
    assert proba.shape == (len(y), 2)
    assert all(0 <= p <= 1 for p in proba.flatten())

def test_perceptron(sample_data):
    X, y = sample_data
    model = PerceptronModel(input_size=X.shape[1])
    
    # Test training
    model.train(X, y, epochs=10)
    
    # Test prediction
    predictions = model.predict(X)
    assert len(predictions) == len(y)
    assert all(pred in [0, 1] for pred in predictions)
    
    # Test probability prediction
    proba = model.predict_proba(X)
    assert proba.shape == (len(y), 1)
    assert all(0 <= p <= 1 for p in proba.flatten())

def test_deep_neural_network(sample_data):
    X, y = sample_data
    model = DeepNeuralNetworkModel(input_size=X.shape[1])
    
    # Test training
    model.train(X, y, epochs=10, batch_size=16)
    
    # Test prediction
    predictions = model.predict(X)
    assert len(predictions) == len(y)
    assert all(pred in [0, 1] for pred in predictions)
    
    # Test probability prediction
    proba = model.predict_proba(X)
    assert proba.shape == (len(y), 1)
    assert all(0 <= p <= 1 for p in proba.flatten())
    
    # Test model evaluation mode
    model.model.eval()
    with torch.no_grad():
        eval_predictions = model.predict(X)
    assert len(eval_predictions) == len(y)
    assert all(pred in [0, 1] for pred in eval_predictions)


def test_calculate_gc_content():
    from PROBESt.misc import calculate_gc_content
    
    # Test with GC-rich sequence
    assert calculate_gc_content("GCGCGC") == 100.0
    # Test with AT-rich sequence
    assert calculate_gc_content("ATATAT") == 0.0
    # Test with mixed sequence
    assert abs(calculate_gc_content("ATGC") - 50.0) < 0.1
    # Test with empty sequence
    assert calculate_gc_content("") == 0.0


def test_extend_blast_output_with_parameters(tmp_path):
    from PROBESt.misc import extend_blast_output_with_parameters
    import pandas as pd
    
    # Create a test FASTA file
    fasta_file = tmp_path / "test.fa"
    with open(fasta_file, 'w') as f:
        f.write(">probe1\nATGCATGC\n")
        f.write(">probe2\nGCGCGCGC\n")
    
    # Create a test BLAST DataFrame
    blast_df = pd.DataFrame({
        0: ['probe1', 'probe2'],
        1: ['seq1', 'seq2'],
        2: [0.001, 0.01],
        3: [1, 10],
        4: [8, 17],
        5: [100, 90],
        6: [0, 1]
    })
    
    # Extend with parameters
    extended_df = extend_blast_output_with_parameters(blast_df, str(fasta_file))
    
    # Check that new columns were added
    assert 'sseq' in extended_df.columns
    assert 'GCcontent' in extended_df.columns
    assert 'Lengthnt' in extended_df.columns
    assert 'hairpin_prob' in extended_df.columns
    
    # Check that sequences were loaded
    assert extended_df.loc[0, 'sseq'] == 'ATGCATGC'
    assert extended_df.loc[1, 'sseq'] == 'GCGCGCGC'
    
    # Check GC content calculation
    assert abs(extended_df.loc[0, 'GCcontent'] - 50.0) < 0.1
    assert extended_df.loc[1, 'GCcontent'] == 100.0


def test_ai_filtration_keeps_higher_mean_score_probes(tmp_path, monkeypatch):
    """Ensure AI filtration averages per probe and keeps higher P(valid) probes."""
    import PROBESt.AI as ai_module
    import PROBESt.misc as misc_module

    # 3 hits for probe_good (high P=0.9) and 1 hit for probe_bad (low P=0.2)
    positive_hits = tmp_path / "positive_hits.tsv"
    positive_hits.write_text(
        "probe_good\tcontig1\t1e-5\t1\t20\t100\t0\n"
        "probe_good\tcontig2\t1e-5\t1\t20\t100\t0\n"
        "probe_good\tcontig3\t1e-5\t1\t20\t100\t0\n"
        "probe_bad\tcontig4\t1e-1\t1\t20\t80\t4\n"
    )
    fasta_file = tmp_path / "probes.fa"
    fasta_file.write_text(">probe_good\nACGTACGTACGTACGTACGT\n>probe_bad\nTTTTAAAACCCCGGGGTTTT\n")
    model_file = tmp_path / "dummy.pt"
    model_file.write_bytes(b"")

    def fake_extend(blast_df, fasta_file, **kwargs):
        df = blast_df.copy()
        df.columns = ['qseqid', 'sseqid', 'evalue', 'sstart', 'send', 'ppos', 'mismatch']
        df['sseq'] = 'ACGTACGTACGTACGTACGT'
        # Encode probe quality in identity so the dummy classifier can score each hit
        df['identity'] = df['ppos']
        return df

    class DummyClassifier:
        def predict_proba(self, X):
            return np.where(X['identity'].to_numpy() >= 95, 0.9, 0.2).reshape(-1, 1)

    monkeypatch.setattr(misc_module, "extend_blast_output_with_parameters", fake_extend)
    monkeypatch.setattr(ai_module, "load_torch_classifier", lambda *args, **kwargs: DummyClassifier())

    # Check mean_score directly (not sum_score, which would be 2.7 vs 0.2)
    raw_df = pd.read_table(positive_hits, sep='\t', header=None)
    scored_df = ai_module.apply_ai_filtration(
        blast_df=raw_df, model_path=str(model_file), input_size=14, fasta_file=str(fasta_file)
    )
    assert 'mean_score' in scored_df.columns
    assert 'sum_score' not in scored_df.columns
    probe_means = scored_df.groupby('qseqid')['mean_score'].first()
    assert np.isclose(probe_means['probe_good'], 0.9)
    assert np.isclose(probe_means['probe_bad'], 0.2)

    # Check file filtration retains all 3 hits of probe_good and drops probe_bad
    ok = ai_module.apply_ai_filtration_to_blast_file(
        positive_hits_path=str(positive_hits),
        model_path=str(model_file),
        fasta_file=str(fasta_file),
        threshold_method="median",
    )
    assert ok is True
    filtered = pd.read_table(positive_hits, sep='\t', header=None)
    assert list(filtered.iloc[:, 0]) == ['probe_good', 'probe_good', 'probe_good']


def test_torch_classifier_trains_on_less_than_one_batch(sample_data):
    from PROBESt.AI import TorchClassifier
    from PROBESt.models_registry import ShallowNet

    X, y = sample_data
    clf = TorchClassifier(ShallowNet(X.shape[1]))
    clf.train(X.iloc[:4], y.iloc[:4], epochs=1, batch_size=32, track_curves=True)
    assert len(clf.train_losses) == 1
