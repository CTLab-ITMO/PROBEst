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
import os
import tempfile
from PROBESt.misc import (
    calculate_gc_content, 
    get_sequence_from_fasta,
    load_sequences_from_fasta,
    extend_blast_output_with_parameters,
    split_fasta_inputs_into_true_base_dir,
    iter_fasta_records,
)


def test_calculate_gc_content():
    """Test GC content calculation."""
    # Test with GC-rich sequence
    assert calculate_gc_content("GCGCGC") == 100.0
    
    # Test with AT-rich sequence
    assert calculate_gc_content("ATATAT") == 0.0
    
    # Test with mixed sequence
    assert abs(calculate_gc_content("ATGC") - 50.0) < 0.1
    
    # Test with empty sequence
    assert calculate_gc_content("") == 0.0
    
    # Test with RNA sequence
    assert abs(calculate_gc_content("AUGCAUGC") - 50.0) < 0.1


def test_get_sequence_from_fasta(tmp_path):
    """Test sequence extraction from FASTA file."""
    # Create a test FASTA file
    fasta_file = tmp_path / "test.fa"
    with open(fasta_file, 'w') as f:
        f.write(">probe1\nATGCATGC\n")
        f.write(">probe2\nGCGCGCGC\n")
        f.write(">H1_probe3\nTTTTTTTT\n")
        f.write(">probe4_LEFT\nAAAA\n")
    
    # Test normal probe name
    seq = get_sequence_from_fasta("probe1", str(fasta_file))
    assert seq == "ATGCATGC"
    
    # Test probe with H prefix
    seq = get_sequence_from_fasta("probe3", str(fasta_file))
    assert seq == "TTTTTTTT"
    
    # Test probe with LEFT suffix
    seq = get_sequence_from_fasta("probe4", str(fasta_file))
    assert seq == "AAAA"
    
    # Test non-existent probe
    seq = get_sequence_from_fasta("nonexistent", str(fasta_file))
    assert seq is None


def test_load_sequences_from_fasta(tmp_path):
    """Test loading all sequences from FASTA file."""
    # Create a test FASTA file
    fasta_file = tmp_path / "test.fa"
    with open(fasta_file, 'w') as f:
        f.write(">probe1\nATGCATGC\n")
        f.write(">probe2\nGCGCGCGC\n")
        f.write(">H1_probe3\nTTTTTTTT\n")
    
    sequences = load_sequences_from_fasta(str(fasta_file))
    
    # Check that sequences were loaded
    assert 'probe1' in sequences
    assert 'probe2' in sequences
    assert 'H1_probe3' in sequences
    assert 'probe3' in sequences  # Should also be available without H prefix
    
    assert sequences['probe1'] == "ATGCATGC"
    assert sequences['probe2'] == "GCGCGCGC"
    assert sequences['probe3'] == "TTTTTTTT"


def test_extend_blast_output_with_parameters(tmp_path):
    """Test extending BLAST output with calculated parameters."""
    # Create a test FASTA file
    fasta_file = tmp_path / "test.fa"
    with open(fasta_file, 'w') as f:
        f.write(">probe1\nATGCATGC\n")
        f.write(">probe2\nGCGCGCGC\n")
    
    # Create a test BLAST DataFrame (format: qseqid sseqid evalue sstart send ppos mismatch)
    blast_df = pd.DataFrame({
        0: ['probe1', 'probe2'],
        1: ['seq1', 'seq2'],
        2: [0.001, 0.01],  # evalue
        3: [1, 10],        # sstart
        4: [8, 17],        # send
        5: [100, 90],      # ppos
        6: [0, 1]          # mismatch
    })
    
    # Extend with parameters
    extended_df = extend_blast_output_with_parameters(blast_df, str(fasta_file))
    
    # Check that new columns were added
    required_columns = ['sseq', 'qseq', 'GCcontent', 'Lengthnt', 'hairpin_prob',
                       'dimer_DNA', 'dimer_DNA_flank', 'dimer_probe', 'dimer_probe_DNA',
                       'evalue', 'mismatches', 'length', 'identity', 'Formamide']
    for col in required_columns:
        assert col in extended_df.columns, f"Column {col} not found"
    
    # Check that sequences were loaded
    assert extended_df.loc[0, 'sseq'] == 'ATGCATGC'
    assert extended_df.loc[1, 'sseq'] == 'GCGCGCGC'
    
    # Check GC content calculation
    assert abs(extended_df.loc[0, 'GCcontent'] - 50.0) < 0.1
    assert extended_df.loc[1, 'GCcontent'] == 100.0
    
    # Check length calculation
    assert extended_df.loc[0, 'Lengthnt'] == 8
    assert extended_df.loc[1, 'Lengthnt'] == 8
    
    # Check that mismatches column was created
    assert 'mismatches' in extended_df.columns
    
    # Check that length was calculated from sstart and send
    assert extended_df.loc[0, 'length'] == 8  # send - sstart + 1 = 8 - 1 + 1 = 8
    assert extended_df.loc[1, 'length'] == 8  # 17 - 10 + 1 = 8


def test_iter_fasta_records_multi_line(tmp_path):
    fp = tmp_path / "in.fa"
    fp.write_text(">s1\nAT\nGC\n>s2\nGG\n")
    rows = list(iter_fasta_records(str(fp)))
    assert rows == [("s1", "ATGC"), ("s2", "GG")]


def test_split_fasta_inputs_into_true_base_dir(tmp_path):
    fp = tmp_path / "in.fna"
    fp.write_text(">a\nAAA\n>b\nTT\n")
    out = tmp_path / "split"
    n = split_fasta_inputs_into_true_base_dir([str(fp)], str(out))
    assert n == 2
    got = sorted(out.glob("*.fna"))
    assert len(got) == 2


def test_extend_blast_output_10_col_features_and_dimer_calls(tmp_path, monkeypatch):
    """Verify bitscore, Formamide, overlap score, minus-strand length, and dimer args."""
    import PROBESt.rna_structure as rna_mod

    probe_seq = "ACGTACGTACGT"
    target_seq = "ACGTACGTACGT"
    fasta_file = tmp_path / "probes.fa"
    fasta_file.write_text(f">p1\n{probe_seq}\n")

    # Record calculate_dimer_G calls to verify homodimer vs heteroduplex arguments
    dimer_calls = []

    def fake_dimer(s1, s2=None, type1="DNA", type2=None):
        dimer_calls.append((s1, s2, type1, type2))
        return -float(len(s1))

    monkeypatch.setattr(rna_mod, "calculate_hairpin_prob", lambda seq: 0.25)
    monkeypatch.setattr(rna_mod, "calculate_dimer_G", fake_dimer)

    # 10-column BLAST output (minus-strand hit: sstart=20, send=9 -> length=12)
    blast_df = pd.DataFrame({
        0: ['p1'],
        1: ['contig1'],
        2: [1e-4],
        3: [20],
        4: [9],
        5: [100.0],
        6: [0],
        7: [34.5],
        8: [probe_seq],
        9: [target_seq],
    })

    ext = extend_blast_output_with_parameters(blast_df, str(fasta_file), formamide=30.0)
    assert ext.loc[0, 'bitscore'] == pytest.approx(34.5)
    assert ext.loc[0, 'Formamide'] == pytest.approx(30.0)
    assert ext.loc[0, 'length'] == 12
    assert ext.loc[0, 'score'] > 10.0  # Real overlap alignment score, not evalue (1e-4)
    # dimer_probe must pass (seq, seq, "RNA", "RNA") for probe homodimer
    assert (probe_seq, probe_seq, "RNA", "RNA") in dimer_calls
    # dimer_probe_DNA must pass (probe, target, "RNA", "DNA")
    assert (probe_seq, target_seq, "RNA", "DNA") in dimer_calls


def test_extract_flanked_targets_from_blast_db_plus_and_minus(monkeypatch):
    """Verify blastdbcmd flank slicing for plus and minus strands without -parse_seqids."""
    import shutil
    import subprocess
    from PROBESt.misc import _extract_flanked_targets_from_blast_db

    # Contig length 16; non-parse_seqids DB uses gnl|BL_ORD_ID|0 with title 'contig1'
    index_stdout = "gnl|BL_ORD_ID|0\t16\tcontig1 description\n"
    # Plus hit (5..8, flank=2 -> 3..10): left='AA', target='CCCC', right='GG'
    # Minus hit (10..7, flank=2 -> 5..12, already rev-comped by blastdbcmd): left='TT', target='GGGG', right='CC'
    batch_stdout = "AACCCCGG\nTTGGGGCC\n"

    def fake_run(cmd, capture_output=True, text=True, check=False):
        class Proc:
            returncode = 0
            stdout = index_stdout if "-entry" in cmd else batch_stdout
            stderr = ""
        return Proc()

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/blastdbcmd")
    monkeypatch.setattr(subprocess, "run", fake_run)

    df = pd.DataFrame({
        'sseqid': ['contig1', 'contig1'],
        'sstart': [5, 10],
        'send': [8, 7],
    })
    flanks = _extract_flanked_targets_from_blast_db(df, "mock_db", flank_size=2)
    assert flanks[0] == ("AA", "CCCC", "GG")
    assert flanks[1] == ("TT", "GGGG", "CC")
