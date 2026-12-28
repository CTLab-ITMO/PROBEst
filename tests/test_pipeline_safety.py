"""Regression cases for external commands and the on-disk hit format."""

from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import pytest

from PROBESt.bash_wrappers import run_blast

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts" / "generator"


def test_filter_keeps_whole_top_group_and_resets_exclusions(tmp_path):
    hits = tmp_path / "positive hits"
    hits.write_text("a c1 0 1 4 100 0\na c2 0 1 4 100 0\nb c1 0 1 4 100 0\n")
    contigs = tmp_path / "contigs"
    contigs.write_text("g1\tc1\ng2\tc2\n")
    negatives = tmp_path / "negative"
    output = tmp_path / "clear"

    def selected(negative_count, mode="FISH"):
        negatives.write_text("a c3 0 1 4 100 0\n" * negative_count)
        subprocess.run([
            "bash", SCRIPTS / "probe_check.sh", "-t", hits, "-o", output,
            "-d", contigs, "-p", SCRIPTS / "probe_filt.py", "-m", "1",
            "-a", "1", "-b", "1", "-g", mode, "-r", tmp_path / "reuse", negatives,
        ], check=True)
        return [row.split()[0] for row in output.read_text().splitlines()]

    assert selected(2) == ["b"]
    assert selected(1) == ["a", "a"]
    contigs.write_text("g1\tc1\ng1\tc2\n")
    assert selected(0) == ["b"]
    assert selected(0, "primer") == ["b"]  # Two hits on the same strand
    hits.write_text("a c1 0 1 4 100 0\na c1 0 18 15 100 0\nb c1 0 1 4 100 0\n")
    assert selected(0, "primer") == ["a", "a"]
    assert selected(0, "FISH") == ["b"]
    hits.write_text("")
    assert selected(0) == []


def test_failed_negative_search_is_not_a_clean_result(tmp_path):
    args = SimpleNamespace(true_base="ok", false_base=["ok", "fail"])
    cmd = [sys.executable, "-c", "import sys; sys.exit(int(sys.argv[-1] == 'fail'))"]
    with pytest.raises(subprocess.CalledProcessError):
        run_blast(args, cmd, "query with spaces", tmp_path)


def test_failed_build_preserves_caller_files_and_table(tmp_path, monkeypatch):
    sentinel = tmp_path / "keep.fa"
    sentinel.write_text(">existing\nAAAA\n")
    table = tmp_path / "table"
    table.write_text("existing\tentry\n")
    fasta = tmp_path / "input.fa"
    fasta.write_text(">new\nAAAA\n")
    executable = tmp_path / "makeblastdb"
    executable.write_text("#!/bin/sh\nexit 42\n")
    executable.chmod(0o700)
    monkeypatch.setenv("PATH", str(tmp_path), prepend=":")
    result = subprocess.run([
        "bash", SCRIPTS / "prep_db.sh", "-n", tmp_path / "db", "-t", tmp_path,
        "-c", table, fasta,
    ])
    assert result.returncode == 42
    assert sentinel.read_text() == ">existing\nAAAA\n"
    assert table.read_text() == "existing\tentry\n"
    assert not list(tmp_path.glob("probest.*"))


def test_cli_honors_false_and_rejects_impossible_mutations(monkeypatch):
    from PROBESt.args import arguments_parse

    argv = ["pipeline.py", "-i", "test.fa", "-o", "out", "-A", "False"]
    monkeypatch.setattr(sys, "argv", argv)
    assert arguments_parse().append is False
    monkeypatch.setattr(sys, "argv", argv + ["-N", "2", "-M", "0"])
    with pytest.raises(SystemExit) as exc:
        arguments_parse()
    assert exc.value.code == 2
