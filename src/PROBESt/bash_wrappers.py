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


import os
import shlex
import subprocess


def uniline_fasta(args, out):
    subprocess.run(["bash", os.path.join(args.script_path, "uniline_fa.sh"),
                    "-i", args.input, "-o", os.path.join(out, "input.fa")], check=True)


def blastn_function(args):
    cmd = [
        *shlex.split(args.blastn), "-num_threads", str(args.threads),
        "-dust", "no", "-soft_masking", "false",
        "-outfmt", "6 qseqid sseqid evalue sstart send ppos mismatch",
        "-word_size", str(args.word_size), "-reward", str(args.reward), "-penalty", str(args.penalty),
        "-gapopen", str(args.gapopen), "-gapextend", str(args.gapextend), "-evalue", str(args.evalue),
    ]
    if getattr(args, "algorithm", "FISH") == "FISH":
        qcov = getattr(args, "min_qcov", "75")
        cmd.extend(["-qcov_hsp_perc", str(qcov)])
    return cmd


def probe_check_function(args):
    return [
        "bash", os.path.join(args.script_path, "probe_check.sh"),
        "-p", os.path.join(args.script_path, "probe_filt.py"),
        "-d", args.contig_table, "-m", str(args.top), "-e", args.max_mismatch,
        "-i", args.min_ident, "-a", args.multimap_max, "-b", args.negative_max,
        "-g", args.algorithm,
    ]


def run_blast(args, command, query, output_dir):
    query_cmd = [*command, "-query", query]
    with open(os.path.join(output_dir, "positive_hits.tsv"), "w") as hits:
        subprocess.run([*query_cmd, "-db", args.true_base], stdout=hits, check=True)
    with open(os.path.join(output_dir, "negative_hits.tsv"), "w") as hits:
        for db in args.false_base:
            subprocess.run([*query_cmd, "-db", db], stdout=hits, check=True)


def run_probe_check(command, output_dir):
    subprocess.run([
        *command, "-o", os.path.join(output_dir, "clear_hits.tsv"),
        "-r", os.path.join(output_dir, "probe_check"),
        "-t", os.path.join(output_dir, "positive_hits.tsv"),
        os.path.join(output_dir, "negative_hits.tsv"),
    ], check=True)
