"""
most of the downstream immunogenicity workflow requires that there are no duplicate sequences.
This script parses a fasta file and remove duplicates
"""

from Bio import SeqIO
import sys


def rem_duplicates(file_path: str):
    records = SeqIO.parse(file_path, "fasta")
    sequences_seen = []
    ids_seen = []
    unique_seq = []

    for record in records:
        if record.seq in sequences_seen or record.id in ids_seen:
            continue
        sequences_seen.append(record.seq)
        unique_seq.append(record)

    _fp = file_path.split(".", 1)
    _fp = _fp[0]+"-unique.fasta"
    SeqIO.write(unique_seq, _fp, "fasta")


if __name__ == "__main__":
    param_len = len(sys.argv)
    if param_len != 2:
        print("invalid arguments provided")
        exit()

    rem_duplicates(sys.argv[1])
