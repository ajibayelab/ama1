"""
process the bcell epitope prediction for each sequenc
compare it with the reference and highlight variations in
the epitope 
"""


import sys
import glob
import subprocess
import tempfile
from Bio import AlignIO, SeqRecord
from io import StringIO


def parse_bcell_result(result_dir: str, sequence_file: str, ref_id: str):
    # store the alignment result in a temporary file
    aln_path = tempfile.NamedTemporaryFile()
    print(aln_path)
    cmd = [
            "muscle",
            "-align",
            sequence_file,
            "-output",
            aln_path.name
    ]
    _ = subprocess.run(cmd, text=True)
    content = ''
    with open(aln_path.name, mode='rb') as f:
        content = f.read().decode('utf-8')

    # parse the alignment file
    alignment = AlignIO.read(
        StringIO(content),
        "fasta"
    )

    ref_record: SeqRecord.SeqRecord
    ref_bcell_result: str = ""
    ref_epitope = {}
    for record in alignment:
        if record.id == ref_id:
            ref_record = record
            # parse ref sequence bcell result
            with open(f"{result_dir}/{ref_id}.csv") as f:
                f.readline()
                for line in f.readlines():
                    d = line.strip().split(",")
                    ref_epitope[int(d[0])] = {
                        "residue": d[1],
                        "score": d[2],
                        "assignment": d[3]
                    }

    print("reference sequence id is ", ref_record.id)
    print("reference sequence bcell prediction is ", ref_epitope)

    for record in alignment:
        if record.id == ref_id:
            continue

        # identify the length of the sequence
        record_seq_len = len(record.seq.replace("-", ""))

        # parse sample b_cell result
        sample_epitope = {}
        with open(f"{result_dir}/{record.id}.csv", "r") as f:
            f.readline()
            for line in f.readlines():
                d = line.strip().split(",")
                sample_epitope[int(d[0]) + 1] = {
                    "residue": d[1],
                    "score": d[2],
                    "assignment": d[3]
                }

        print("reference sequence bcell prediction is ", ref_epitope)

        result_path = f"{record.id}_bcell_comp.csv"
        result = f"Pos, {ref_record.id}, {record.id}, Ref_Pred, Sample_Pred, Ref_Score, Sample_Score, Ref_Assignment, Sample_Assignment, is_different\n"


        # seq_no  keeps track of the total number of sequence we have
        # encountered for a record; This does not include gaps
        seq_no = 0
        start_pos = 0

        for i, nuc in enumerate(record.seq):
            if nuc == "-":
                if seq_no == record_seq_len:
                    # we have reached the recorded the final sequence from
                    # our file
                    break
                continue
            if start_pos == 0:
                start_pos = i

            # keep track of what sequence on the sample we are on
            seq_no += 1
            print("sequence number is", seq_no)

            ref_seq = ref_record.seq[i]
            rec_seq = nuc
            ref_e = ref_epitope[i]["score"]
            rec_e = sample_epitope[seq_no]["score"]
            ref_a = ref_epitope[i]["assignment"]
            rec_a = sample_epitope[seq_no]["assignment"]

            result += f"{i}, {ref_seq}, {rec_seq}, {ref_e}, {rec_e}, {ref_a}, {rec_a}, {'false' if ref_seq == rec_seq and ref_e == rec_e else 'true'}\n"

        print(result)

        break


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("invalid arguments provided")
        exit()

    print(sys.argv)

    parse_bcell_result(sys.argv[1], sys.argv[2], sys.argv[3])
