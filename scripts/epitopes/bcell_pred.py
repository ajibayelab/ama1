"""
automates the process of predicting the bcell epitopes
"""
from Bio import SeqIO
import subprocess
import sys


def compute_bcell(file_path: str, output_dir: str):
    records = SeqIO.parse(file_path, "fasta")

    for record in records:
        try:
            cmd = [
                "curl",
                "--data",
                f"method=Bepipred-2.0&sequence_text={record.seq}",
                "http://tools-cluster-interface.iedb.org/tools_api/bcell/"
            ]

            # Execute the command
            result = subprocess.run(cmd, capture_output=True, text=True)
            response = result.stdout

            # Print the output
            csv_text = ""
            for line in response.strip().split("\n"):
                csv_text += ",".join(line.split("\t")) + "\n"

            result_path = f"{output_dir}/{record.id}.csv"
            with open(result_path, "w") as f:
                f.write(csv_text)

            print(f"predicted b cell epitope for {record.id}")
        except Exception as e:
            print(f"exception predicting b cell epitope for {record.id} -> {e}")
            continue


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("invalid arguments provided")
        exit()

    compute_bcell(sys.argv[1], sys.argv[2])
