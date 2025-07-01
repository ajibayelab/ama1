from typing import List
from os import path, system

from Bio import Entrez, SeqIO

out_dir: str = "./data"  # define default output directory
sequence_range: List[str] = ["KU986915", "KU987007"]  # define default sequence range to fetch
Entrez.email = "isongjosiah@gmail.com"
Entrez.tool = "get_sequence.py"


def retrieve_sequence():

    start_chr = sequence_range[0][:2]
    end_chr = sequence_range[1][:2]
    start_number = int(sequence_range[0][2:])
    end_number = int(sequence_range[1][2:])

    if start_chr != end_chr:
        print("start and end prefix must match")
        exit(1)

    if end_number <= start_number:
        print("end of sequence range must be greater that sequence range start")

    # NOTE: we cound also retrieve all the sequences at once and create a
    # single file by passing comma separated ids to the id of the efetch
    # function
    for number in range(start_number, end_number):

        accession_number = f"{start_chr}{number}"
        file_name = f"{out_dir}/{accession_number}.fasta"

        # If the file does not exists or it is empty, retrieve it
        try:
            retrieve_seq(file_name, accession_number)
        except Exception as e:
            print(f"failed to retrieve sequence {e}")


    # retrieve reference sequence
    ref_seq_an = "XM_001347979"
    file_name = f"{out_dir}/ref/{ref_seq_an}.fasta"
    try:
        retrieve_seq(file_name, ref_seq_an)
    except Exception as e:
        print(f"failed to retrieve sequence {e}")

    try:
        system(f'cat {file_name} > {out_dir}/sequences.fasta')
        system(f'cat {out_dir}/*.fasta >> {out_dir}/sequences.fasta')
    except Exception as e:
        print(f"failed to generate sequence file {e}")


def retrieve_seq(file_name: str, accession_number: str):
    # If the file does not exists or it is empty, retrieve it
    if not path.isfile(file_name) or path.getsize(file_name):
        handle = Entrez.efetch(
            db="nucleotide",
            id=accession_number,
            rettype="gb",
            retmode="text"
        )
        record = SeqIO.read(handle, "genbank")
        protein_ids = []
        for feature in record.features:
            # NOTE: we are assuming that there would only be
            # one CDS region because we are working with one protein
            # so we are skipping sequences with multiple cds for manual
            # intervention
            if feature.type == "CDS" and "protein_id" in feature.qualifiers:
                protein_ids.append(
                    feature.qualifiers["protein_id"][0])

        if len(protein_ids) != 1:
            print(f"nucleotide {accession_number} has multiple CDS. Please review")

        handle = Entrez.efetch(
            db="protein",
            id=protein_ids[0],
            rettype="fasta",
            retmode="text"
        )
        f_path = f"{out_dir}/{accession_number}.fasta"
        aa_seq = SeqIO.read(handle, "fasta")
        with open(f_path, "w") as f:
            SeqIO.write(aa_seq, f, "fasta")



if __name__ == "__main__":
    retrieve_sequence()
