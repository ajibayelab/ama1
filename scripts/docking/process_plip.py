# 4r19_drug1, sample1_drug1 ... samplen_drug1
# 4r19_drug2, sample1_drug2 ... samplen_drug2
# 4r19_drug3, sample1_druge ... samplen_drug3
# get all folders of ref and sample per drug
# use akin's script to extract information for ref and sample
# compare and generate report
#

import logging as log
import sys
import os
import xml.etree.ElementTree as ET
from typing import Dict, List, Any

from Bio.Align import MultipleSeqAlignment

# Configure logging
log.basicConfig(
    level=log.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        log.FileHandler("malariagen_extraction.log"),
        log.StreamHandler(sys.stdout),
    ],
)
logger = log.getLogger(__name__)


def extract_interactions(xml_path: str):
    """
    Extracts binding site residues and interaction types from a PLIP report.xml
    """
    # NOTE: the right dataset to use here is a dictionary of dictionaries
    # bs_res = {"190A": {"contact": True/False, "min_dist": 3.4}, "180A":{"contact": True/False, "min_dist": 3.4} }
    bs_residues_out = {}
    interactions_out = {}

    try:
        tree = ET.parse(xml_path)
        root = tree.getroot()

        for residue in root.findall(".//bs_residue"):
            bs_residues_out[residue.text] = {
                key: residue.attrib[key] for key in residue.attrib
            }

        for interactions in root.findall("bindingsite/interactions"):
            for interaction in interactions:
                print(f" processing {interaction.tag} interaction")
                tmp_dict = {}
                for child_interaction in interaction:
                    # child_interaction.attrib.get()
                    interaction_info = {}
                    key = ""
                    for child in child_interaction:
                        if child.tag == "resnr":
                            key += str(child.text)
                            continue
                        if child.tag == "restype":
                            key += f" {child.text}"
                            continue
                        interaction_info[child.tag] = child.text

                    tmp_dict[key] = interaction_info
                interactions_out[interaction.tag] = tmp_dict

    except ET.ParseError:
        print(f"⚠️ Failed to parse {xml_path}")

    return bs_residues_out, interactions_out


def identify_sample_ref_position(sequence_file: str) -> Dict[str, Dict[int, int]]:
    from Bio import AlignIO
    from io import StringIO
    import tempfile
    import subprocess

    out: Dict[str, Dict[int, int]] = {}

    # create a temporary file to store alignment result
    aln_path = tempfile.NamedTemporaryFile()

    cmd = ["muscle", "-align", sequence_file, "-output", aln_path.name]
    _ = subprocess.run(cmd, text=True)
    content = ""
    with open(aln_path.name, mode="rb") as f:
        content = f.read().decode("utf-8")

    # parse the alignment file
    msa_record: MultipleSeqAlignment = AlignIO.read(StringIO(content), "fasta")

    # generate position map
    for record in msa_record:
        if record.id == "XP_001348015.1":
            continue  # ignore reference sequence
        sample_seq_count = 1
        map: Dict[int, int] = {}
        for idx, seq in enumerate(record.seq):
            if seq == "-":
                continue
            map[sample_seq_count] = idx + 1
            sample_seq_count += 1
        out[record.id.split(".")[0]] = map

    return out


def compare_and_generate_report(
    interactions: Dict[str, Dict[str, Any]], output_path: str = "plip_comparisim.txt"
):

    pos_map = identify_sample_ref_position("../../data/sequences.fasta")

    for drug in interactions:
        print(f"processing drug {drug}")

        drug_reference_interaction = interactions[drug]["reference"]
        drug_sample_interactions = interactions[drug]["samples"]

        ref_res = drug_reference_interaction["residue"]
        ref_interaction = drug_reference_interaction["interaction"]

        # residue_result: Dict[str, Dict[str,]]

        for sample, sample_interactions in drug_sample_interactions.items():
            if sample not in pos_map.keys():
                logger.warning(f"sample {sample} not in sample map")
                continue

            sample_map = pos_map[sample]
            for residue, residue_interaction in sample_interactions["residue"].items():
                resnr = 0
                try:
                    resnr = int(residue[:-1])
                except Exception as e:
                    logger.error(
                        f"failed to convert residue number {residue} for sample {sample} -> {e}"
                    )
                    continue

                # identify the mapped location on the reference sequence
                if resnr not in sample_map.keys():
                    logger.warning(
                        f"residue number {resnr} not found in sample {sample} residue mapping"
                    )
                    __import__("pprint").pprint(sample_interactions["residue"][residue])
                    __import__("pprint").pprint(ref_res[residue])
                    continue

                ref_map = sample_map[resnr]
                print(
                    f"sample {sample} residue number {resnr} maps to {ref_map} on the reference"
                )
                ref_interaction = ref_res[f"{ref_map}A"]
                for key, value in residue_interaction.items():
                    if value == ref_interaction[key]:
                        print(
                            f"sample {sample} and reference {key} match with value {value}"
                        )
                    else:
                        print(
                            f"sample {sample} and reference {key} do  not match with sample value {value} and reference value {ref_interaction[key]}"
                        )

                break

        break

    # identify interacting residues in samples that are not in reference


def main(plip_path: str = "../../result/docking_result/plip") -> None:
    import glob
    import json

    if not os.path.exists(plip_path):
        logger.error("Invalid file path")
        exit(1)

    plip_path = plip_path.rstrip("/")

    out: Dict[str, Dict[str, Any]] = {}
    drug_names = ["Goserelin", "Indinavir", "MMV019881"]
    for drug in drug_names:
        drug_folders = glob.glob(f"{plip_path}/*{drug}*")
        ref_residue: Dict = {}
        ref_interaction: Dict = {}
        samples: Dict = {}
        for folder in drug_folders:
            xml_path = f"{folder}/report.xml"
            residue, interaction = extract_interactions(xml_path)
            if "4r19" in folder:
                ref_residue = residue
                ref_interaction = interaction
            else:
                sample_name = folder.split("/")[-1].split("_")[0][:-1]
                samples[sample_name] = {"residue": residue, "interaction": interaction}

        reference: Dict = {"residue": ref_residue, "interaction": ref_interaction}
        out[drug] = {"reference": reference, "samples": samples}

    compare_and_generate_report(out)


if __name__ == "__main__":

    args = sys.argv
    if len(args) > 2:
        logger.error("Invalid usage. python process_plip.py [plip_path]")
        exit(1)

    if len(args) == 2:
        plip_path = args[1]
        main(plip_path)
        exit(0)

    main()
