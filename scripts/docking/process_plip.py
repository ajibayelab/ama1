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
from typing import Dict, List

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
            # TODO: fix
            bs_residues_out[residue.text] = {
                key: value for key, value in enumerate(residue.attrib)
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


def main(plip_path: str = "../../result/docking_result/plip"):
    import glob
    import json

    if not os.path.exists(plip_path):
        logger.error("Invalid file path")
        exit(1)

    plip_path = plip_path.rstrip("/")

    drug_names = ["Goserelin", "Indinavir", "MMV019881"]
    for drug in drug_names:
        drug_folders = glob.glob(f"{plip_path}/*{drug}*")
        ref_residue: Dict = {}
        ref_interaction: Dict = {}
        samples: List[Dict] = []
        for folder in drug_folders:
            xml_path = f"{folder}/report.xml"
            residue, interaction = extract_interactions(xml_path)
            if "4r19" in folder:
                ref_residue = residue
                ref_interaction = interaction
            else:
                sample_name = folder.split("/")[-1].split("_")[0]
                sample_dict = {
                    sample_name: {"residue": residue, "interaction": interaction}
                }
                samples.append(sample_dict)

        with open("information_test.txt", "w") as f:
            f.write("residue information\n")
            f.write(json.dumps(ref_residue))
            f.write("\n")
            f.write(json.dumps(ref_interaction))

            f.write("\n")
            f.write("sample information\n")
            f.write(json.dumps(samples))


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
