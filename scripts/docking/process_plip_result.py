import os
from re import findall
import xml.etree.ElementTree as ET
import csv
import logging as log
import sys


log.basicConfig(
    level=log.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        log.FileHandler("pcoa.log"),
        log.StreamHandler(sys.stdout),
    ],
)
logger = log.getLogger(__name__)

PLIP_DIR = (
    "../../result/docking_result/plip"  # Folder containing subfolders with report.xml
)
Report_CSV = (
    "../../result/docking_result/plip_comparison_results.csv"  # CSV output file
)


def extract_data_from_report(xml_path):
    """
    Extracts binding site residues and interaction types from a PLIP report.xml
    """
    # NOTE: the right dataset to use here is a dictionary of dictionaries
    # bs_res = {"190A": {"contact": True/False, "min_dist": 3.4}, "180A":{"contact": True/False, "min_dist": 3.4} }
    bs_residues = set()
    bs_residues_2 = {}
    interactions = set()
    interactions_2 = {}

    try:
        tree = ET.parse(xml_path)
        root = tree.getroot()

        for residue in root.findall(".//bs_residue"):
            bs_residues_2[residue.text] = {
                key: value for key, value in enumerate(residue.attrib)
            }
            attrib = residue.attrib

            res = residue.attrib.get("residue", residue.text)
            if res:
                bs_residues.add(res.strip())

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
                interactions_2[interaction.tag] = tmp_dict

            # kind = interaction.attrib.get("type", interaction.text)
            # if kind:
            #    interactions.add(kind.strip())

    except ET.ParseError:
        print(f"⚠️ Failed to parse {xml_path}")

    # log.info(f"bs_residue is {bs_residues}")
    log.info(f"interactions 2 is")
    __import__("pprint").pprint(interactions_2)
    return bs_residues, interactions


def compare_sets(reference, current):
    """
    Compares two sets and returns common, only-in-reference, and only-in-current values
    """
    return {
        "only_in_reference": reference - current,
        "only_in_current": current - reference,
        "common": reference & current,
    }


def main():
    # Step 1: Collect all report.xml paths
    report_paths = []
    for root, dirs, files in os.walk(PLIP_DIR):
        for file in files:
            if file == "report.xml":
                report_paths.append(os.path.join(root, file))

    if not report_paths:
        print("❌ No report.xml files found in 'plip/' directory.")
        return

    # Step 2: Use the first report as reference
    reference_path = report_paths[0]
    reference_name = os.path.basename(os.path.dirname(reference_path))
    ref_bs, ref_int = extract_data_from_report(reference_path)
    return

    print(f"📌 Using '{reference_name}' as reference.\n")

    # Step 3: Prepare CSV file
    with open(Report_CSV, mode="w", newline="") as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(
            [
                "Drug",
                "Common_BS_Residues",
                "Only_in_Ref_BS_Residues",
                "Only_in_Drug_BS_Residues",
                "Common_Interactions",
                "Only_in_Ref_Interactions",
                "Only_in_Drug_Interactions",
            ]
        )

        # Step 4: Compare each drug to reference
        for report in report_paths[1:]:
            drug_name = os.path.basename(os.path.dirname(report))
            bs, inter = extract_data_from_report(report)

            print(f"🧪 Comparing: {drug_name}")

            bs_result = compare_sets(ref_bs, bs)
            int_result = compare_sets(ref_int, inter)

            # Print to terminal
            print("  • Binding Site Residues:")
            print(f"    - Only in reference : {bs_result['only_in_reference']}")
            print(f"    - Only in drug      : {bs_result['only_in_current']}")
            print(f"    - Common            : {bs_result['common']}")

            print("  • Interactions:")
            print(f"    - Only in reference : {int_result['only_in_reference']}")
            print(f"    - Only in drug      : {int_result['only_in_current']}")
            print(f"    - Common            : {int_result['common']}\n")

            # Write to CSV
            writer.writerow(
                [
                    drug_name,
                    ";".join(sorted(bs_result["common"])),
                    ";".join(sorted(bs_result["only_in_reference"])),
                    ";".join(sorted(bs_result["only_in_current"])),
                    ";".join(sorted(int_result["common"])),
                    ";".join(sorted(int_result["only_in_reference"])),
                    ";".join(sorted(int_result["only_in_current"])),
                ]
            )

    print(f"✅ Results written to: {Report_CSV}")


if __name__ == "__main__":
    main()
