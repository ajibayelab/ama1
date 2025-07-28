# NOTE: Proteins
# ATCG.....TCG -> GN....C -> Protein
# AMA1; plasmodium falciparum.
#
from enum import unique
import logging as log
import sys
import os
import xml.etree.ElementTree as ET
from typing import Dict, List, Any, Optional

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

HYDROPHOBIC_INTERACTION = "hydrophobic_interactions"
HYDROGEN_BOND = "hydrogen_bonds"
WATER_BRIDGE = "water_bridges"
SALT_BRIDGE = "salt_bridges"
PI_STACK = "pi_stacks"
PI_CATION = "pi_cation_interactions"
HALOGEN = "halogen_bonds"
METAL_COMPLEX = "metal_complexes"


def extract_interactions(xml_path: str):
    """
    Extracts binding site residue information and interaction details from an XML file.

    This function parses an XML file expected to contain structural biology data,
    specifically details about a binding site and the interactions occurring within it.
    It extracts attributes of binding site residues and detailed information about
    different types of interactions (e.g., hydrophobic, hydrogen bonds).

    Args:
        xml_path (str): The path to the XML file to be parsed.

    Returns:
        tuple[dict, dict]: A tuple containing two dictionaries:
            - bs_residues_out (dict): A dictionary where keys are residue identifiers
              (e.g., "190A") and values are dictionaries of their attributes
              (e.g., {"contact": "True", "min_dist": "3.4"}).
            - interactions_out (dict): A dictionary where keys are interaction types
              (e.g., "hydrophobic", "hydrogen_bond") and values are dictionaries.
              These inner dictionaries have keys formatted as "resnr restype"
              (e.g., "190A LYS") and values are dictionaries containing detailed
              information about that specific interaction (e.g., {"distance": "3.2", ...}).

    Raises:
        ET.ParseError: If the provided xml_path does not point to a well-formed XML file.
                       (This is caught internally and a message is printed to stderr).
    """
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
    """
    Identifies the mapping between sample sequence positions and their corresponding
    positions in a multiple sequence alignment (MSA) against a reference sequence.

    This function takes a FASTA file containing multiple sequences, performs a
    multiple sequence alignment using the 'muscle' tool, and then generates a
    position mapping for each sample sequence relative to the alignment.
    The reference sequence 'XP_001348015.1' is ignored in the output mapping.

    Args:
        sequence_file (str): The path to the input FASTA file containing sequences
                             to be aligned.

    Returns:
        Dict[str, Dict[int, int]]: A dictionary where:
            - Keys are the IDs of the sample sequences (e.g., "sample_id" from "sample_id.version").
            - Values are dictionaries mapping original 1-based sample sequence positions
              to their corresponding 1-based positions in the multiple sequence alignment.
              Gaps in the sample sequence are not included in the mapping keys.

    Example:
        If a sample sequence "ABC-DE" aligns as "ABC-DE" and its original sequence is "ABCDE",
        and the alignment position for 'A' is 1, 'B' is 2, 'C' is 3, '-' is 4, 'D' is 5, 'E' is 6:
        The mapping for this sample would be: {1: 1, 2: 2, 3: 3, 4: 5, 5: 6}
        (where 1,2,3,4,5 are sample sequence positions and 1,2,3,5,6 are alignment positions).

    Raises:
        FileNotFoundError: If the `sequence_file` does not exist.
        subprocess.CalledProcessError: If the 'muscle' command fails.
        Exception: For other errors during file processing or alignment parsing.
    """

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
    from openpyxl import Workbook

    wb = Workbook()
    pos_map = identify_sample_ref_position("../../data/sequences.fasta")

    for drug in interactions:
        ws = wb.create_sheet(f"{drug}_interaction")
        ws["A1"] = "Sample"
        ws["B1"] = "Reference Unique Residue"
        ws["C1"] = "Sample Unique Residue"
        ws["D1"] = "Common Residues"
        ws["E1"] = "Identity Change"
        ws["F1"] = "Contact Change"
        ws["G1"] = "Distance Change"
        ws["H1"] = "Sample Unique Hydrophobic Interactions"
        ws["I1"] = "Reference Unique Hydrophobic Interactions"
        ws["J1"] = "Common Hydrophobic Interactions"
        ws["K1"] = "Sample Unique Hydrogen Interactions"
        ws["L1"] = "Reference Unique Hydrogen Interactions"
        ws["M1"] = "Common Hydrogen Interactions"

        # Water Bridges
        ws["Q1"] = "Sample Unique Water Bridges"
        ws["R1"] = "Reference Unique Water Bridges"
        ws["S1"] = "Common Water Bridges"

        # Salt Bridges
        ws["T1"] = "Sample Unique Salt Bridges"
        ws["U1"] = "Reference Unique Salt Bridges"
        ws["V1"] = "Common Salt Bridges"

        # Pi Stacks
        ws["W1"] = "Sample Unique Pi Stacks"
        ws["X1"] = "Reference Unique Pi Stacks"
        ws["Y1"] = "Common Pi Stacks"

        # Pi Cation Interactions
        ws["Z1"] = "Sample Unique Pi Cation Interactions"
        ws["AA1"] = "Reference Unique Pi Cation Interactions"
        ws["AB1"] = "Common Pi Cation Interactions"

        # Halogen Bonds
        ws["AC1"] = "Sample Unique Halogen Bonds"
        ws["AD1"] = "Reference Unique Halogen Bonds"
        ws["AE1"] = "Common Halogen Bonds"

        # Metal Complexes
        ws["AF1"] = "Sample Unique Metal Complexes"
        ws["AG1"] = "Reference Unique Metal Complexes"
        ws["AH1"] = "Common Metal Complexes"
        ws["AI1"] = "Binding affinity"
        print(f"processing drug {drug}")

        drug_reference_interaction = interactions[drug]["reference"]
        drug_sample_interactions = interactions[drug]["samples"]

        reference_residues = drug_reference_interaction["residue"]
        reference_interactions = drug_reference_interaction["interaction"]

        reference_hydrophobic = reference_interactions[HYDROPHOBIC_INTERACTION]
        reference_hydrophobic_residues = sorted(
            [int(residue.split(" ")[0]) for residue in reference_hydrophobic.keys()]
        )
        reference_hydrogen = reference_interactions[HYDROGEN_BOND]
        reference_hydrogen_residues = sorted(
            [int(residue.split(" ")[0]) for residue in reference_hydrogen.keys()]
        )
        reference_water_bridge = reference_interactions[WATER_BRIDGE]
        reference_water_bridge_residues = sorted(
            [int(residue.split(" ")[0]) for residue in reference_water_bridge.keys()]
        )
        reference_salt_bridge = reference_interactions[SALT_BRIDGE]
        reference_salt_bridge_residues = sorted(
            [int(residue.split(" ")[0]) for residue in reference_salt_bridge.keys()]
        )
        reference_pi_stack = reference_interactions[PI_STACK]
        reference_pi_stack_residues = sorted(
            [int(residue.split(" ")[0]) for residue in reference_pi_stack.keys()]
        )
        reference_pi_cation = reference_interactions[PI_CATION]
        reference_pi_cation_residues = sorted(
            [int(residue.split(" ")[0]) for residue in reference_pi_cation.keys()]
        )
        reference_halogen = reference_interactions[HALOGEN]
        reference_halogen_residues = sorted(
            [int(residue.split(" ")[0]) for residue in reference_halogen.keys()]
        )
        reference_metal = reference_interactions[METAL_COMPLEX]
        reference_metal_residues = sorted(
            [int(residue.split(" ")[0]) for residue in reference_metal.keys()]
        )

        # Create an array of the interacting residues on the reference sequence
        reference_residues_array = sorted(
            [int(residue[:-1]) for residue in reference_residues]
        )

        sheet_index = 2
        for sample, sample_plip_result in drug_sample_interactions.items():
            ws[f"A{sheet_index}"] = sample
            if sample not in pos_map.keys():
                logger.warning(f"sample {sample} not in sample map")
                continue
            sample_pos_map = pos_map[sample]
            sample_interactions = sample_plip_result["interaction"]

            sample_hydrophobic = sample_interactions[HYDROPHOBIC_INTERACTION]
            sample_hydrophobic_residues = sorted(
                [
                    sample_pos_map[int(residue.split(" ")[0])]
                    for residue in sample_hydrophobic.keys()
                    if int(residue.split(" ")[0]) in sample_pos_map.keys()
                ]
            )
            print(f"hydrophobic reference {reference_hydrophobic_residues}")
            print(f"hydrophobic sample {sample_hydrophobic_residues}")
            sample_hydrogen = sample_interactions[HYDROGEN_BOND]
            sample_hydrogen_residues = sorted(
                [
                    sample_pos_map[int(residue.split(" ")[0])]
                    for residue in sample_hydrogen.keys()
                    if int(residue.split(" ")[0]) in sample_pos_map.keys()
                ]
            )
            sample_water_bridge = sample_interactions[WATER_BRIDGE]
            sample_water_bridge_residues = sorted(
                [
                    sample_pos_map[int(residue.split(" ")[0])]
                    for residue in sample_water_bridge.keys()
                    if int(residue.split(" ")[0]) in sample_pos_map.keys()
                ]
            )
            sample_salt_bridge = sample_interactions[SALT_BRIDGE]
            sample_salt_bridge_residues = sorted(
                [
                    sample_pos_map[int(residue.split(" ")[0])]
                    for residue in sample_salt_bridge.keys()
                    if int(residue.split(" ")[0]) in sample_pos_map.keys()
                ]
            )
            sample_pi_stack = sample_interactions[PI_STACK]
            sample_pi_stack_residues = sorted(
                [
                    sample_pos_map[int(residue.split(" ")[0])]
                    for residue in sample_pi_stack.keys()
                    if int(residue.split(" ")[0]) in sample_pos_map.keys()
                ]
            )
            sample_pi_cation = sample_interactions[PI_CATION]
            sample_pi_cation_residues = sorted(
                [
                    sample_pos_map[int(residue.split(" ")[0])]
                    for residue in sample_pi_cation.keys()
                    if int(residue.split(" ")[0]) in sample_pos_map.keys()
                ]
            )
            sample_halogen = sample_interactions[HALOGEN]
            sample_halogen_residues = sorted(
                [
                    sample_pos_map[int(residue.split(" ")[0])]
                    for residue in sample_halogen.keys()
                    if int(residue.split(" ")[0]) in sample_pos_map.keys()
                ]
            )
            sample_metal = sample_interactions[METAL_COMPLEX]
            sample_metal_residues = sorted(
                [
                    sample_pos_map[int(residue.split(" ")[0])]
                    for residue in sample_metal.keys()
                    if int(residue.split(" ")[0]) in sample_pos_map.keys()
                ]
            )

            sample_residues_array = sorted(
                [
                    sample_pos_map[int(residue[:-1])]
                    for residue in sample_plip_result["residue"].keys()
                    if int(residue[:-1]) in sample_pos_map.keys()
                ]
            )

            unique_to_reference = list(
                set(reference_residues_array) - set(sample_residues_array)
            )
            ws[f"B{sheet_index}"] = ", ".join([str(x) for x in unique_to_reference])

            unique_to_sample = list(
                set(sample_residues_array) - set(reference_residues_array)
            )
            ws[f"C{sheet_index}"] = ", ".join([str(x) for x in unique_to_sample])

            hydrophobic_unique_to_sample = list(
                set(sample_hydrophobic_residues) - set(reference_hydrophobic_residues)
            )
            ws[f"H{sheet_index}"] = ", ".join(
                [
                    f"{x}(dist - {sample_interactions[HYDROPHOBIC_INTERACTION][_get_interaction_detail_from_residue_number(sample_interactions[HYDROPHOBIC_INTERACTION], _get_dict_key_from_value(sample_pos_map, x))]['dist']})"
                    for x in hydrophobic_unique_to_sample
                ]
            )

            hydrophobic_unique_to_reference = list(
                set(reference_hydrophobic_residues) - set(sample_hydrophobic_residues)
            )
            ws[f"I{sheet_index}"] = ", ".join(
                [
                    f"{x}(dist - {reference_interactions[HYDROPHOBIC_INTERACTION][_get_interaction_detail_from_residue_number(reference_interactions[HYDROPHOBIC_INTERACTION], x)]['dist']}"
                    for x in hydrophobic_unique_to_reference
                ]
            )

            hydrophobic_common = list(
                set(reference_hydrophobic_residues).intersection(
                    set(sample_hydrophobic_residues)
                )
            )
            print(f"hydrophobic common {hydrophobic_common}")
            ws[f"J{sheet_index}"] = ", ".join(
                [
                    f"{x}(dist - {reference_interactions[HYDROPHOBIC_INTERACTION][_get_interaction_detail_from_residue_number(reference_interactions[HYDROPHOBIC_INTERACTION], x)]['dist']} / {sample_interactions[HYDROPHOBIC_INTERACTION][_get_interaction_detail_from_residue_number(sample_interactions[HYDROPHOBIC_INTERACTION], _get_dict_key_from_value(sample_pos_map, x))]['dist']})"
                    for x in hydrophobic_common
                ]
            )

            hydrogen_unique_to_sample = list(
                set(sample_hydrogen_residues) - set(reference_hydrogen_residues)
            )
            ws[f"K{sheet_index}"] = ", ".join(
                [
                    f"{x}({_get_hydrogen_information(x, sample_interactions[HYDROGEN_BOND], sample_pos_map)})"
                    for x in hydrogen_unique_to_sample
                ]
            )

            hydrogen_unique_to_reference = list(
                set(reference_hydrogen_residues) - set(sample_hydrogen_residues)
            )
            ws[f"L{sheet_index}"] = ", ".join(
                [
                    f"{x}({_get_hydrogen_information(x, reference_interactions[HYDROGEN_BOND])})"
                    for x in hydrogen_unique_to_reference
                ]
            )

            hydrogen_common = list(
                set(reference_hydrogen_residues).intersection(
                    set(sample_hydrogen_residues)
                )
            )
            ws[f"M{sheet_index}"] = ", ".join(
                [
                    f"{x}({_get_hydrogen_information(x, sample_interactions[HYDROGEN_BOND], sample_pos_map)} / {_get_hydrogen_information(x, reference_interactions[HYDROGEN_BOND])})"
                    for x in hydrogen_common
                ]
            )

            water_bridge_unique_to_sample = list(
                set(sample_water_bridge_residues) - set(reference_water_bridge_residues)
            )
            ws[f"Q{sheet_index}"] = ", ".join(
                [str(x) for x in water_bridge_unique_to_sample]
            )

            water_bridge_unique_to_reference = list(
                set(reference_water_bridge_residues) - set(sample_water_bridge_residues)
            )
            ws[f"R{sheet_index}"] = ", ".join(
                [str(x) for x in water_bridge_unique_to_reference]
            )

            water_bridge_common = list(
                set(reference_water_bridge_residues).intersection(
                    set(sample_water_bridge_residues)
                )
            )
            ws[f"S{sheet_index}"] = ", ".join([str(x) for x in water_bridge_common])

            salt_bridge_unique_to_sample = list(
                set(sample_salt_bridge_residues) - set(reference_salt_bridge_residues)
            )
            ws[f"T{sheet_index}"] = ", ".join(
                [str(x) for x in salt_bridge_unique_to_sample]
            )

            salt_bridge_unique_to_reference = list(
                set(reference_salt_bridge_residues) - set(sample_salt_bridge_residues)
            )
            ws[f"U{sheet_index}"] = ", ".join(
                [str(x) for x in salt_bridge_unique_to_reference]
            )

            salt_bridge_common = list(
                set(reference_salt_bridge_residues).intersection(
                    set(sample_salt_bridge_residues)
                )
            )
            ws[f"V{sheet_index}"] = ", ".join([str(x) for x in salt_bridge_common])

            pi_stack_unique_to_sample = list(
                set(sample_pi_stack_residues) - set(reference_pi_stack_residues)
            )
            ws[f"W{sheet_index}"] = ", ".join(
                [str(x) for x in pi_stack_unique_to_sample]
            )

            pi_stack_unique_to_reference = list(
                set(reference_pi_stack_residues) - set(sample_pi_stack_residues)
            )
            ws[f"X{sheet_index}"] = ", ".join(
                [str(x) for x in pi_stack_unique_to_reference]
            )

            pi_stack_common = list(
                set(reference_pi_stack_residues).intersection(
                    set(sample_pi_stack_residues)
                )
            )
            ws[f"Y{sheet_index}"] = ", ".join([str(x) for x in pi_stack_common])

            pi_cation_unique_to_sample = list(
                set(sample_pi_cation_residues) - set(reference_pi_cation_residues)
            )
            ws[f"Z{sheet_index}"] = ", ".join(
                [str(x) for x in pi_cation_unique_to_sample]
            )

            pi_cation_unique_to_reference = list(
                set(reference_pi_cation_residues) - set(sample_pi_cation_residues)
            )
            ws[f"AA{sheet_index}"] = ", ".join(
                [str(x) for x in pi_cation_unique_to_reference]
            )

            pi_cation_common = list(
                set(reference_pi_cation_residues).intersection(
                    set(sample_pi_cation_residues)
                )
            )
            ws[f"AB{sheet_index}"] = ", ".join([str(x) for x in pi_cation_common])

            halogen_unique_to_sample = list(
                set(sample_halogen_residues) - set(reference_halogen_residues)
            )
            ws[f"AC{sheet_index}"] = ", ".join(
                [str(x) for x in halogen_unique_to_sample]
            )

            halogen_unique_to_reference = list(
                set(reference_halogen_residues) - set(sample_halogen_residues)
            )
            ws[f"AD{sheet_index}"] = ", ".join(
                [str(x) for x in halogen_unique_to_reference]
            )

            halogen_common = list(
                set(reference_halogen_residues).intersection(
                    set(sample_halogen_residues)
                )
            )
            ws[f"AE{sheet_index}"] = ", ".join([str(x) for x in halogen_common])

            metal_unique_to_sample = list(
                set(sample_metal_residues) - set(reference_metal_residues)
            )
            ws[f"AF{sheet_index}"] = ", ".join([str(x) for x in metal_unique_to_sample])

            metal_unique_to_reference = list(
                set(reference_metal_residues) - set(sample_metal_residues)
            )
            ws[f"AG{sheet_index}"] = ", ".join(
                [str(x) for x in metal_unique_to_reference]
            )

            metal_common = list(
                set(reference_metal_residues).intersection(set(sample_metal_residues))
            )
            ws[f"AH{sheet_index}"] = ", ".join([str(x) for x in metal_common])

            ws[f"AI{sheet_index}"] = read_binding_affinity(sample, drug)

            common_residues = sorted(
                list(
                    set(reference_residues_array).intersection(
                        set(sample_residues_array)
                    )
                )
            )
            if len(common_residues) > 0:
                ws.merge_cells(f"A{sheet_index}:A{sheet_index+len(common_residues)-1}")

            for i in range(len(common_residues)):
                ws[f"D{sheet_index}"] = common_residues[i]
                ref_attributte = reference_residues[f"{common_residues[i]}A"]
                sample_attribute = sample_plip_result["residue"][
                    f"{_get_dict_key_from_value(sample_pos_map, common_residues[i])}A"
                ]
                ws[f"E{sheet_index}"] = "-"
                ws[f"F{sheet_index}"] = "-"
                ws[f"G{sheet_index}"] = "-"

                if ref_attributte["contact"] != sample_attribute["contact"]:
                    ws[f"F{sheet_index}"] = (
                        f"{ref_attributte['contact']} / {sample_attribute['contact']}"
                    )

                if ref_attributte["min_dist"] != sample_attribute["min_dist"]:
                    ws[f"G{sheet_index}"] = (
                        f"{ref_attributte['min_dist']} / {sample_attribute['min_dist']}"
                    )

                if ref_attributte["aa"] != sample_attribute["aa"]:
                    ws[f"E{sheet_index}"] = (
                        f"{ref_attributte['aa']} / {sample_attribute['aa']}"
                    )

                sheet_index += 1

    wb.save("comparism.xlsx")


def _get_dict_key_from_value(d: Dict, k_value):
    return next((key for key, value in d.items() if k_value == value), 0)


def _get_interaction_detail_from_residue_number(d: Dict, resnr: int):
    print(d.keys())
    print(resnr)
    return next((key for key in d.keys() if int(key.split(" ")[0]) == resnr), None)


def _get_hydrogen_information(x, interaction: Dict, sample_pos: Optional[Dict] = None):
    if sample_pos is not None:
        x = _get_dict_key_from_value(sample_pos, x)
    interaction_detail = interaction[
        _get_interaction_detail_from_residue_number(interaction, x)
    ]
    return f"dist_ha {interaction_detail['dist_h-a']}; dist_da {interaction_detail['dist_d-a']}; don_angle {interaction_detail['don_angle']}; side_chain {interaction_detail['sidechain']}; donor_type {interaction_detail['donortype']}; acceptor_type {interaction_detail['acceptortype']}; protisdon {interaction_detail['protisdon']}"


def read_binding_affinity(sample_id: str, drug: str) -> str:
    "../../result/docking_result/poses/4r19_Goserelin.pdbqt_logs.txt"
    path = f"../../result/docking_result/poses/{sample_id}1_{drug}.pdbqt_logs.txt"
    print("path is ", path)
    with open(path, "r") as f:
        lines = f.readlines()[38].strip().split()
        print("line is", lines)
        return lines[1]


def main(plip_path: str = "../../result/docking_result/plip") -> None:
    import glob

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
