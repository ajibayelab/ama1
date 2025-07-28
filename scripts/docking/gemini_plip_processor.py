import logging as log
import sys
import os
import xml.etree.ElementTree as ET
from typing import Dict, List, Any

# Import Biopython modules (ensure biopython is installed: pip install biopython)
from Bio import AlignIO
from io import StringIO
import tempfile
import subprocess
from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord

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


def extract_interactions(
    xml_path: str,
) -> tuple[Dict[str, Dict[str, Any]], Dict[str, List[Dict[str, Any]]]]:
    """
    Extracts binding site residues and all interaction details from a PLIP report.xml.

    Args:
        xml_path (str): Path to the PLIP XML report file.

    Returns:
        tuple[Dict[str, Dict[str, Any]], Dict[str, List[Dict[str, Any]]]]:
            - bs_residues_out: Dictionary of binding site residues.
              Format: { 'RESIDUE_CHAIN': { 'resnr': ..., 'restype': ..., 'chain': ... } }
            - interactions_out: Dictionary of interaction types with lists of their details.
              Format: { 'hydrophobic_contacts': [ { 'resnr': ..., 'restype': ..., 'chain': ..., 'distance': ... }, ... ], ... }
    """
    bs_residues_out = {}
    interactions_out = {
        "hydrophobic_contacts": [],
        "hydrogen_bonds": [],
        "water_bridges": [],
        "salt_bridges": [],
        "pi_stacking": [],
        "pi_cation": [],
        "halogen_bonds": [],
        "metal_complexes": [],
    }

    try:
        tree = ET.parse(xml_path)
        root = tree.getroot()

        # Extract binding site residues
        # PLIP's bs_residue text is like "190A", where 190 is resnr, A is chain
        for residue_node in root.findall(".//bs_residue"):
            res_text = residue_node.text
            if res_text and len(res_text) > 1:
                resnr = res_text[:-1]
                chain = res_text[-1]
                bs_residues_out[f"{resnr}{chain}"] = {
                    "resnr": resnr,
                    "chain": chain,
                    **residue_node.attrib,  # Include other attributes like 'restype', 'contact', 'min_dist'
                }

        # Extract detailed interactions
        # Assuming one binding site per report for simplicity, taking the first one found
        binding_site_node = root.find("bindingsite")
        if binding_site_node is None:
            logger.warning(
                f"No 'bindingsite' found in {xml_path}. Skipping interaction extraction."
            )
            return bs_residues_out, interactions_out

        for interaction_type_tag in interactions_out.keys():
            # PLIP XML uses hyphens, e.g., "hydrogen-bonds"
            plip_tag_name = interaction_type_tag.replace("_", "-")

            for interaction_node in binding_site_node.findall(
                f"interactions/{plip_tag_name}"
            ):
                interaction_details = {}
                for child in interaction_node:
                    # Capture both text and attributes if available
                    if child.text:
                        interaction_details[child.tag] = child.text
                    if child.attrib:
                        for attr_key, attr_val in child.attrib.items():
                            # Avoid overwriting if tag name is also an attribute key
                            if attr_key not in interaction_details:
                                interaction_details[attr_key] = attr_val
                interactions_out[interaction_type_tag].append(interaction_details)

    except ET.ParseError as e:
        logger.error(f"⚠️ Failed to parse {xml_path}: {e}")
    except Exception as e:
        logger.error(
            f"An unexpected error occurred while extracting interactions from {xml_path}: {e}"
        )

    return bs_residues_out, interactions_out


def identify_polymorphic_sites_and_map(
    sequence_file: str, reference_id: str = "XP_001348015.1"
) -> Dict[str, Dict[str, Any]]:
    """
    Performs multiple sequence alignment, identifies polymorphic sites between
    each sample and the reference, and creates a mapping from sample residue
    number to reference residue number.

    Args:
        sequence_file (str): Path to the FASTA file containing reference and sample sequences.
        reference_id (str): The ID of the reference sequence in the FASTA file.

    Returns:
        Dict[str, Dict[str, Any]]: A dictionary where keys are sample IDs.
        Each value is a dictionary containing:
            - 'ref_seq': The full ungapped reference sequence.
            - 'sample_seq': The full ungapped sample sequence.
            - 'polymorphic_sites': { ref_pos: {'ref_aa': str, 'sample_aa': str, 'sample_resnr': int} }
            - 'sample_to_ref_map': { sample_resnr: ref_resnr }
    """
    output_data: Dict[str, Dict[str, Any]] = {}

    # Create a temporary file to store alignment result
    # Use NamedTemporaryFile correctly to ensure it's closed and deleted
    with tempfile.NamedTemporaryFile(
        delete=False, mode="w", encoding="utf-8"
    ) as aln_file:
        aln_path = aln_file.name

    cmd = ["muscle", "-align", sequence_file, "-output", aln_path]
    try:
        logger.info(f"Running MUSCLE alignment: {' '.join(cmd)}")
        subprocess.run(cmd, check=True, text=True, capture_output=True)
    except subprocess.CalledProcessError as e:
        logger.error(f"MUSCLE alignment failed: {e.stderr}")
        if os.path.exists(aln_path):
            os.remove(aln_path)
        return output_data
    except FileNotFoundError:
        logger.error(
            "MUSCLE command not found. Please ensure MUSCLE is installed and in your PATH."
        )
        if os.path.exists(aln_path):
            os.remove(aln_path)
        return output_data
    except Exception as e:
        logger.error(f"An unexpected error occurred during MUSCLE alignment: {e}")
        if os.path.exists(aln_path):
            os.remove(aln_path)
        return output_data

    content = ""
    try:
        with open(aln_path, mode="r", encoding="utf-8") as f:
            content = f.read()
    except Exception as e:
        logger.error(f"Error reading MUSCLE output file {aln_path}: {e}")
        if os.path.exists(aln_path):
            os.remove(aln_path)
        return output_data
    finally:
        if os.path.exists(aln_path):
            os.remove(aln_path)  # Clean up temporary file

    # Parse the alignment file
    msa_record: MultipleSeqAlignment = AlignIO.read(StringIO(content), "fasta")

    # Find the reference sequence record
    ref_record: SeqRecord = None
    for record in msa_record:
        if record.id == reference_id:
            ref_record = record
            break

    if ref_record is None:
        logger.error(
            f"Reference sequence '{reference_id}' not found in {sequence_file}. Cannot proceed with polymorphism identification."
        )
        return output_data

    ungapped_ref_seq = str(ref_record.seq).replace("-", "")

    # Generate position map and identify polymorphic sites for each sample
    for record in msa_record:
        if record.id == reference_id:
            continue  # Ignore reference sequence itself

        sample_id = record.id.split(".")[0]  # Get base ID if it has version like .1
        ungapped_sample_seq = str(record.seq).replace("-", "")

        polymorphic_sites = {}
        sample_to_ref_map = (
            {}
        )  # Maps sample_resnr (1-indexed ungapped) to ref_resnr (1-indexed ungapped)

        current_sample_resnr = 1  # 1-indexed for ungapped sample sequence
        current_ref_resnr = 1  # 1-indexed for ungapped reference sequence

        for i in range(len(record.seq)):  # Iterate through alignment positions
            ref_aa_aligned = ref_record.seq[i]
            sample_aa_aligned = record.seq[i]

            if (
                ref_aa_aligned != "-" and sample_aa_aligned != "-"
            ):  # Both present at this alignment position
                if ref_aa_aligned != sample_aa_aligned:
                    polymorphic_sites[current_ref_resnr] = {
                        "ref_aa": ref_aa_aligned,
                        "sample_aa": sample_aa_aligned,
                        "sample_resnr": current_sample_resnr,  # The residue number in the ungapped sample sequence
                    }
                sample_to_ref_map[current_sample_resnr] = current_ref_resnr
                current_sample_resnr += 1
                current_ref_resnr += 1
            elif (
                ref_aa_aligned == "-" and sample_aa_aligned != "-"
            ):  # Insertion in sample relative to ref
                # This residue exists in sample but not in reference at this alignment point
                # It doesn't have a direct 1:1 mapping to a reference residue, so map to None or a special indicator
                sample_to_ref_map[current_sample_resnr] = (
                    None  # No direct ref mapping for insertion
                )
                current_sample_resnr += 1
            elif (
                ref_aa_aligned != "-" and sample_aa_aligned == "-"
            ):  # Deletion in sample relative to ref
                # This residue exists in reference but is deleted in sample
                # No increment for sample_resnr as it's a deletion
                current_ref_resnr += 1  # Still increment ref_resnr to track position

        output_data[sample_id] = {
            "ref_seq": ungapped_ref_seq,
            "sample_seq": ungapped_sample_seq,
            "polymorphic_sites": polymorphic_sites,
            "sample_to_ref_map": sample_to_ref_map,
        }
    return output_data


def get_interaction_key(
    interaction_details: Dict[str, Any], interaction_type: str
) -> str:
    """
    Generates a unique key for an interaction for comparison.
    Uses 'resnr', 'restype', 'chain', 'lig_resnr', 'lig_resname', 'lig_chain', 'lig_atom', 'resatom'.
    """
    # Ensure all components are strings for consistent key generation
    prot_resnr = str(interaction_details.get("resnr", ""))
    prot_restype = interaction_details.get("restype", "UNK")  # Use UNK for unknown type
    prot_chain = interaction_details.get("chain", "A")  # Default to A if not specified
    prot_atom = interaction_details.get("resatom", "")

    lig_resname = interaction_details.get("lig_resname", "LIG")
    lig_resnr = str(interaction_details.get("lig_resnr", ""))
    lig_chain = interaction_details.get(
        "lig_chain", "L"
    )  # Default to L for ligand chain
    lig_atom = interaction_details.get("lig_atom", "")

    # Combine to form a unique key. Order matters for consistency.
    key_parts = [
        interaction_type,
        prot_resnr,
        prot_restype,
        prot_chain,
        prot_atom,
        lig_resname,
        lig_resnr,
        lig_chain,
        lig_atom,
    ]
    return "_".join(key_parts)


def compare_interaction_profiles(
    ref_interactions: Dict[str, List[Dict[str, Any]]],
    sample_interactions: Dict[str, List[Dict[str, Any]]],
    sample_polymorphism_info: Dict[
        str, Any
    ],  # Contains 'polymorphic_sites' and 'sample_to_ref_map'
) -> Dict[str, Any]:
    """
    Compares interaction profiles between reference and sample.
    Identifies lost, gained, and modified interactions, linking to polymorphic sites.

    Args:
        ref_interactions (Dict[str, List[Dict[str, Any]]]): Parsed interactions for the reference.
        sample_interactions (Dict[str, List[Dict[str, Any]]]): Parsed interactions for the sample.
        sample_polymorphism_info (Dict[str, Any]): Polymorphism details for the current sample.

    Returns:
        Dict[str, Any]: A dictionary containing lists of lost, gained, and modified interactions.
    """
    comparison_results = {
        "lost_interactions": [],
        "gained_interactions": [],
        "modified_interactions": [],
    }

    polymorphic_sites = sample_polymorphism_info.get("polymorphic_sites", {})
    sample_to_ref_map = sample_polymorphism_info.get("sample_to_ref_map", {})

    # Create a set of unique keys for reference interactions for efficient lookup
    ref_interaction_keys_map = {}  # key -> original interaction dict
    for int_type, interactions_list in ref_interactions.items():
        for interaction_detail in interactions_list:
            key = get_interaction_key(interaction_detail, int_type)
            ref_interaction_keys_map[key] = interaction_detail

    # Iterate through sample interactions to find gained and modified interactions
    for int_type, sample_interactions_list in sample_interactions.items():
        for s_interac in sample_interactions_list:
            s_key = get_interaction_key(s_interac, int_type)

            # Get protein residue number from the sample interaction
            s_prot_resnr_str = s_interac.get("resnr")
            s_prot_chain = s_interac.get(
                "chain", "A"
            )  # Default chain to A if not found
            s_prot_restype = s_interac.get("restype", "UNK")

            s_prot_resnr_int = None
            if s_prot_resnr_str and s_prot_resnr_str.isdigit():
                s_prot_resnr_int = int(s_prot_resnr_str)

            # Map sample residue number to reference residue number
            ref_mapped_resnr = None
            if s_prot_resnr_int is not None:
                ref_mapped_resnr = sample_to_ref_map.get(s_prot_resnr_int)

            is_polymorphic_at_ref = False
            polymorphism_info = None
            if ref_mapped_resnr is not None and ref_mapped_resnr in polymorphic_sites:
                is_polymorphic_at_ref = True
                polymorphism_info = polymorphic_sites[ref_mapped_resnr]

            if s_key not in ref_interaction_keys_map:
                # Gained interaction
                detail_str = (
                    f"Gained {int_type.replace('_', ' ')}: Protein residue {s_prot_restype} {s_prot_resnr_str}{s_prot_chain} "
                    f"interacts with ligand {s_interac.get('lig_resname', 'LIG')} {s_interac.get('lig_resnr', '')}{s_interac.get('lig_chain', '')}. "
                )
                if is_polymorphic_at_ref:
                    detail_str += (
                        f"This involves a polymorphic site (Ref: {polymorphism_info['ref_aa']} at {ref_mapped_resnr}, "
                        f"Sample: {polymorphism_info['sample_aa']} at {polymorphism_info['sample_resnr']})."
                    )
                comparison_results["gained_interactions"].append(detail_str)
            else:
                # Potentially modified interaction
                ref_interac = ref_interaction_keys_map[s_key]

                modified = False
                mod_details = []

                # Check distance for relevant interaction types
                if "distance" in ref_interac and "distance" in s_interac:
                    try:
                        ref_dist = float(ref_interac["distance"])
                        s_dist = float(s_interac["distance"])
                        if (
                            abs(ref_dist - s_dist) > 0.1
                        ):  # Threshold for significant distance change (0.1 Angstrom)
                            modified = True
                            mod_details.append(
                                f"Distance changed from {ref_dist:.2f} to {s_dist:.2f} Å."
                            )
                    except ValueError:
                        logger.warning(
                            f"Could not convert distance to float for interaction {s_key}"
                        )

                # Check angle for hydrogen bonds
                if (
                    int_type == "hydrogen_bonds"
                    and "angle" in ref_interac
                    and "angle" in s_interac
                ):
                    try:
                        ref_angle = float(ref_interac["angle"])
                        s_angle = float(s_interac["angle"])
                        if (
                            abs(ref_angle - s_angle) > 5.0
                        ):  # Threshold for significant angle change (5 degrees)
                            modified = True
                            mod_details.append(
                                f"Angle changed from {ref_angle:.2f} to {s_angle:.2f} degrees."
                            )
                    except ValueError:
                        logger.warning(
                            f"Could not convert angle to float for interaction {s_key}"
                        )

                if modified:
                    detail_str = (
                        f"Modified {int_type.replace('_', ' ')}: Protein residue {s_prot_restype} {s_prot_resnr_str}{s_prot_chain} "
                        f"interacts with ligand {s_interac.get('lig_resname', 'LIG')} {s_interac.get('lig_resnr', '')}{s_interac.get('lig_chain', '')}. "
                    )
                    detail_str += " ".join(mod_details)
                    if is_polymorphic_at_ref:
                        detail_str += (
                            f" This involves a polymorphic site (Ref: {polymorphism_info['ref_aa']} at {ref_mapped_resnr}, "
                            f"Sample: {polymorphism_info['sample_aa']} at {polymorphism_info['sample_resnr']})."
                        )
                    comparison_results["modified_interactions"].append(detail_str)

    # Iterate through reference interactions to find lost interactions
    sample_interaction_keys_set = set()
    for s_list in sample_interactions.values():
        for s_interac in s_list:
            sample_interaction_keys_set.add(
                get_interaction_key(s_interac, s_interac.get("type", ""))
            )  # Assuming 'type' is added by get_interaction_key

    for int_type, ref_interactions_list in ref_interactions.items():
        for r_interac in ref_interactions_list:
            r_key = get_interaction_key(r_interac, int_type)
            if r_key not in sample_interaction_keys_set:
                # Lost interaction
                r_prot_resnr_str = r_interac.get("resnr")
                r_prot_chain = r_interac.get("chain", "A")
                r_prot_restype = r_interac.get("restype", "UNK")

                r_prot_resnr_int = None
                if r_prot_resnr_str and r_prot_resnr_str.isdigit():
                    r_prot_resnr_int = int(r_prot_resnr_str)

                is_polymorphic_at_ref = False
                polymorphism_info = None
                if (
                    r_prot_resnr_int is not None
                    and r_prot_resnr_int in polymorphic_sites
                ):
                    is_polymorphic_at_ref = True
                    polymorphism_info = polymorphic_sites[r_prot_resnr_int]

                detail_str = (
                    f"Lost {int_type.replace('_', ' ')}: Protein residue {r_prot_restype} {r_prot_resnr_str}{r_prot_chain} "
                    f"interacted with ligand {r_interac.get('lig_resname', 'LIG')} {r_interac.get('lig_resnr', '')}{r_interac.get('lig_chain', '')}. "
                )
                if is_polymorphic_at_ref:
                    detail_str += (
                        f"This involved a polymorphic site (Ref: {polymorphism_info['ref_aa']} at {r_prot_resnr_int}, "
                        f"Sample: {polymorphism_info['sample_aa']} at {polymorphism_info['sample_resnr']})."
                    )
                comparison_results["lost_interactions"].append(detail_str)
    print("-----------------")
    print("coparism result")
    __import__("pprint").pprint(comparison_results)
    print("-----------------")
    return comparison_results


def compare_and_generate_report(
    interactions_data_by_drug: Dict[str, Dict[str, Any]],
    sequence_file_path: str,
    output_dir: str = "plip_comparison_reports",
):
    """
    Compares PLIP interaction profiles for each drug across reference and samples,
    and generates detailed Markdown reports.
    """
    os.makedirs(output_dir, exist_ok=True)

    # Perform MSA and get polymorphism info once for all samples
    logger.info(
        f"Performing multiple sequence alignment and identifying polymorphic sites from {sequence_file_path}..."
    )
    polymorphism_info_all_samples = identify_polymorphic_sites_and_map(
        sequence_file_path
    )
    logger.info("Polymorphism identification complete.")
    # __import__("pprint").pprint(polymorphism_info_all_samples)

    if not polymorphism_info_all_samples:
        logger.error(
            "No polymorphism information could be generated. Cannot proceed with detailed reports."
        )
        return

    for drug_name, drug_data in interactions_data_by_drug.items():
        logger.info(f"Generating report for drug: {drug_name}")

        ref_plip_interactions = drug_data["reference"]["interaction"]
        ref_bs_residues = drug_data["reference"][
            "residue"
        ]  # Binding site residues from PLIP

        # Check if reference data is empty
        if not ref_plip_interactions and not ref_bs_residues:
            logger.warning(
                f"No PLIP interaction or binding site data found for reference (4R19) with {drug_name}. Skipping comparisons for this drug."
            )
            continue

        with open("polymorphism_info.txt", "w") as f:
            f.write(f"{polymorphism_info_all_samples}")

        for sample_id, sample_data in drug_data["samples"].items():
            logger.info(f"Comparing {sample_id} with reference for {drug_name}...")

            sample_plip_interactions = sample_data["interaction"]
            sample_bs_residues = sample_data["residue"]

            sample_polymorphism_details = polymorphism_info_all_samples.get(sample_id)
            print(sample_polymorphism_details)
            if not sample_polymorphism_details:
                logger.warning(
                    f"No polymorphism information found for sample {sample_id}. Skipping detailed comparison for this sample."
                )
                continue

            # Perform the detailed interaction comparison
            comparison_results = compare_interaction_profiles(
                ref_plip_interactions,
                sample_plip_interactions,
                sample_polymorphism_details,
            )
            break

            # --- Generate the Markdown Report ---
            report_filename = os.path.join(
                output_dir, f"{drug_name}_{sample_id}_vs_4R19_PLIP_Report.md"
            )
            with open(report_filename, "w", encoding="utf-8") as f:
                f.write(
                    f"# PLIP Interaction Comparison Report: {drug_name} - {sample_id} vs 4R19\n\n"
                )
                f.write(
                    "This report details the differences in protein-ligand interactions between the reference AMA1 (4R19) and a polymorphic sample, focusing on the impact of sequence variations.\n\n"
                )

                f.write("## 1. Polymorphic Residues\n\n")
                polymorphic_sites = sample_polymorphism_details["polymorphic_sites"]
                if polymorphic_sites:
                    f.write(
                        f"The following residues are polymorphic in **{sample_id}** compared to **4R19** (Reference position: (Reference AA, Sample AA) [Sample position]):\n\n"
                    )
                    for ref_pos in sorted(polymorphic_sites.keys()):
                        var_info = polymorphic_sites[ref_pos]
                        f.write(
                            f"- Position {ref_pos}: ({var_info['ref_aa']} -> {var_info['sample_aa']}) [Sample Pos: {var_info['sample_resnr']}]\n"
                        )
                else:
                    f.write(
                        f"No polymorphic residues detected in **{sample_id}** compared to **4R19** based on sequence alignment.\n"
                    )
                f.write("\n")

                f.write("## 2. Binding Site Residue Comparison\n\n")
                f.write(
                    "This section compares the residues identified by PLIP as part of the binding site.\n\n"
                )

                # Identify common, reference-only, and sample-only binding site residues
                ref_bs_keys = set(ref_bs_residues.keys())
                sample_bs_keys = set(sample_bs_residues.keys())

                common_bs = ref_bs_keys.intersection(sample_bs_keys)
                ref_only_bs = ref_bs_keys.difference(sample_bs_keys)
                sample_only_bs = sample_bs_keys.difference(ref_bs_keys)

                if common_bs:
                    f.write("### Common Binding Site Residues:\n")
                    for res_key in sorted(list(common_bs)):
                        ref_res_info = ref_bs_residues.get(res_key, {})
                        sample_res_info = sample_bs_residues.get(res_key, {})
                        f.write(
                            f"- {res_key} (Type: {ref_res_info.get('restype', 'N/A')}, Contact: {ref_res_info.get('contact', 'N/A')} -> {sample_res_info.get('contact', 'N/A')}, Min Dist: {ref_res_info.get('min_dist', 'N/A')} -> {sample_res_info.get('min_dist', 'N/A')})\n"
                        )

                if ref_only_bs:
                    f.write(
                        "\n### Binding Site Residues Present Only in Reference (4R19):\n"
                    )
                    for res_key in sorted(list(ref_only_bs)):
                        ref_res_info = ref_bs_residues.get(res_key, {})
                        f.write(
                            f"- {res_key} (Type: {ref_res_info.get('restype', 'N/A')}, Contact: {ref_res_info.get('contact', 'N/A')}, Min Dist: {ref_res_info.get('min_dist', 'N/A')})\n"
                        )

                if sample_only_bs:
                    f.write("\n### Binding Site Residues Present Only in Sample:\n")
                    for res_key in sorted(list(sample_only_bs)):
                        sample_res_info = sample_bs_residues.get(res_key, {})
                        f.write(
                            f"- {res_key} (Type: {sample_res_info.get('restype', 'N/A')}, Contact: {sample_res_info.get('contact', 'N/A')}, Min Dist: {sample_res_info.get('min_dist', 'N/A')})\n"
                        )
                f.write("\n")

                f.write("## 3. Detailed Interaction Differences\n\n")

                if comparison_results["lost_interactions"]:
                    f.write(
                        "### Lost Interactions (Present in Reference, Absent in Sample):\n"
                    )
                    for interaction_desc in comparison_results["lost_interactions"]:
                        f.write(f"- {interaction_desc}\n")
                else:
                    f.write("### No Interactions Lost.\n")
                f.write("\n")

                if comparison_results["gained_interactions"]:
                    f.write(
                        "### Gained Interactions (Absent in Reference, Present in Sample):\n"
                    )
                    for interaction_desc in comparison_results["gained_interactions"]:
                        f.write(f"- {interaction_desc}\n")
                else:
                    f.write("### No Interactions Gained.\n")
                f.write("\n")

                if comparison_results["modified_interactions"]:
                    f.write(
                        "### Modified Interactions (Present in both, but properties changed):\n"
                    )
                    for interaction_desc in comparison_results["modified_interactions"]:
                        f.write(f"- {interaction_desc}\n")
                else:
                    f.write(
                        "### No Interactions Modified (within defined thresholds).\n"
                    )
                f.write("\n")

                f.write("## 4. Summary of Interaction Counts\n\n")
                f.write(
                    "| Interaction Type     | Reference (4R19) Count | Sample ({}) Count |\n".format(
                        sample_id
                    )
                )
                f.write(
                    "|----------------------|------------------------|--------------------|\n"
                )
                all_interaction_types = sorted(
                    list(
                        set(ref_plip_interactions.keys())
                        | set(sample_plip_interactions.keys())
                    )
                )
                for int_type in all_interaction_types:
                    ref_count = len(ref_plip_interactions.get(int_type, []))
                    sample_count = len(sample_plip_interactions.get(int_type, []))
                    f.write(
                        f"| {int_type.replace('_', ' ').title():<20} | {ref_count:<22} | {sample_count:<18} |\n"
                    )
                f.write("\n")

                f.write("## 5. Potential Impact on Druggability\n\n")
                f.write(
                    "Based on the observed interaction differences, consider the following:\n"
                )
                f.write(
                    "-   **Disruption of Key Binding Interactions:** If lost or modified interactions involve residues critical for ligand binding (especially those in known AMA1 binding pockets like the hydrophobic cleft), this could reduce drug affinity and efficacy. Pay close attention to interactions involving polymorphic sites.\n"
                )
                f.write(
                    "-   **Steric Clashes/New Interactions:** Gained interactions or changes in residue side chains (due to polymorphism) might introduce steric clashes or alter the pocket shape, hindering ligand binding.\n"
                )
                f.write(
                    "-   **Conserved vs. Polymorphic Regions:** Are the changes primarily in highly conserved regions (more concerning for broad-spectrum drugs) or highly polymorphic regions (expected variation, potentially requiring multi-target drugs)?\n"
                )
                f.write(
                    '-   **Example Interpretation:** *"The loss of the hydrogen bond at Ref_Pos_X (polymorphic site) in Sample_Y suggests a reduced binding affinity for {drug_name}, potentially impacting its druggability against this variant."*\n'
                )
                f.write("\n")

                f.write("## 6. Potential Impact on Immunogenicity\n\n")
                f.write(
                    "Based on the observed interaction differences and polymorphism, consider the following:\n"
                )
                f.write(
                    "-   **Epitope Alteration:** If polymorphic residues are part of known antibody epitopes, changes in their surface interactions (hydrophobic contacts, H-bonds, salt bridges) could lead to immune evasion. Lost interactions with specific antibody-mimicking ligands would be a strong indicator.\n"
                )
                f.write(
                    "-   **Surface Accessibility:** How do changes in interactions affect the overall surface properties and accessibility of potential antibody binding sites?\n"
                )
                f.write(
                    "-   **New Epitopes:** Gained interactions might indicate the formation of novel epitopes, which could either be beneficial (if recognized by a broad immune response) or detrimental (if they distract the immune response).\n"
                )
                f.write(
                    '-   **Example Interpretation:** *"The modification of hydrophobic contacts around Ref_Pos_Z (polymorphic site) in Sample_Y suggests an alteration in a key surface epitope, potentially leading to reduced recognition by existing AMA1 antibodies and contributing to immune escape."*\n'
                )
                f.write("\n")

                f.write("--- End of Report ---\n")
            logger.info(f"Report saved to {report_filename}")


def main(
    plip_path: str = "../../result/docking_result/plip",
    sequence_file: str = "../../data/sequences.fasta",
) -> None:
    """
    Main function to orchestrate PLIP report processing and comparison.
    """
    import glob

    if not os.path.exists(plip_path):
        logger.error(f"PLIP results path not found: {plip_path}")
        sys.exit(1)
    if not os.path.exists(sequence_file):
        logger.error(f"Sequence file not found: {sequence_file}")
        sys.exit(1)

    plip_path = plip_path.rstrip("/")

    # Dictionary to store all extracted PLIP data, organized by drug and then reference/samples
    all_drugs_data: Dict[str, Dict[str, Any]] = {}

    # Assuming drug names are consistent with folder naming and PLIP reports
    # You might need to adjust this list based on your actual drug names/ligands
    drug_names = ["Goserelin", "Indinavir", "MMV019881"]  # Example drug names

    for drug in drug_names:
        # Find all folders related to the current drug (e.g., "sample1_Goserelin", "4r19_Goserelin")
        drug_folders = glob.glob(f"{plip_path}/*{drug}*")
        if not drug_folders:
            logger.warning(
                f"No PLIP folders found for drug: {drug} in {plip_path}. Skipping."
            )
            continue

        ref_bs_residues: Dict = {}
        ref_interactions: Dict = {}
        samples_data: Dict = (
            {}
        )  # Stores {sample_id: {'residue': ..., 'interaction': ...}}

        for folder in drug_folders:
            xml_path = os.path.join(folder, "report.xml")
            if not os.path.exists(xml_path):
                logger.warning(
                    f"PLIP report.xml not found in {folder}. Skipping processing for this folder."
                )
                continue

            # Extract interactions from the current XML file
            bs_residues, interactions = extract_interactions(xml_path)

            # Identify reference (4R19) based on folder name
            if (
                "4r19" in os.path.basename(folder).lower()
            ):  # Case-insensitive check on folder name
                ref_bs_residues = bs_residues
                ref_interactions = interactions
            else:
                # Extract sample name from folder (e.g., "sample1" from "sample1_Goserelin_...")
                # Adjust this parsing based on your actual folder naming convention
                folder_name_parts = os.path.basename(folder).split("_")
                if folder_name_parts and folder_name_parts[0]:
                    sample_name = folder_name_parts[0]
                    samples_data[sample_name] = {
                        "residue": bs_residues,
                        "interaction": interactions,
                    }
                else:
                    logger.warning(
                        f"Could not parse sample name from folder: {folder}. Skipping."
                    )

        if not ref_bs_residues and not ref_interactions:
            logger.error(
                f"Reference (4R19) PLIP data not found for drug: {drug}. Cannot perform comparison for this drug."
            )
            continue

        # Store the collected data for the current drug
        all_drugs_data[drug] = {
            "reference": {"residue": ref_bs_residues, "interaction": ref_interactions},
            "samples": samples_data,
        }

    # After collecting all data, perform the comparison and generate reports
    compare_and_generate_report(all_drugs_data, sequence_file)


if __name__ == "__main__":
    args = sys.argv
    # Default paths
    plip_path_arg = "../../result/docking_result/plip"
    sequence_file_arg = "../../data/sequences.fasta"

    # Allow user to specify paths via command-line arguments
    if len(args) == 2:
        plip_path_arg = args[1]
    elif len(args) == 3:
        plip_path_arg = args[1]
        sequence_file_arg = args[2]
    elif len(args) > 3:
        logger.error(
            "Invalid usage. Usage: python process_plip.py [plip_results_path] [sequence_fasta_path]"
        )
        sys.exit(1)

    main(plip_path_arg, sequence_file_arg)
    sys.exit(0)  # Explicitly exit after main completes
