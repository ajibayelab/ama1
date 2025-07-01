import logging
import sys
from pathlib import Path
import subprocess
from typing import Literal
import MDAnalysis as mda
import prolif as plf
from rdkit import Chem
from openbabel import pybel


from pymol import cmd
from plip.structure.preparation import PDBComplex

# setup logger
logger = logging.getLogger(__name__)
logger.setLevel(logging.INFO)
handler = logging.StreamHandler()
logger.addHandler(handler)


def base_name(file_name: str) -> str:
    """
    base_name returns the file name without the extension.
    This would be really useful for retrieving protein or
    ligand name from the file name; This assumes that the
    file name is the name of the receptor or ligand
    """
    return Path(file_name).stem


def convert_pdbqt_to_pdb(pdbqt_file, output_pdb):
    """
    Converts a PDBQT file to PDB format using OpenBabel.
    Requires OpenBabel command-line tool (obabel) to be installed.
    """
    try:
        subprocess.run(
            ["obabel", "-ipdbqt", pdbqt_file, "-opdb", "-O", output_pdb], check=True
        )
        print(f"Converted {pdbqt_file} to {output_pdb}")
    except subprocess.CalledProcessError as e:
        print(f"Error converting file: {e}")
        sys.exit(1)


def generate_protein_ligand_complex(receptor_file: str, ligand_pose_file: str) -> str:
    receptor_name = base_name(receptor_file)
    # NOTE: currently expect the ligand file name to be receptor_ligand.pdbqt
    ligand_name = base_name(ligand_pose_file).split("_")[1]
    complex_name = f"{receptor_name}_{ligand_name}"
    output = f"{complex_name}.pdb"
    cmd.load(filename=ligand_pose, state=1, object="ligand_one")
    cmd.load(filename=receptor_file, object="protein")
    cmd.create(complex_name, "protein or ligand_one")

    logger.info(f"*** Saving complex to {output} ***")
    cmd.save(output, complex_name)

    return output


def prepare_mda_structures(receptor_universe, ligand_universe):
    """
    prepare_mda_structures takes the protein and ligand universe
    and preprocesses them for downstream analysis
    """
    logger.info("*** Preparing MDA structure")
    # write universe to files
    receptor_universe.write(
        "receptor_universe.pdb"
    )  # TODO: find a way to dynamically generate the file
    receptor_mol = Chem.MolFromPDBFile("receptor_universe.pdb")
    try:
        receptor_mol = Chem.AddHs(receptor_mol)
        Chem.SanitizeMol(receptor_mol)
        print("sanitized molecule successfully !!!!")
        Chem.MolToMolFile(receptor_mol, "receptor_mol.mol")

        # Read the MOL file using Pybel
        receptor_mol2 = next(pybel.readfile("mol", "receptor_mol.mol"))
        # Write the molecule to a MOL2 file with explicit bond information
        receptor_mol2.write("mol2", "receptor_mol.mol2", overwrite=True)

        u = mda.Universe("receptor_mol.mol2")
        print(u.atoms)
        plf_receptor_mol = plf.Molecule.from_mda(u, force=True)
        print(plf_receptor_mol)
        print("gotten plf receptor molecule !!!")
    except Exception as e:
        logger.error(f"Failed to sanitize molecule -> {e}")

    ligand_universe.write("ligand_universe.pdb")


def mda_binding_site_interaction(file: str):
    logger.info("*** Creating MDA Universe ***")
    universe = mda.Universe(file)
    # select protein atoms
    # TODO: keeping track of altLoc when creating the webserver
    receptor = universe.select_atoms("protein")
    ligand = universe.select_atoms("resname UNL")
    prepare_mda_structures(receptor, ligand)

    receptor_mol = plf.Molecule.from_mda(receptor)
    ligand_mol = plf.Molecule.from_mda(ligand)

    print(receptor_mol)
    print(ligand_mol)


def identify_binding_site(complex_file: str, method: Literal["plip", "mda"] = "mda"):
    """
    pistacking
    """
    match method:
        case "mda":
            return mda_binding_site_interaction(complex_file)
        case "plip":
            pdb_complex = PDBComplex()
            pdb_complex.load_pdb(complex_file)
            pdb_complex.analyze()
            # pdb_complex.write_html_report("report")
            interaction_sets = pdb_complex.interaction_sets
            for _, interactions in interaction_sets.items():
                # Print salt bridges
                print("Salt bridges (ligand negative):")
                print([sb for sb in interactions.saltbridge_lneg])
                print("Salt bridges (protein negative):")
                print([sb for sb in interactions.saltbridge_pneg])

                # Print hydrogen bonds
                print("Hydrogen bonds (ligand donor):")
                print([hb for hb in interactions.hbonds_ldon])
                print("Hydrogen bonds (protein donor):")
                print([hb for hb in interactions.hbonds_pdon])

                # Print pi-stacking interactions
                print("Pi-stacking interactions:")
                print([ps for ps in interactions.pistacking])

                # Print pi-cation interactions
                print("Pi-cation interactions (ligand aromatic):")
                print([pc for pc in interactions.pication_laro])
                print("Pi-cation interactions (protein aromatic):")
                print([pc for pc in interactions.pication_paro])

                # Print hydrophobic contacts
                print("Hydrophobic contacts:")
                print([hc for hc in interactions.hydrophobic_contacts])

                # Print halogen bonds
                print("Halogen bonds:")
                print([hb for hb in interactions.halogen_bonds])

                # Print water bridges
                print("Water bridges:")
                print([wb for wb in interactions.water_bridges])

                # Print metal complexes
                print("Metal complexes:")
                print([mc for mc in interactions.metal_complexes])


def main(receptor_file: str, ligand_pose_file: str):
    """
    main handles the logic to process the protein-ligand interactions
    """

    logger.info("***Generating Receptor Ligand Complex For First Pose***")
    complex_file = generate_protein_ligand_complex(receptor_file, ligand_pose_file)

    logger.info("***Identify Binding Site***")
    identify_binding_site(complex_file)


if __name__ == "__main__":
    args = sys.argv
    if len(args) != 3:
        logger.fatal(
            "Usage: python docking_interaction.py processed_protein ligand_pose"
        )
        sys.exit(1)

    # parse arguments
    receptor = args[1]
    ligand_pose = args[2]

    try:
        main(receptor, ligand_pose)
    except Exception as e:
        logger.fatal(
            f"Failed to identify protein-ligand interaction for {receptor} and {ligand_pose} -> {e}"
        )
