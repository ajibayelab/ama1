import sys
import os
import subprocess
from pathlib import Path

import MDAnalysis as mda
from plip.structure.preparation import PDBComplex
from rdkit.Chem import (
    RemoveAllHs,
    MolFromPDBFile,
    MolToMolFile,
    MolFromMolFile,
)
from rdkit.Chem.AllChem import AssignBondOrdersFromTemplate
from openbabel import pybel
import prolif as plf

# from plip.exchange.report import BindingSiteReport
from pymol import cmd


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


def generate_universe(ligand_pose: str, protein: str) -> str:
    """
    generate_universe generates a pdb complex from the protein pdbqt file
    and the docked pose of the protein and ligand
    """
    protein_name = protein.replace(".pdbqt", "", 1).split("/")[-1]
    ligand_name = (
        ligand_pose.replace(".pdbqt", "", 1)
        .replace(f"{protein_name}_", "", 1)
        .split("/")[-1]
    )
    complex_name = f"{protein_name}_{ligand_name}_complex"
    output = f"{complex_name}.pdb"
    cmd.load(filename=ligand_pose, state=1, object="ligand_one")
    cmd.load(filename=protein, object="protein")
    cmd.create(complex_name, "protein or ligand_one")
    cmd.save(output, complex_name)
    print("generated universe")
    return output


def prepare_complex_for_interaction_identification(
    complex_protein: str, complex_ligand: str, ligand_template: str
) -> tuple:
    """
    Add hydrogen atoms
    """
    # prepare protein
    protein_pdb_output = f"{base_name(complex_protein)}_pqr.pdb"
    protein_pqr_output = f"{base_name(complex_protein)}.pqr"
    cmd = [
        "pdb2pqr " f"--pdb-output {protein_pdb_output} ",
        "--pH 7.4 ",
        complex_protein,
        " ",
        protein_pqr_output,
    ]
    try:
        subprocess.run("".join(cmd), shell=True, executable="/bin/bash")
    except Exception as e:
        print(f"Failed to preare protein complex for interaction identification -> {e}")
        exit(1)

    # prepare ligand
    lig_sdf = f"{base_name(complex_protein)}_{base_name(complex_ligand)}.sdf"
    preped_lig_pdb = f"{base_name(complex_protein)}_{base_name(complex_ligand)}.pdb"

    try:
        tmpl = MolFromMolFile(ligand_template)
        tmpl = RemoveAllHs(tmpl)
        lig = MolFromPDBFile(complex_ligand)
        lig = AssignBondOrdersFromTemplate(tmpl, lig)
        MolToMolFile(lig, lig_sdf)
        lig_mol = next(pybel.readfile("sdf", lig_sdf))
        lig_mol.addh()
        lig_mol.write("pdb", preped_lig_pdb, overwrite=True)
    except Exception as e:
        print(f"Failed to prepare ligand complex for interaction identification -> {e}")
        exit(1)

    return (protein_pdb_output, preped_lig_pdb)


def analyze_interactions_plip(pdb_file):
    """
    Loads the PDB file using PLIP, analyzes the complex for interactions,
    and returns a binding site report.
    """
    pdb_complex = PDBComplex()
    pdb_complex.load_pdb(pdb_file)
    pdb_complex.analyze()
    interactions = pdb_complex.interaction_sets
    print(interactions)

    # Fix: Assign the first ligand from 'ligands' to 'ligand' if it doesn't exist
    # if not hasattr(pdb_complex, 'ligand') and hasattr(pdb_complex, 'ligands') and pdb_complex.ligands:
    #    pdb_complex.ligand = pdb_complex.ligands[0]

    # report = BindingSiteReport(pdb_complex)
    # return report


def anaylize_interactions_mda(pdb_file: str, ligand_tmpl: str):
    print("generating universe")
    protein_name = pdb_file.split("_")[0]
    ligand_name = pdb_file.split("_")[1]
    u = mda.Universe(pdb_file)
    protein = u.select_atoms("protein")
    ligand = u.select_atoms("resname UNL")

    complex_protein = f"{protein_name}_complex.pdb"
    complex_ligand = f"{ligand_name}_complex.pdb"

    protein.write(complex_protein)
    # protein, ligand = prepare_complex_for_interaction_identification(
    ligand.write(complex_ligand)
    #    complex_protein, complex_ligand, ligand_tmpl
    # )
    # protein_u = mda.Universe(protein)
    # ligand_u = mda.Universe(ligand)
    print("retrieved protein and ligand")
    protein_mol = plf.Molecule.from_mda(protein)
    ligand_mol = plf.Molecule.from_mda(ligand)
    print("parsed molecule from mda")
    lig_list = [ligand_mol]
    fp = plf.Fingerprint()
    interactions = fp.run_from_iterable(lig_list, protein_mol)
    print(interactions["UNL:A:1"])
    view = fp.plot_lignetwork(lig_list[0])
    view


def base_name(file_name: str) -> str:
    fp = Path(file_name)
    return fp.stem


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print(
            "Usage: python extract_interactions.py <docked_complex.pdbqt or .pdb> <protein.pdbqt or .pdb> <ligand_template>"
        )
        sys.exit(1)

    ligand_pose = sys.argv[1]
    protein = sys.argv[2]
    ligand_tmpl = sys.argv[3]
    if (
        os.path.splitext(protein)[-1].lower() != ".pdbqt"
        or os.path.splitext(ligand_pose)[-1].lower() != ".pdbqt"
    ):
        print("Invalid file format provided. PDBQT required")
        sys.exit(1)

    complex_pdb = generate_universe(ligand_pose, protein)
    analyze_interactions_plip(complex_pdb)
    # anaylize_interactions_mda(complex_pdb, ligand_tmpl)
