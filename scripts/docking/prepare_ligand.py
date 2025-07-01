import os
import subprocess
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdMolTransforms


def smiles_to_pdb(smiles, output_dir):
    """Convert SMILES to 3D PDB file."""
    mol = Chem.MolFromSmiles(smiles)
    mol = Chem.AddHs(mol)
    params = AllChem.
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
    AllChem.UFFOptimizeMolecule(mol)

    output_file = os.path.join(output_dir, "ligand.pdb")
    Chem.MolToPDBFile(mol, output_file)
    return output_file


def convert_to_pdbqt(input_pdb, output_dir):
    """Convert PDB file to PDBQT format using Open Babel."""
    output_pdbqt = os.path.join(output_dir, "ligand.pdbqt")
    subprocess.run(["obabel", input_pdb, "-O", output_pdbqt], check=True)
    return output_pdbqt


def prepare_ligand_from_smiles(smiles, output_dir):
    """Prepare ligand for docking."""
    os.makedirs(output_dir, exist_ok=True)
    pdb_file = smiles_to_pdb(smiles, output_dir)
    pdbqt_file = convert_to_pdbqt(pdb_file, output_dir)
    return pdbqt_file


def main():
    smiles = "O=C(NC1CCN(Cc2ccccc2)CC1)c3cc(cc(c3)C(=O)NC4CCN(Cc5ccccc5)CC4)C(=O)NC6CCN(Cc7ccccc7)CC6"
    output_dir = "./ligand_output"
    print("[*] Preparing ligand from SMILES...")
    pdbqt_file = prepare_ligand_from_smiles(smiles, output_dir)
    print(f"[*] Ligand prepared: {pdbqt_file}")


if __name__ == "__main__":
    main()
