"""generate_pdb_complex

This script converts the `pdbqt` poses generated to a pdb file containing the
receptor-ligand complex with one of the pdbqt models. The script must be called
with the path to the receptor and the docking pose output.

This script accepts pdbqt files only.

This script requires that the `pymol` be installed

This file can also be imported as a module and contains the following functions:
    * generate_docking_complex
"""

from argparse import Namespace
import os


def generate_docking_complex(
    receptor_path: str, pose_path: str, result_dir: str, pose_num: int = 1
) -> str:
    """generates a single pdb file containing the receptor and ligand complex
    Parameters
    ----------
    receptor_path: str
        The location of the cleaned receptor pdbqt file
    pose_path: str
        The location of the `pdbqt` docking output
    pose_num: int
        The docking pose to use in the complex. Defaults to 0, the first pose.
        In autodock, this is the most stable pose  with the highest binding
        affinity and smallest rmsd deviation
    """

    # confirm that a valid path was provided
    if (
        not receptor_path.endswith(".pdbqt")
        or not pose_path.endswith(".pdbqt")
        or not os.path.isfile(receptor_path)
        or not os.path.isfile(pose_path)
    ):
        raise ValueError("valid receptor and pose file pdbqt path must be provided")

    if not os.path.isdir(result_dir):
        raise ValueError("valid result directory must be provided")

    # import pymol for exporting molecule as cmd
    from pymol import cmd
    from pathlib import Path

    receptor_name = Path(receptor_path).stem
    # assume pose file is named in format Receptor_Ligand.pdbqt
    # so remove Receptor, and account for exception that can occur
    # when _ is not in string
    ligand_name = Path(pose_path).stem
    ln = ligand_name.split("_")
    ligand_name = ln[1] if len(ln) > 1 else ligand_name

    # load the files
    try:
        cmd.load(filename=receptor_path, object=receptor_name)  # receptor
        cmd.load(filename=pose_path, object=ligand_name)  # ligand
    except Exception as e:
        print(f"failed to load files -> {e}")
        raise e

    # create a new molecule object containing the receptor and ligand
    cmd.create(
        f"{receptor_name}_{ligand_name}_complex",
        f"{receptor_name} {ligand_name}",
        pose_num,
        pose_num,
    )
    out = f"{result_dir}/{receptor_name}_{ligand_name}_complex.pdb"
    cmd.save(out, state=pose_num)

    return out


def main():
    """when the script is called directly"""
    # define argument for call the script directly
    import argparse as ap

    parser = ap.ArgumentParser()
    parser.add_argument("rf", type=str, help="The file path for the pdbqt receptor")
    parser.add_argument("pf", type=str, help="The file path of the pdbqt docking pose")
    parser.add_argument("od", type=str, help="The result directory")

    args: Namespace
    try:
        args = parser.parse_args()
    except Exception as e:
        print(f"error parsing arguments -> {e}")
        exit(1)

    complex = generate_docking_complex(args.rf, args.pf, args.od)
    print(complex)


if __name__ == "__main__":
    main()
