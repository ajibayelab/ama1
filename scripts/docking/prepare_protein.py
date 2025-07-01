import glob
import subprocess
from prody import parsePDB, writePDB
import os


# Identify required modules
scrub_py = "/Users/konig/miniconda3/envs/vd/bin/scrub.py"
mk_prep_ligand = "mk_prepare_ligand.py"
mk_prep_protein = "mk_prepare_receptor.py"
mk_export = "mk_export.py"


def prep():
    protein_dir = "../../data/protein"
    ref_grid = {
        "center": {
            "x": -1,
            "y": -3,
            "z": -29,
        },
        "size": {
            "x": 33,
            "y": 34,
            "z": 44
        }
    }

    iso_grid = {
        "center": {
            "x": 0,
            "y": -1,
            "z": 4,
        },
        "size": {
            "x": 36,
            "y": 36,
            "z": 40
        }
    }
    for file in glob.glob(f"{protein_dir}/*.pdb"):
        try:
            file_name = file.split("/")[-1].replace(".pdb", "")
            print(f"[*] Processing file {file_name}")
            receptor_selection = parsePDB(file)
            receptor_atoms = receptor_selection.select('protein')
            prody_receptorPDB = f"{file_name}_receptor_atom.pdb"
            writePDB(prody_receptorPDB, receptor_atoms)

            reduce_inputPDB = f"{file_name}_receptor.pdb"
            prepare_output = f"{file_name}"
            config_txt = f"{file_name}.box.txt"
            if not os.path.exists(reduce_inputPDB):
                print(f"[*] Adding crystal line to pdb file for {file_name}")

                cryst1_line = "CRYST1   54.355   54.355  214.275  90.00  90.00 120.00 P 31          6          "
                command = f'cat <(echo "{cryst1_line}") "{prody_receptorPDB}" > "{reduce_inputPDB}"'
                subprocess.run(command, shell=True, executable='/bin/bash')

                reduce_opts = "approach=add add_flip_movers=True"
                print("[*]: setting geostd file directory environment variable")
                os.environ["CLIBD_MON"] = "./chem_data/geostd"
                os.environ["MMTBX_CCP4_MONOMER_LIB"] = "./chem_data/mon_lib"

                print("[*]: Executing reduce")
                reduce_py = "mmtbx.reduce2"
                command = f"{reduce_py} {reduce_inputPDB} {reduce_opts}"
                subprocess.run(command, shell=True, executable='/bin/bash')

                print("[*] Identifying box size and center")
                box_center = (f'{ref_grid["center"]["x"]} '
                            f'{ref_grid["center"]["y"]} '
                            f'{ref_grid["center"]["z"]} '
                            )

                box_size = (f'{ref_grid["size"]["x"]} '
                            f'{ref_grid["size"]["y"]} '
                            f'{ref_grid["size"]["z"]} '
                            )

                if not file_name.startswith("4"):
                    box_center = (
                                f'{iso_grid["center"]["x"]} '
                                f'{iso_grid["center"]["y"]} '
                                f'{iso_grid["center"]["z"]} '
                            )

                    box_size = (f'{iso_grid["size"]["x"]} '
                                f'{iso_grid["size"]["y"]} '
                                f'{iso_grid["size"]["z"]} '
                                )

                print(f"[*]: box center for {file_name} -> {box_center}")
                print(f"[*]: box size for {file_name} -> {box_size}")

                print("[*]: Preparing receptor")
                prepare_inPDB = f"{file_name}_receptorFH.pdb"
                command = (f"{mk_prep_protein} -i {prepare_inPDB} -o {prepare_output} -p -v "
                        f"--box_center {box_center} --box_size {box_size} --allow_bad_res --default_altloc A ")
                subprocess.run(command, shell=True, executable='/bin/bash')

                print("[*]: Reduce completed")
                for file in glob.glob("../../data/ligand/*.pdbqt"):
                    ligand_fn = file.split("/")[-1].replace(".pdbqt", "")
                    dock_out = f"{file_name}_{ligand_fn}.pdbqt"
                    command = (
                        f"vina --receptor {prepare_output}.pdbqt --ligand {file} "
                        f"--config {config_txt} --exhaustiveness 8 --out {dock_out} > {prepare_output}.txt"
                    )
                    print("[*]: Executing docking result")
                    subprocess.run(command, shell=True, executable='/bin/bash')

            else:
                for file in glob.glob("../../data/ligand/*.pdbqt"):
                    ligand_fn = file.split("/")[-1].replace(".pdbqt", "")
                    dock_out = f"{file_name}_{ligand_fn}.pdbqt"
                    command = (
                        f"vina --receptor {prepare_output}.pdbqt --ligand {file} "
                        f"--config {config_txt} --exhaustiveness 8 --out {dock_out} > {dock_out}_logs.txt"
                    )
                    print("[*]: Executing docking result")
                    subprocess.run(command, shell=True, executable='/bin/bash')
                print(f"[*]: skipping {reduce_inputPDB} as it already exists")

        except Exception as e:
            print(f"failed to prepare ligand file {file} -> {e}")
            exit()


if __name__ == "__main__":
    prep()
