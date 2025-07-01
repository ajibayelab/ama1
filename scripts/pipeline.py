"""pipeline
This pipeline does xyz
"""

from glob import glob
from docking.generate_pdb_complex import generate_docking_complex as cg
from pathlib import Path


def main():
    # TODO: implement earlier process in the pipeline
    pose_dir = "./docking/dock_output/"
    receptor_dir = "./docking/intermediate_output/*.pdbqt"
    complex_dir = "./docking/result/complex"

    # retrieve all the prepared receptor from the receptor directory
    for receptor_file in glob(receptor_dir):
        # retrieve all the ligand pose for the receptor
        receptor_name = Path(receptor_file).stem
        for pose_file in glob(pose_dir + f"*{receptor_name}*.pdbqt"):
            cg(receptor_file, pose_file, complex_dir)

        print("============")


if __name__ == "__main__":
    main()
