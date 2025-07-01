import sys
import logging
import os
import glob
from script import common


logger = logging.Logger(__name__)


def rank():
    pass


def main(logs_dir: str):
    output_csv_header: str = "receptor, ligand, affinity\n"
    affinity_out: {} = {}
    for log_file in glob.glob(f"{logs_dir}/*.txt"):
        bn = common.base_name(log_file)
        n = bn.split("_")
        receptor = n[0]
        ligand = n[1].rstrip(".pdbqt")
        if ligand not in affinity_out:
            affinity_out[ligand] = output_csv_header
        with open(log_file, "r") as f:
            lines = f.readlines()
            # NOTE: the line that matters to us is on number 39.
            # containing detail of the best pose
            pose_detail = lines[38].strip().split()
            affinity_out[ligand] += f"{receptor}, {ligand}, {pose_detail[1]}\n"

    for ligand in affinity_out:
        fn = f"{logs_dir}/{ligand}.csv"
        with open(fn, "w") as f:
            _ = f.write(affinity_out[ligand])
            logger.info(f"written affinity for {ligand} to {fn}")


if __name__ == "__main__":

    args = sys.argv
    if len(args) != 2:
        logger.fatal("Usage: python binding_afinity.py <logs folder>")
        exit(1)

    # confirm that args[1] is a directory
    log_dir = args[1]
    if not os.path.isdir(log_dir):
        logger.error(f"{log_dir} is not a directory")
        exit(1)

    main(log_dir)
