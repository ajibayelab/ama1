import os
import subprocess
import argparse
from itertools import product


def prepare_file(input_path, output_dir, suffix=".pdbqt"):
    """Convert input file to the required format (PDBQT)."""
    base_name = os.path.basename(input_path).split('.')[0]
    output_file = os.path.join(output_dir, f"{base_name}{suffix}")
    subprocess.run(["obabel", input_path, "-O", output_file], check=True)
    return output_file


def run_docking(ligand_pdbqt, receptor_pdbqt, output_dir, vina_executable="vina"):
    """Run AutoDock Vina docking."""
    ligand_name = os.path.basename(ligand_pdbqt).split('.')[0]
    receptor_name = os.path.basename(receptor_pdbqt).split('.')[0]

    result_dir = os.path.join(output_dir, f"{ligand_name}_vs_{receptor_name}")
    os.makedirs(result_dir, exist_ok=True)

    output_pose = os.path.join(result_dir, "docked_pose.pdbqt")
    output_log = os.path.join(result_dir, "docking_log.txt")

    subprocess.run([
        vina_executable,
        "--ligand", ligand_pdbqt,
        "--receptor", receptor_pdbqt,
        "--center_x", "0", "--center_y", "0", "--center_z", "0",
        "--size_x", "20", "--size_y", "20", "--size_z", "20",
        "--out", output_pose,
        "--log", output_log
    ], check=True)

    return result_dir


def main(ligands, receptors, output_dir):
    os.makedirs(output_dir, exist_ok=True)

    # Prepare ligands
    print("[*] Preparing ligands...")
    prepared_ligands = [prepare_file(ligand, output_dir) for ligand in ligands]

    # Prepare receptors
    print("[*] Preparing receptors...")
    prepared_receptors = [prepare_file(receptor, output_dir) for receptor in receptors]

    # Perform docking for each ligand-receptor combination
    print("[*] Running docking...")
    for ligand, receptor in product(prepared_ligands, prepared_receptors):
        result_dir = run_docking(ligand, receptor, output_dir)
        print(f"[*] Docking complete for {os.path.basename(ligand)} vs {os.path.basename(receptor)}.")
        print(f"    Results saved in: {result_dir}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Automate batch molecular docking in Docker.")
    parser.add_argument("--ligands", required=True, nargs='+', help="Paths to ligand files (e.g., .mol2 or .pdb).")
    parser.add_argument("--receptors", required=True, nargs='+', help="Paths to receptor files (e.g., .pdb).")
    parser.add_argument("--output_dir", default="./output", help="Directory to store outputs.")
    args = parser.parse_args()

    main(args.ligands, args.receptors, args.output_dir)
