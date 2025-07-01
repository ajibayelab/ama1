import glob
import zipfile
import re
import subprocess


def extract_protein():
    result_dir = "../../result/homology_modelling/"
    output_dir = "../../data/protein/"
    pattern = re.compile(r'.*_model_1.*\.pdb$')
    for file_path in glob.glob(f"{result_dir}*.zip"):
        print(f"working on file {file_path} ...")
        with zipfile.ZipFile(file_path, mode="r") as archive:
            for file_name in archive.namelist():
                if pattern.match(file_name):
                    print(f"extracting model file {file_name} ...")
                    archive.extract(file_name, path=output_dir)

    command = f"bash -c 'shopt -s globstar; cd {output_dir}; cp **/*.pdb .; ls | grep -v .pdb | xargs rm -rf'"
    subprocess.run(command, shell=True, check=True)


if __name__ == "__main__":
    extract_protein()
