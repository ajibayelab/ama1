#!/bin/bash

# Define directories
POSE_DIR="./dock_output/"
RECEPTOR_DIR="./intermediate_output/"
COMPLEX_DIR="./result/complex/"

# Create the complex directory if it doesn't exist
mkdir -p "$COMPLEX_DIR"

# Retrieve all prepared receptors
for receptor_file in "$RECEPTOR_DIR"*.pdbqt; do
  # Extract the receptor name (without extension)
  receptor_name=$(basename "$receptor_file" .pdbqt)

  # Retrieve all ligand poses for the current receptor
  for pose_file in "$POSE_DIR$receptor_name"*.pdbqt; do
    # Check if the pose file exists
    if [[ -f "$pose_file" ]]; then
      # Call the cg function (replace with your actual command)
      # For demonstration, we'll just echo the command that would be run.
      # You'll need to replace 'your_cg_command' with the actual executable or script
      # that performs the complex generation.
      echo "Running cg with: $receptor_file $pose_file $COMPLEX_DIR"
      python generate_pdb_complex.py "$receptor_file" "$pose_file" $COMPLEX_DIR
    fi
  done
  echo "============ generated for $receptor_name"
done

echo "Script finished."
