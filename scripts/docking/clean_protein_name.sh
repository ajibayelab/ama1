data_dir="../../data/protein"
cd $data_dir || exit

for f in *.pdb; do
  IFS="_" read -a array <<<"$f"
  mv "$f" "${array[0]}.pdb"
  echo "processed $f"
done
