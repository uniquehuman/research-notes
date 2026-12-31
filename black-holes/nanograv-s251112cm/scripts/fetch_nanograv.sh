#!/usr/bin/env bash
# Download NANOGrav 15-yr KDE free spectra (three Zenodo versions), verify md5, unpack each into its own folder.
set -euo pipefail
cd "$(dirname "$0")/../data"
mkdir -p raw unpacked
while IFS=: read -r id f md5; do
  mkdir -p raw/zenodo_$id unpacked/zenodo_$id
  [ -f raw/zenodo_$id/$f ] || curl -sfL -m 300 -o raw/zenodo_$id/$f "https://zenodo.org/api/records/$id/files/$f/content"
  echo "$md5  raw/zenodo_$id/$f" | md5sum -c -
  python3 -I -c "import zipfile,sys
z=zipfile.ZipFile(sys.argv[1]); assert not [n for n in z.namelist() if n.startswith('/') or '..' in n]; z.extractall(sys.argv[2])" raw/zenodo_$id/$f unpacked/zenodo_$id
done <<'LIST'
8060824:NANOGrav15yr_KDE-FreeSpectra_v1.0.0.zip:8f9810ee90431886d54bf895dcbfb8a1
10344086:NANOGrav15yr_KDE-FreeSpectra_v1.1.0.zip:e6f1630bdd85da9f942e014846f0706c
21844115:ceffyl_data.zip:b18bfd6fcfa310b7b9f9f0b4293eaefe
LIST
