#!/usr/bin/env bash
# Run in a new benchmark directory. Installs only into that directory.
set -euo pipefail
mkdir bin data tools
root=$PWD
cd tools
python3 -m venv env
env/bin/python -m pip install 'lightmotif==0.10.1' 'MOODS-python==1.9.4.1'

git clone https://github.com/bjmt/yamtk.git
git -C yamtk checkout d174551adaf2558a34cb18eb9e37eedab7f16e31
make -C yamtk -j4
cp yamtk/yamtk "$root/bin/"

curl -fL https://meme-suite.org/meme/meme-software/5.5.9/meme-5.5.9.tar.gz -o meme.tar.gz
echo '0406fb7b1dc27f6aab3d6d3a29ecdf617bbdd946690cfa97ca2129bc210bfd12  meme.tar.gz' | sha256sum -c -
tar xzf meme.tar.gz
cd meme-5.5.9
./configure --prefix="$root/tools/meme" --disable-web --enable-build-libxml2 --enable-build-libxslt
make -j6
cp src/fimo "$root/bin/"

cd "$root/data"
curl -fL https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta -o hg38.fa
curl -fL https://jaspar.elixir.no/download/data/2026/CORE/JASPAR2026_CORE_non-redundant_pfms_jaspar.txt -o core.jaspar
# Keep the original header, line wrapping and final partial line.
head -n 2489566 hg38.fa >chr1.fa
sha256sum -c <<'HASHES'
ba233d95c9a05e9391d5a2e12e0474116d6c5687704634e77b8c425e36291cc8  chr1.fa
93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564  hg38.fa
0dc9b7f9e159a8376c2e52edf373863ae21518bb760ceeea494ad6b746092e53  core.jaspar
HASHES
