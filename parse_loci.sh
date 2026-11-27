#!/bin/bash

source ~/miniconda3/etc/profile.d/conda.sh

conda activate bootleg

if [ -d 01_loci ]; then
    rm -r 01_loci
    mkdir 01_loci
else
    mkdir 01_loci
fi

for gene in cox1 cox2 cox3 nad1 nad2 nad3 nad4 nad4l nad5 nad6 atp6 atp8 cob 16S 12S; do
    > 01_loci/$gene.fasta  
    for i in *.fasta; do 
        name=$(basename $i .fasta)
        count=$(grep -c "$gene" $i)
        if [[ "$count" ==   1 ]]; then 
            echo ">$name" >> 01_loci/$gene.fasta
            grep -A 1 "$gene" $i | tail -n 1 >> 01_loci/"$gene".fasta
        fi
    done
done

if [ ! -d 02_aligned ]; then
    mkdir 02_aligned
fi

echo "## Starting alignments ##"

for i in 01_loci/*.fasta; do
    locus=$(basename $i .fasta)
    mafft --adjustdirection --auto --quiet --maxiterate 1000 --thread 4 $i > 02_aligned/$locus.fasta
done

if [[ "$OSTYPE" == "darwin"* ]]; then
    SED_INPLACE=(sed -i '')
else
    SED_INPLACE=(sed -i)
fi

"${SED_INPLACE[@]}" 's/_R_//' 02_aligned/*


mkdir -p 03_iqtree/01_cox1
mkdir -p 03_iqtree/02_mitochondrial

cd 03_iqtree/01_cox1

conda activate iqtree

#iqtree -s ../../02_aligned/cox1.fasta -m MFP -B 1000 --prefix cox1

cd ../02_mitochondrial

conda activate amas

AMAS.py concat -i ../../02_aligned/*.fasta -f fasta -d dna

echo "begin sets;" > partitions.nex
cat partitions.txt | sed -E 's/p[0-9]{1,}\_/DNA, /g' >> partitions.nex
echo "end;" >> partitions.nex

conda activate iqtree
iqtree -s concatenated.out -p partitions.nex -m MFP -B 1000 --prefix mitochondrial -T AUTO

user=$(whoami)
echo "## All done, goodbye $user ##"