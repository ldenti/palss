### Prerequisites
Software/libraries:
* conda
* snakemake
* vg
* bedtools
* python3-pandas, python3-matplotlib, python3-seaborn, python3-pysam


### Data
```
# Get reference
wget https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz
gunzip chm13v2.0.fa.gz

# Get pangenome graph
wget https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/hprc-v2.0-mc-chm13.gbz
vg view hprc-v2.0-mc-chm13.gbz > hprc-v2.0-mc-chm13.gfa

# Get NA12878 reads
wget https://42basepairs.com/download/s3/platinum-pedigree-data/data/hifi/mapped/CHM13/NA12878.CHM13.haplotagged.bam
wget https://42basepairs.com/download/s3/platinum-pedigree-data/data/hifi/mapped/CHM13/NA12878.CHM13.haplotagged.bam.bai

# Get NA12878 assembly
wget https://42basepairs.com/download/s3/platinum-pedigree-data/assemblies/NA12878/verkko/1.3.1/assembly.haplotype1.fasta
wget https://42basepairs.com/download/s3/platinum-pedigree-data/assemblies/NA12878/verkko/1.3.1/assembly.haplotype2.fasta
cat assembly.haplotype1.fasta assembly.haplotype2.fasta > assembly.haplotypes.fasta

# Get complex regions
wget https://hgdownload.soe.ucsc.edu/gbdb/hs1/bbi/simpleRepeat.bb
wget https://hgdownload.gi.ucsc.edu/admin/exe/linux.x86_64/bigBedToBed
chmod +x bigBedToBed
./bigBedToBed simpleRepeat.bb simpleRepeat.bed
python3 utils/bed_fix.py data/genbank2chr.info simpleRepeat.bed | sort -k1,1 -k2,2n > simpleRepeat.fixed.bed
wget https://hgdownload.soe.ucsc.edu/gbdb/hs1/sedefSegDups/sedefSegDups.bb
bigBedToBed sedefSegDups.bb sedefSegDups.bed
cat sedefSegDups.bed <(awk -v T=2500 '$3-$2 > T' simpleRepeat.fixed.bed | cut -f1-3) | sort -k1,1 -k2,2n | bedtools merge -i stdin > complex.bed
bedtools genomecov -i complex.bed -g chm13v2.0.fa.fai

# Compile some code we will need later
cd utils
g++ -I$PWD/../../include/ -L$PWD/../../build/zstd-prefix/src/zstd/lib -L$PWD/../../lib -Wl,-rpath,$PWD/../../lib -o extract_subgraph extract_subgraph.cpp -lgbwtgraph -lgbwt -lsdsl -fopenmp -lhandlegraph -lzstd -lcrypto
cd ..
```

### Experiment 1 - Sketching
```
snakemake -c16 -p -s exp1.smk --config fa=chm13v2.0.fa gbz=hprc-v2.0-mc-chm13.gbz fq=NA12878.10x.fq wd=palss-sketch_analysis [-n]
python3 ./plots/sketch_analysis.py fa palss-sketch_analysis/d0.5/missed_regions.g15000.bed chm13v2.0.fa.fai complex.bed
python3 ./plots/sketch_analysis.py fq palss-sketch_analysis/d0.5/reads.txt
```

### Experiment 2 - Augmentation from real graphs and simulated reads
```
# Get single (or multi) chromosome(s) data
samtools faidx chm13v2.0.fa chr1 chr20 > chr1-20.fa
samtools faidx chr1-20.fa
wget https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.0/hprc-v2.0-mc-chm13/hprc-v2.0-mc-chm13.chroms/chr1.vg
wget https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.0/hprc-v2.0-mc-chm13/hprc-v2.0-mc-chm13.chroms/chr20.vg
vg combine chr1.vg chr20.vg > chr1-20.vg
vg gbwt --gbz-format -g chr1-20.gbz --xg-name chr1-20.vg --index-paths
egrep '^chr(1|20)[[:space:]]' complex.bed > chr1-20.bed

# edit config/exp2.yaml and run:
snakemake -c32 -p --use-conda -s exp2.smk --configfile config/exp2.yaml --keep-going [-n]

# to merge results of several runs (e.g., different seeds):
bash ./utils/merge_runs.sh ${SMK_WD1} ${SMK_WD2} ${SMK_WD3} ...
# this will create merged_support.csv and merged_nm.csv in the current directory, which can be used for plotting

# single-individual plot
python3 ./plots/pr_plot.py ${SMK_WD}/support.csv ${SMK_WD}/nm.csv
# venn diagram
python3 ./plots/exp2-venn.py ${SMK_WD}/nm.csv
# NM distribution plot
python3 ./plots/plot_nm.py ${SMK_WD}/nm.csv
# multi-individual plot
python3 ./plots/pr_plot.wsample.py merged_support.csv merged_nm.csv
```

### Experiment 3 - HPRCv2 augmentation from real reads
```
# Subsample reads from NA12878.CHM13.haplotagged.bam to get 10x coverage (2 times, with different seeds)
samtools view -b -s 42.1 NA12878.CHM13.haplotagged.bam | samtools fastq > NA12878-10x.s42.fq
samtools view -b -s 23.1 NA12878.CHM13.haplotagged.bam | samtools fastq > NA12878-10x.s23.fq

# update config/exp3.yaml and run:
snakemake -c32 -p --use-conda -s exp3.smk --configfile config/exp3.yaml --keep-going [-n]

python3 ./plots/exp3-plot.py ${SMK_WD}/nm-reads.1.csv > reads_to_check-1.txt
python3 ./plots/exp3-plot.py ${SMK_WD}/nm-reads.2.csv > reads_to_check-2.txt
python3 ./utils/check_homopolymer.py ${SMK_WD}/reads-1/reads_to_assembly.bam reads_to_check-1.txt > reads_to_check-1.homo-str.txt
cut -f8 -d" " reads_to_check-1.homo-str.txt | sort | uniq -c
```
