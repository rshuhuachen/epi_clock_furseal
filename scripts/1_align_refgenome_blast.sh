#!/bin/bash
#SBATCH --account=fair_share
#SBATCH --mem=12000
#SBATCH --job-name=align_probe
#SBATCH --nodes=1
#SBATCH --error=log/align_probe_blast.err
#SBATCH --output=log/align_probe_blast.out
#SBATCH --mail-type=END
#SBATCH --mail-user=rebecca.chen@uni-bielefeld.de
# launch with: sbatch scripts/1_align_refgenome_blast.sh

ref="data/refgenome/arcgaz_anc_h1.fa"
probe="data/chip/probeseqs.fa"

# 1. Build a BLAST database from your reference genome
makeblastdb -in $ref -dbtype nucl -out data/refgenome/reference_db

# 2. Run blastn: probes.fa = query, reference_db = subject
#blastn -query $probe \
#       -db data/refgenome/reference_db \
#       -out output/probe_alignment/blast_probe_alignments.txt \
#       -outfmt 7 \
#       -evalue 1e-3 \
#       -word_size 11 \
#       -num_threads 4
       
blastn -query data/chip/probeseqs_design.fa \
       -db data/refgenome/reference_db \
       -out output/probe_alignment/blast_probe_alignments_design.txt \
       -outfmt 7 \
       -evalue 1e-3 \
       -word_size 11 \
       -num_threads 4