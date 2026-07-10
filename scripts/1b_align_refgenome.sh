#!/bin/bash
#SBATCH --account=fair_share
#SBATCH --mem=12000
#SBATCH --job-name=align_probe
#SBATCH --nodes=1
#SBATCH --error=log/align_probe.err
#SBATCH --output=log/align_probe.out
#SBATCH --mail-type=END
#SBATCH --mail-user=rebecca.chen@uni-bielefeld.de
# launch with: sbatch scripts/1b_align_refgenome.sh

ref="data/refgenome/arcgaz_anc_h1.fa"
probe="data/chip/probeseqs.fa"

# build refgenome index
#bismark_genome_preparation data/refgenome

# align probes
bismark \
  --genome data/refgenome \
  -f $probe \
  -o output/probe_alignment/bismark_output \
  --score_min L,0,-0.6 \
  -N 1


# extract mapping position
samtools view output/probe_alignment/bismark_output/probeseqs.fa_bismark_bt2.bam | cut -f1-4,6 > output/probe_alignment/bismark_output/probe_positions.txt

# headers of the bam file: QNAME (probe ID), FLAG (0 for forward, 16 for reverse strand), RNAME = scaffold/chr in genome, POS = start position of alignment (1-based), 
# MAPQ = mapping quality, CIGAR = 50M = 50 bases match, full probe
# SEQ = aligned probe sequence, NM = number of mismatches, MD:Z = mismatch string, 50 is perfect match, code at specific posiition mismatch, 
# XM:Z: = methylation string where each symbol stands for methylated/unmethylated CpG/CHG, CHH, no cytosine
# XR:Z: = read conversion, XG:Z: = genome conversion. flag, XR, XG need to be used to interpret strand properly