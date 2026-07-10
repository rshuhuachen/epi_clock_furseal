pacman::p_load(stringr, dplyr, data.table, Rsamtools, GenomicAlignments)

# -----------------------------
# 1. LOAD DATA
# -----------------------------

probes <- fread("data/chip/GPL28271-57075.txt")
bam_file <- "output/probe_alignment/bismark_output/probeseqs.fa_bismark_bt2.bam"


# -----------------------------
# 2. READ BAM FILE
# -----------------------------

param <- ScanBamParam(
  what = c("qname", "flag", "rname", "pos", "seq")
)

bam <- scanBam(bam_file, param = param)[[1]]

bam_df <- data.frame(
  probe_id = bam$qname,
  flag     = bam$flag,
  chr      = as.character(bam$rname),
  pos      = bam$pos,
  seq      = as.character(bam$seq),
  stringsAsFactors = FALSE
)

# -----------------------------
# 3. READ PROBE FILE
# -----------------------------

# Take the read stored in "Forward_Sequence" 
# This sequence contains [CG] which indicates the exact locatiaon of the target CpG

# -----------------------------
# 4. EXTRACT CpG POSITION IN PROBE
# -----------------------------

get_cpg_pos <- function(seq) {
  # find "[CG]" explicitly
  loc <- str_locate(seq, "\\[CG\\]")
  return(loc[1])  # position of '[' (start of CpG)
}

probes$CpG_pos_in_probe <- sapply(probes$Forward_Sequence, get_cpg_pos)

# -----------------------------
# 5. CLEAN SEQUENCE (remove [ ])
# -----------------------------

probes$clean_seq <- gsub("\\[|\\]", "", probes$Forward_Sequence)

# -----------------------------
# 6. MERGE BAM + PROBE INFO
# -----------------------------

df <- bam_df %>%
  left_join(probes, by = c("probe_id" = "ID"))  

# -----------------------------
# 7. DETERMINE STRAND FROM FLAG
# -----------------------------

df$strand <- ifelse(df$flag == 16, "-", "+")

# -----------------------------
# 8. CALCULATE CpG GENOMIC POSITION
# -----------------------------

read_length <- nchar(df$seq)

df <- df %>%
  mutate(
    CpG_genomic_pos = ifelse(
      strand == "+",
      pos + CpG_pos_in_probe - 1,
      pos + (read_length - CpG_pos_in_probe)
    )
  )

# -----------------------------
# 9. FINAL OUTPUT
# -----------------------------

result <- df %>%
  select(probe_id, chr, CpG_genomic_pos, strand)

# Save if needed
write.csv(result, "output/probe_alignment/aligned_CpG_positions_from_probes.csv", row.names = FALSE)

# Preview
head(result)

### annotate ####
##### In this script we will separate the gff file into regions of interest based on the great tit ########

#### Packages #####
#remotes::install_github("jasongraf1/JGmisc")
pacman::p_load(BiocManager, rtracklayer, GenomicFeatures, BiocGenerics, data.table)

#### Genome data ####
# first change scaffold names
gff_raw <- fread("data/refgenome/arcGaz4_h1_annotation.gtf") 
gff_raw$V1 <- gsub(";", "__", gff_raw$V1)
gff_raw$V1 <- gsub("=", "_", gff_raw$V1)
write.table(gff_raw, file = "data/PO2979_Lyrurus_tetrix_black_grouse.annotation_editedscafnames.gff", sep = "\t", col.names = FALSE, quote=F, row.names = FALSE)

## make a look up list to match ANN* to 'similar to' proteins
library(stringr);library(dplyr)

original = str_extract(gff_raw$V9, "ID=(.*?);")
original <- gsub("ID=", "", original)
original <- gsub(";", "", original)
#original <- gsub(":.*", "", original)

similar <- str_extract(gff_raw$V9, "Similar to (.*?):")
similar <- gsub("Similar to ", "", similar)
similar <- gsub(":", "", similar)

lookup <- cbind(original, similar)

write.table(lookup, file = "data/lookup_ANN_gene_id.txt", sep = "\t", col.names = FALSE, quote=F, row.names = FALSE)

#read in new file
gff <- makeTxDbFromGFF("data/PO2979_Lyrurus_tetrix_black_grouse.annotation_editedscafnames.gff", format="gff3", organism="Lyrurus tetrix") 

## divide up ###

promoters <- promoters(gff, upstream=2000, downstream=200, columns=c("tx_name", "gene_id")) # From NIOO
TSS <- promoters(gff, upstream=300, downstream=50, columns=c("tx_name", "gene_id")) # TSS as in Laine et al., 2016. Nature Communications
downstream <- flank(genes(gff), 10000, start=FALSE, both=FALSE, use.names=TRUE)
upstream <- promoters(genes(gff), upstream=10000, downstream=0)
down <- promoters(genes(gff), upstream=10000, downstream=10000)

exons_gene <- unlist(exonsBy(gff, "gene")) # group exons by genes

introns <- unlist(intronsByTranscript(gff, use.names=TRUE))

fiveUTRs <- unlist(fiveUTRsByTranscript(gff, use.names=TRUE))
threeUTRs <- unlist(threeUTRsByTranscript(gff, use.names=TRUE))

### write out files

export(genes(gff), "output/genes.gff3")
export(promoters, "output/promoters.gff3")
export(TSS, "output/TSS.gff3")
export(downstream, "output/downstream.gff3")
export(upstream, "output/upstream.gff3")

export(exons_gene, "output/exons_gene.gff3")

introns@ranges@NAMES[is.na(introns@ranges@NAMES)]<-"Unknown"
export(introns, "output/introns_transcripts.gff3")

fiveUTRs@ranges@NAMES[is.na(fiveUTRs@ranges@NAMES)]<-"Unknown"
export(fiveUTRs, "output/fiveUTRs.gff3")

threeUTRs@ranges@NAMES[is.na(threeUTRs@ranges@NAMES)]<-"Unknown"
export(threeUTRs, "output/threeUTRs.gff3")
