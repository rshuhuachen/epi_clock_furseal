### annotate ####
##### In this script we will separate the gff file into regions of interest based on the great tit ########

#### Packages #####
#remotes::install_github("jasongraf1/JGmisc")
pacman::p_load(BiocManager, rtracklayer, GenomicFeatures, BiocGenerics, data.table, txdbmaker, string, dplyr)

#### Genome data ####
# make a look up list to match ANN* to 'similar to' proteins
gtf <- read.delim("data/refgenome/arcGaz4_h1_annotation.gtf", header = FALSE, comment.char = "#", col.names = c("seqnames","source","feature","start","end",
                                                                                                                "score","strand","frame","attribute"))

original = str_extract(gtf$attribute, "gene_id(.*?);")
original <- gsub("gene_id ", "", original)
original <- gsub(";", "", original)

transcript = str_extract(gtf$attribute, "transcript_id(.*?);")
transcript <- gsub("transcript_id ", "", transcript)
transcript <- gsub(";", "", transcript)

similar <- str_extract(gtf$attribute, "Similar to (.*?):")
similar <- gsub("Similar to ", "", similar)
similar <- gsub(":", "", similar)

lookup <- cbind(original, transcript, similar)

lookup <- subset(lookup, !is.na(similar) & !is.na(transcript))
lookup <- unique(lookup)
write.table(lookup, file = "data/refgenome/lookup_ANN_gene_id.txt", sep = "\t", col.names = FALSE, quote=F, row.names = FALSE)

#read in new file
gtf <- txdbmaker::makeTxDbFromGFF("data/refgenome/arcGaz4_h1_annotation.gtf", format="gtf", organism="Arctocephalus gazella") 

## divide up ###

promoters <- promoters(gtf, upstream=2000, downstream=200, columns=c("tx_name", "gene_id")) # From NIOO
TSS <- promoters(gtf, upstream=300, downstream=50, columns=c("tx_name", "gene_id")) # TSS as in Laine et al., 2016. Nature Communications
downstream <- flank(genes(gtf), 10000, start=FALSE, both=FALSE, use.names=TRUE)
upstream <- promoters(genes(gtf), upstream=10000, downstream=0)

exons_gene <- unlist(exonsBy(gtf, "gene")) # group exons by genes

introns <- unlist(intronsByTranscript(gtf, use.names=TRUE))

fiveUTRs <- unlist(fiveUTRsByTranscript(gtf, use.names=TRUE))
threeUTRs <- unlist(threeUTRsByTranscript(gtf, use.names=TRUE))

### write out files

export(genes(gtf), "output/annotation/genes.gff3")
export(promoters, "output/annotation/promoters.gff3")
export(TSS, "output/annotation/TSS.gff3")
export(downstream, "output/annotation/downstream.gff3")
export(upstream, "output/annotation/upstream.gff3")

export(exons_gene, "output/annotation/exons_gene.gff3")

introns@ranges@NAMES[is.na(introns@ranges@NAMES)]<-"Unknown"
export(introns, "output/annotation/introns_transcripts.gff3")

fiveUTRs@ranges@NAMES[is.na(fiveUTRs@ranges@NAMES)]<-"Unknown"
export(fiveUTRs, "output/annotation/fiveUTRs.gff3")

threeUTRs@ranges@NAMES[is.na(threeUTRs@ranges@NAMES)]<-"Unknown"
export(threeUTRs, "output/annotation/threeUTRs.gff3")