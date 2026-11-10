pacman::p_load(Rsamtools, GenomicAlignments, genomation,
               GenomicFeatures, rtracklayer, tibble)
pacman::p_load(Biostrings, stringr, dplyr, data.table, genomation)

## ============================================================
## 0. Run BLAST (probe/source sequence only)
## ============================================================

# 1. Build a BLAST database from your reference genome
system("makeblastdb -in data/refgenome/arcgaz_anc_h1.fa -dbtype nucl -out data/refgenome/reference_db")

# 2. Run blastn: probes.fa = query, reference_db = subject

genome_file <- "data/refgenome/arcgaz_anc_h1.fa"
probes <- fread("data/chip/GPL28271-57075.txt")
probe_seqs <- as.data.frame(cbind(probes$ID, probes$SourceSeq))

# Create FASTA lines
fasta_lines_source <- paste0(">", probe_seqs$V1, "\n", probe_seqs$V2)

# Write to file
writeLines(fasta_lines_source, "data/chip/probeseqs.fa")

system("blastn -query data/chip/probeseqs.fa \
-db data/refgenome/reference_db \
-out output/probe_alignment/blast_probe_alignments.txt \
-outfmt 7 \
-evalue 1e-3 \
-word_size 11 \
-num_threads 4")

## ============================================================
## QC + filtering of BLAST alignments
## ============================================================

## 1. Read in BLAST results
blast <- read.delim("output/probe_alignment/blast_probe_alignments.txt", header = FALSE, comment.char = "#",
                    col.names = c("query_acc_ver", "subject_acc_ver", "pct_identity",
                                  "alignment_length", "mismatches", "gap_opens",
                                  "q_start", "q_end", "s_start", "s_end",
                                  "evalue", "bit_score"))

## Add strand info: if s_start > s_end, hit is on the reverse strand
blast <- blast %>%
  mutate(strand = ifelse(s_start > s_end, "-", "+"))

## 2. Bring in probe lengths so we can judge "full-length" hits

probes_fa <- readDNAStringSet("data/chip/probeseqs.fa")
probe_lengths <- data.frame(query_acc_ver = names(probes_fa),
                            probe_length  = width(probes_fa)) # all length of 50

blast <- blast %>%
  full_join(probe_lengths, by = "query_acc_ver") %>%
  mutate(pct_probe_covered = alignment_length / probe_length * 100)

## 3. Basic hard filters before ranking
## require 90% identity + covered

MIN_PCT_IDENTITY <- 90
MIN_PCT_COVERED  <- 90

blast_filt <- blast %>%
  filter(pct_identity >= MIN_PCT_IDENTITY,
         pct_probe_covered >= MIN_PCT_COVERED)

## 4. Per-probe summary: how many hits, is there a clear winner?

## Per-probe hit stats, computed only from filtered hits
hit_stats <- blast_filt %>%
  group_by(query_acc_ver) %>%
  summarise(
    n_hits        = n(),
    max_bit_score = max(bit_score),
    n_top_hits    = sum(bit_score == max_bit_score),   # ties at the top
    .groups = "drop")

per_probe_summary <- blast %>%
  distinct(query_acc_ver) %>%
  left_join(hit_stats, by = "query_acc_ver") %>%
  mutate(
    n_hits     = ifelse(is.na(n_hits), 0, n_hits),
    n_top_hits = ifelse(is.na(n_top_hits), 0, n_top_hits),
    status = case_when(
      n_hits == 0     ~ "no_hit",
      n_top_hits == 1 ~ "unique_best_hit",
      n_top_hits > 1  ~ "ambiguous_tie"
    )
  )

cat("Probe mapping summary:\n")
print(table(per_probe_summary$status))

## 5. THE FILTER: keep exactly one best hit per probe
## Standard approach: rank by bit_score (already length+identity aware),
## break ties by evalue, then by pct_identity. Ties that remain after
## that are genuinely ambiguous and excluded rather than resolved
## arbitrarily.

best_hits <- blast_filt %>%
  group_by(query_acc_ver) %>%
  arrange(desc(bit_score), evalue, desc(pct_identity)) %>%
  dplyr::slice(1) %>%
  ungroup()

best_hits <- best_hits %>%
  left_join(per_probe_summary %>% dplyr::select(query_acc_ver, status),
            by = "query_acc_ver")

unique_hits    <- best_hits %>% filter(status == "unique_best_hit")
ambiguous_hits <- best_hits %>% filter(status == "ambiguous_tie")

cat("\nProbes with one unmistakable best hit:", nrow(unique_hits), "\n")
cat("Probes with tied/ambiguous best hits (excluded):",
    nrow(ambiguous_hits), "\n")

write.csv(unique_hits, "data/chip/probe_unique_best_hits.csv", row.names = FALSE)
write.csv(ambiguous_hits, "data/chip/probe_ambiguous_hits.csv", row.names = FALSE)
write.csv(per_probe_summary, "output/probe_alignment/probe_mapping_summary.csv", row.names = FALSE)

## ============================================================
## FINAL USABLE PROBE LIST
## ============================================================
## No design-sequence "rescue" step: a probe is usable if and only if it
## had one unambiguous best hit. Ambiguous/no-hit probes are excluded.

usable_probes <- unique_hits %>%
  transmute(probe_id = query_acc_ver, chr = subject_acc_ver,
            s_start = s_start, s_end = s_end, strand = strand,
            resolution = "unique_best_hit")

excluded_probes <- per_probe_summary %>%
  filter(status != "unique_best_hit") %>%
  dplyr::select(probe_id = query_acc_ver, status)

cat("\n--- Final usable probe list ---\n")
cat("Usable (unique best hit):", nrow(usable_probes), "\n")
cat("Excluded (ambiguous or no hit):", nrow(excluded_probes), "\n")

write.csv(usable_probes, "output/probe_alignment/probes_final_usable_with_coords.csv", row.names = FALSE)
write.csv(excluded_probes, "output/probe_alignment/probes_excluded_final.csv", row.names = FALSE)

## ============================================================
## PLOTS (QC figures)
## ============================================================

source("scripts/theme_ggplot.R")

## Plot 1: distribution of number of hits per probe (multiplicity)
p1 <- ggplot(per_probe_summary, aes(x = n_hits)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "black") +
  scale_x_continuous(breaks = 0:max(per_probe_summary$n_hits, na.rm = TRUE)) +
  labs(title = "Number of genomic hits per probe",
       x = "Number of hits (post-filter)", y = "Number of probes")

## Plot 2: bit_score distribution, split by whether it's the best hit
##         for a unique vs. ambiguous probe
p2 <- ggplot(best_hits, aes(x = bit_score, fill = status)) +
  geom_histogram(bins = 40, alpha = 0.7, position = "identity") +
  labs(title = "Bit score distribution of best hit per probe",
       x = "Bit score", y = "Number of probes", fill = "Mapping status")

## Plot 3: %identity vs. % of probe covered, for the best hit of each probe
p3 <- ggplot(best_hits, aes(x = pct_probe_covered, y = pct_identity,
                            color = status)) +
  geom_point(alpha = 0.6) +
  labs(title = "Alignment quality of best hit per probe",
       x = "% of probe length covered", y = "% identity", color = "Mapping status")

## Plot 4: overall breakdown of mapping outcome (no hit / unique / ambiguous)
p4 <- ggplot(per_probe_summary, aes(x = status, fill = status)) +
  geom_bar() +
  labs(title = "Overall probe mapping outcome",
       x = NULL, y = "Number of probes") +
  theme(legend.position = "none")

## Plot 5: e-value distribution (log10) for best hits - sanity check
p5 <- ggplot(best_hits, aes(x = evalue)) +
  geom_histogram(bins = 40, fill = "darkorange", color = "black") +
  scale_x_log10() +
  labs(title = "E-value distribution of best hit per probe",
       x = "E-value (log10 scale)", y = "Number of probes")

## Save all plots
ggsave("plots/probes/plot_hits_per_probe.png", p1, width = 12, height = 6, dpi = 300)
ggsave("plots/probes/plot_bitscore_distribution.png", p2, width = 6, height = 4, dpi = 300)
ggsave("plots/probes/plot_identity_vs_coverage.png", p3, width = 6, height = 4, dpi = 300)
ggsave("plots/probes/plot_mapping_outcome.png", p4, width = 6, height = 4, dpi = 300)
ggsave("plots/probes/plot_evalue_distribution.png", p5, width = 6, height = 4, dpi = 300)

## ============================================================
## Extract exact location of the CpG site
## ============================================================
## The probe (SourceSeq) sequence is constructed to always END exactly
## at the CpG - its last two bases are the "CG" - regardless of which
## genomic strand it hits. So the CpG's position within the aligned
## query is simply (probe_length - 1); no need to touch Forward_Sequence
## or worry about flank symmetry at all, since that machinery was only
## ever needed for the (now removed) design-sequence rescue case.

# -----------------------------
# 1. LOAD FINAL USABLE PROBE SET (already has s_start/strand etc.)
# -----------------------------

usable <- read.csv("output/probe_alignment/probes_final_usable_with_coords.csv", stringsAsFactors = FALSE)

# -----------------------------
# 2. LOAD FULL BEST-HIT TABLE (need q_start/q_end/probe_length too)
# -----------------------------

source_hits <- read.csv("data/chip/probe_unique_best_hits.csv", stringsAsFactors = FALSE) %>%
  dplyr::select(probe_id = query_acc_ver,
                q_start, q_end, s_start, s_end,
                strand, probe_length)

# -----------------------------
# 3. CpG-IN-QUERY POSITION + GENOMIC POSITION
# -----------------------------
## For query position i (1-based), BLAST reports q_start/q_end in the
## query's original (un-flipped) orientation; strand is conveyed via
## s_start vs s_end:
##   plus strand:  genomic_pos = s_start + (i - q_start)
##   minus strand: genomic_pos = s_start - (i - q_start)

df <- usable %>%
  dplyr::select(probe_id) %>%
  left_join(source_hits, by = "probe_id") %>%
  mutate(
    CpG_pos_in_probe = probe_length - 1,   # last-but-one base of the probe
    CpG_genomic_pos = ifelse(
      strand == "+",
      s_start + (CpG_pos_in_probe - q_start),
      s_start - (CpG_pos_in_probe - q_start)
    ),
    CpG_outside_alignment = CpG_pos_in_probe < q_start | CpG_pos_in_probe > q_end
  )

if (any(df$CpG_outside_alignment, na.rm = TRUE)) {
  cat("Warning:", sum(df$CpG_outside_alignment, na.rm = TRUE),
      "probes have their CpG site outside the aligned q_start:q_end window",
      "- their CpG_genomic_pos is an extrapolation, treat with caution.\n")
}

# -----------------------------
# 4. FINAL OUTPUT
# -----------------------------

result <- df %>%
  left_join(usable %>% dplyr::select(probe_id, chr), by = "probe_id") %>%
  dplyr::select(probe_id, chr, CpG_genomic_pos, strand, CpG_outside_alignment)

write.csv(result, "output/probe_alignment/aligned_CpG_positions_final.csv",
          row.names = FALSE)

head(result)

## ============================================================
## Add annotation
## ============================================================
## Gene regions

cpgs <- result %>% dplyr::select(c("probe_id", "chr", "CpG_genomic_pos")) %>%
  dplyr::rename(probe = probe_id, CHR = chr, start = CpG_genomic_pos) %>%
  mutate(end = start)

### load annotation data
annotation_dir <- "output/annotation/"

promoter=unique(gffToGRanges(paste0(annotation_dir, "/promoters.gff3")))
genes=unique(gffToGRanges(paste0(annotation_dir, "/genes.gff3")))
TSS=unique(gffToGRanges(paste0(annotation_dir, "/TSS.gff3")))
exons_gene=unique(gffToGRanges(paste0(annotation_dir, "/exons_gene.gff3")))
introns=unique(gffToGRanges(paste0(annotation_dir, "/introns_transcripts.gff3")))
downstream=unique(gffToGRanges(paste0(annotation_dir, "/downstream.gff3")))
upstream=unique(gffToGRanges(paste0(annotation_dir, "/upstream.gff3")))
threeUTR =unique(gffToGRanges(paste0(annotation_dir, "/threeUTRs.gff3")))
fiveUTR=unique(gffToGRanges(paste0(annotation_dir, "/fiveUTRs.gff3")))

#### Annotate ####
cpgs_gr <- as(cpgs, "GRanges")

sig_promoter <- mergeByOverlaps(cpgs_gr, promoter) %>% as.data.frame() %>%
  add_column("region" = "promoter") %>%
  mutate(distance = as.numeric(promoter.end) - as.numeric(cpgs_gr.start) ) %>%
  dplyr::select(c(probe, cpgs_gr.seqnames, cpgs_gr.start, gene_id, region, distance))

sig_gene <- as.data.frame(mergeByOverlaps(cpgs_gr, genes)) %>%
  add_column("region" = "gene") %>%
  mutate(distance = as.numeric(cpgs_gr.start) - as.numeric(genes.start)) %>%
  dplyr::select(c(probe, cpgs_gr.seqnames, cpgs_gr.start, gene_id, region, distance))

sig_tss <- as.data.frame(mergeByOverlaps(cpgs_gr, TSS)) %>%
  add_column("region" = "TSS") %>%
  mutate(distance = as.numeric(TSS.end) - as.numeric(cpgs_gr.start) ) %>%
  dplyr::select(c(probe, cpgs_gr.seqnames, cpgs_gr.start, gene_id, region, distance))

sig_exon <- as.data.frame(mergeByOverlaps(cpgs_gr, exons_gene)) %>%
  add_column("region" = "exon") %>%
  mutate(distance = as.numeric(cpgs_gr.start) - as.numeric(exons_gene.start)) %>%
  dplyr::select(c(probe, cpgs_gr.seqnames,cpgs_gr.start,  ID, region, distance)) %>% dplyr::rename(gene_id=ID)

sig_intron <- as.data.frame(mergeByOverlaps(cpgs_gr, introns))  %>%
  add_column("region" = "intron") %>%
  mutate(distance = as.numeric(cpgs_gr.start) - as.numeric(introns.start)) %>%
  dplyr::select(c(probe, cpgs_gr.seqnames, cpgs_gr.start, ID, region, distance)) %>% dplyr::rename(gene_id=ID)

sig_down <- mergeByOverlaps(downstream, cpgs_gr)
sig_down <- as.data.frame(sig_down@listData)
sig_down <- sig_down %>% add_column("region" = "downstream") %>%
  mutate(distance = as.numeric(cpgs_gr.start) - as.numeric(downstream.start)) %>%
  dplyr::select(c(probe, cpgs_gr.seqnames, cpgs_gr.start, gene_id, region, distance))

sig_up <- mergeByOverlaps(upstream, cpgs_gr)
sig_up <- as.data.frame(sig_up@listData)
sig_up <- sig_up %>% add_column("region" = "upstream") %>%
  mutate(distance =  as.numeric(upstream.end) - as.numeric(cpgs_gr.start)) %>%
  dplyr::select(c(probe, cpgs_gr.seqnames, cpgs_gr.start, gene_id, region, distance))

sig_threeUTR <- as.data.frame(mergeByOverlaps(cpgs_gr, threeUTR))  %>%
  add_column("region" = "threeUTR") %>%
  mutate(distance =  as.numeric(threeUTR.start) - as.numeric(cpgs_gr.start)) %>%
  dplyr::select(c(probe, cpgs_gr.seqnames, cpgs_gr.start, ID, region, distance))  %>% dplyr::rename(gene_id=ID)

sig_fiveUTR <- as.data.frame(mergeByOverlaps(cpgs_gr, fiveUTR))  %>%
  add_column("region" = "fiveUTR") %>%
  mutate(distance =  as.numeric(cpgs_gr.start) - as.numeric(fiveUTR.start)) %>%
  dplyr::select(c(probe, cpgs_gr.seqnames, cpgs_gr.start, ID, region, distance))  %>% dplyr::rename(gene_id=ID)

cpgs_annotated_raw <- rbind(sig_promoter, sig_gene,
                            sig_tss, sig_exon, sig_intron, sig_down,
                            sig_up, sig_threeUTR,  sig_fiveUTR)

summary(as.factor(cpgs_annotated_raw$region))

save(cpgs_annotated_raw, file="output/probe_alignment/annotated_probes.RData")

#### Priority workflow: TSS > promoter > exon/intron > down/up ####

prioritize_region <- function(region) {
  # Create a lookup table for region priorities
  priority_table <- c(TSS = 1, promoter = 2, exon = 3, intron = 3, downstream = 4, upstream = 4, fiveUTR = 5, threeUTR = 5, gene = 6)
  
  # Get the priority for the given region
  priority <- priority_table[region]
  
  # Handle missing regions (assign a low priority)
  priority[is.na(priority)] <- 7
  
  priority
}

cpgs_annotated_correct <- cpgs_annotated_raw %>%
  group_by(probe) %>% #doesn't really matter to group it by gene id, same priority applies
  mutate(region_priority = prioritize_region(region)) %>%
  # Select the row with the highest priority (lowest numeric value)
  slice_min(region_priority, with_ties=T) %>%
  # If multiple rows have the same priority (the case for up/downstream), select the one with the lowest distance
  slice_min(distance, with_ties=T) %>%
  ungroup() %>%
  dplyr::select(-region_priority)

### merge with 'similar to' column to get gene IDs ####
lookup <- fread("data/refgenome/lookup_ANN_gene_id.txt")
names(lookup) <- c("original", "transcript", "similar")

cpgs_annotated_id <- left_join(cpgs_annotated_correct, lookup[,c("original", "similar")], by = c("gene_id" = "original"))
cpgs_annotated_id <- left_join(cpgs_annotated_id, lookup[,c("transcript", "similar")], by = c("gene_id" = "transcript"))

cpgs_annotated_id <- cpgs_annotated_id %>% mutate(similar = case_when(
  is.na(similar.x) ~ similar.y,
  is.na(similar.y) ~ similar.x
))

cpgs_annotated_id$similar.x <- NULL
cpgs_annotated_id$similar.y <- NULL

cpgs_annotated_id$similar <- toupper(cpgs_annotated_id$similar)

# add those that weren't annotated
`%!in%` = Negate(`%in%`)
unannotated <- subset(cpgs, probe %!in% cpgs_annotated_id$probe)

#add chr/pos

unannotated <- data.frame(probe = unannotated$probe,
                          cpgs_gr.seqnames = unannotated$CHR,
                          cpgs_gr.start = unannotated$start,
                          gene_id = NA,
                          region = NA,
                          distance = NA,
                          similar = "Unannotated")

# add to big DF
cpgs_annotated_id <- rbind(cpgs_annotated_id, unannotated)

save(cpgs_annotated_id, file = "output/probe_alignment/aligned_probes_annotated.RData")
