pacman::p_load(stringr, dplyr, data.table, Rsamtools, GenomicAlignments, genomation,GenomicFeatures, rtracklayer, tibble)


## 0. Run BLAST 

# 1. Build a BLAST database from your reference genome
system("makeblastdb -in data/refgenome/arcgaz_anc_h1.fa -dbtype nucl -out data/refgenome/reference_db")

# 2. Run blastn: probes.fa = query, reference_db = subject

genome_file <- "data/refgenome/arcgaz_anc_h1.fa"
probes <- fread("data/chip/GPL28271-57075.txt")
probe_seqs <- as.data.frame(cbind(probes$ID, probes$SourceSeq))
probe_seqs_full <- as.data.frame(cbind(probes$ID, probes$Design_Sequence)) 

# Create FASTA lines
fasta_lines_source <- paste0(">", probe_seqs$V1, "\n", probe_seqs$V2)
fasta_lines_design <- paste0(">", probe_seqs_full$V1, "\n", probe_seqs_full$V2)

# Write to file
writeLines(fasta_lines_source, "data/chip/probeseqs.fa")
writeLines(fasta_lines_design, "data/chip/probeseqs_design.fa")

system("blastn -query data/chip/probeseqs.fa \
-db data/refgenome/reference_db \
-out output/probe_alignment/blast_probe_alignments.txt \
-outfmt 7 \
-evalue 1e-3 \
-word_size 11 \
-num_threads 4")

system("blastn -query data/chip/probeseqs_design.fa \
  -db data/refgenome/reference_db \
  -out output/probe_alignment/blast_probe_alignments_design.txt \
  -outfmt 7 \
  -evalue 1e-3 \
  -word_size 11 \
  -num_threads 4") # this is done just to see if ambiguous alignments (see below) might be solved using a longer sequence

# QC + filtering of blast alignments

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

probes <- readDNAStringSet("data/chip/probeseqs.fa")
probe_lengths <- data.frame(query_acc_ver = names(probes),
                            probe_length  = width(probes)) #all length of 50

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
## that are genuinely ambiguous and reported separately rather than
## resolved arbitrarily.

best_hits <- blast_filt %>%
  group_by(query_acc_ver) %>%
  arrange(desc(bit_score), evalue, desc(pct_identity)) %>%
  dplyr::slice(1) %>%
  ungroup()

## Flag which of these "best hits" are only best by a coin flip
# (i.e. came from a query with n_top_hits > 1)
best_hits <- best_hits %>%
  left_join(per_probe_summary %>% dplyr::select(query_acc_ver, status),
            by = "query_acc_ver")

unique_hits    <- best_hits %>% filter(status == "unique_best_hit")
ambiguous_hits <- best_hits %>% filter(status == "ambiguous_tie")

cat("\nProbes with one unmistakable best hit:", nrow(unique_hits), "\n")
cat("Probes with tied/ambiguous best hits (recommend excluding):",
    nrow(ambiguous_hits), "\n")

write.csv(unique_hits, "data/chip/probe_unique_best_hits.csv", row.names = FALSE)
write.csv(ambiguous_hits, "data/chip/probe_ambiguous_hits.csv", row.names = FALSE)
write.csv(per_probe_summary, "output/probe_alignment/probe_mapping_summary.csv", row.names = FALSE)

## Can we solve ambiguous hits with longer alignments?? ##

blast_design <- read.delim("output/probe_alignment/blast_probe_alignments_design.txt", header = FALSE, comment.char = "#", 
                    col.names = c("query_acc_ver", "subject_acc_ver", "pct_identity",
                                  "alignment_length", "mismatches", "gap_opens",
                                  "q_start", "q_end", "s_start", "s_end",
                                  "evalue", "bit_score"))

blast_design <- blast_design %>%
  mutate(strand = ifelse(s_start > s_end, "-", "+"))

blast_design_filt <- blast_design %>%
  mutate(pct_probe_covered = alignment_length / 121 * 100) %>% 
  filter(pct_identity >= 90,
         pct_probe_covered >= 90)


## Per-probe hit stats, computed only from filtered hits
hit_stats_design <- blast_design_filt %>%
  group_by(query_acc_ver) %>%
  summarise(
    n_hits        = n(),
    max_bit_score = max(bit_score),
    n_top_hits    = sum(bit_score == max_bit_score),   # ties at the top
    .groups = "drop")

per_probe_summary_design <- blast_design %>%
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
print(table(per_probe_summary_design$status))


## 5. THE FILTER: keep exactly one best hit per probe

best_hits_design <- blast_design_filt %>%
  group_by(query_acc_ver) %>%
  arrange(desc(bit_score), evalue, desc(pct_identity)) %>%
  dplyr::slice(1) %>%
  ungroup()

## Flag which of these "best hits" are only best by a coin flip
# (i.e. came from a query with n_top_hits > 1)
best_hits_design <- best_hits_design %>%
  left_join(per_probe_summary %>% dplyr::select(query_acc_ver, status),
            by = "query_acc_ver")

unique_hits_design    <- best_hits_design %>% filter(status == "unique_best_hit")
ambiguous_hits_design <- best_hits_design %>% filter(status == "ambiguous_tie")

cat("\nProbes (design) with one unmistakable best hit:", nrow(unique_hits), "\n")
cat("Probes (design) with tied/ambiguous best hits (recommend excluding):",
    nrow(ambiguous_hits_design), "\n")


write.csv(unique_hits_design, "data/chip/probe_unique_best_hits_design.csv", row.names = FALSE)
write.csv(ambiguous_hits_design, "data/chip/probe_ambiguous_hits.csv_design", row.names = FALSE)
write.csv(per_probe_summary_design, "output/probe_alignment/probe_mapping_summary_design.csv", row.names = FALSE)

#### Merge two alignment files and sanity-check / fix ####
## ============================================================
## Compare probe alignment outcomes: source sequence vs.
## design sequence, both run through the same
## BLAST + filtering pipeline 
##
## Goal: see whether probes that were ambiguous or unmapped using
## the short (50bp) probe sequence can be resolved using the longer
## (121bp) design/context sequence, and check agreement where both
## gave a unique hit.
## ============================================================

# -----------------------------
# 1. LOAD SOURCE-SEQUENCE (V5 / probe) RESULTS
# -----------------------------

source_summary <- read.csv("output/probe_alignment/probe_mapping_summary.csv", stringsAsFactors = FALSE) %>%
  dplyr::rename(status_source = status, n_hits_source = n_hits,
         n_top_hits_source = n_top_hits)

source_best <- read.csv("data/chip/probe_unique_best_hits.csv", stringsAsFactors = FALSE) %>%
  dplyr::select(probe_id = query_acc_ver, chr_source = subject_acc_ver,
                s_start_source = s_start, s_end_source = s_end,
                strand_source = strand, bit_score_source = bit_score)

# -----------------------------
# 2. LOAD DESIGN-SEQUENCE (V2/V3/V4 context) RESULTS
# -----------------------------
## Adjust these filenames to whatever you named the output of running
## the same filtering script on the design/context sequence alignment.

design_summary <- read.csv("output/probe_alignment/probe_mapping_summary_design.csv", stringsAsFactors = FALSE) %>%
  dplyr::rename(status_design = status, n_hits_design = n_hits,
         n_top_hits_design = n_top_hits)

design_best <- read.csv("data/chip/probe_unique_best_hits_design.csv", stringsAsFactors = FALSE) %>%
  dplyr::select(probe_id = query_acc_ver, chr_design = subject_acc_ver,
                s_start_design = s_start, s_end_design = s_end,
                strand_design = strand, bit_score_design = bit_score)

# -----------------------------
# 3. MERGE STATUS FROM BOTH ALIGNMENTS
# -----------------------------

comparison <- full_join(
  source_summary %>% dplyr::select(probe_id = query_acc_ver, status_source),
  design_summary %>% dplyr::select(probe_id = query_acc_ver, status_design),
  by = "probe_id"
)

comparison <- comparison %>%
  mutate(category = case_when(
    status_source == "unique_best_hit" & status_design == "unique_best_hit" ~ "unique_in_both",
    status_source == "unique_best_hit" & status_design != "unique_best_hit" ~ "unique_source_only",
    status_source != "unique_best_hit" & status_design == "unique_best_hit"  ~ "rescued_by_design",
    TRUE                                                                    ~ "unresolved_in_both"
  ))

cat("Source vs. design mapping outcome:\n")
print(table(comparison$category))

# -----------------------------
# 4. PROBES RESCUED BY THE DESIGN SEQUENCE
# -----------------------------
## i.e. ambiguous or unmapped with the 50bp probe, but a single clean
## hit with the 121bp context sequence.

rescued <- comparison %>%
  filter(category == "rescued_by_design") %>%
  left_join(design_best, by = "probe_id")

#none!

# -----------------------------
# 5. AGREEMENT CHECK: PROBES UNIQUE IN BOTH ALIGNMENTS
# -----------------------------
## A probe being "unique" in both alignments individually doesn't
## guarantee they point to the same place. Check same chromosome, and
## that the (short) source hit falls within the (longer) design hit's
## span, since the design sequence is the probe plus flanking sequence.

agreement <- comparison %>%
  filter(category == "unique_in_both") %>%
  left_join(source_best, by = "probe_id") %>%
  left_join(design_best, by = "probe_id") %>%
  mutate(
    same_chr    = chr_source == chr_design,
    design_min  = pmin(s_start_design, s_end_design),
    design_max  = pmax(s_start_design, s_end_design),
    source_min  = pmin(s_start_source, s_end_source),
    source_max  = pmax(s_start_source, s_end_source),
    # small buffer (5bp) to tolerate minor start/end trimming differences
    agrees = same_chr &
      source_min >= (design_min - 5) &
      source_max <= (design_max + 5)
  )

cat("\nProbes unique in both source and design alignments:", nrow(agreement), "\n")
cat("Of these, agreeing on the same locus:", sum(agreement$agrees, na.rm = TRUE), "\n")
cat("Disagreeing (different locus despite both being 'unique'):",
    sum(!agreement$agrees, na.rm = TRUE), "\n")

disagreements <- agreement %>% filter(!agrees)
write.csv(disagreements, "output/probe_alignment/probes_disagreeing_source_vs_design.csv", row.names = FALSE)
write.csv(agreement, "output/probe_alignment/probes_agreement_source_vs_design.csv", row.names = FALSE)

# -----------------------------
# 6. FULL SUMMARY TABLE
# -----------------------------

write.csv(comparison, "output/probe_alignment/source_vs_design_agreement_summary.csv", row.names = FALSE)

# -----------------------------
# 7. FINAL USABLE PROBE LIST
# -----------------------------
## Rule: a probe is "usable" if either
##   (a) it was unique in both alignments AND they agree on locus, or
##   (b) it was rescued by the design sequence (ambiguous/no-hit with the
##       probe alone, but a single clean hit with the extended context)
## Probes where source and design DISAGREE on locus are explicitly
## excluded, rather than resolved by picking the higher bit score -
## bit score isn't comparable across sequences of different length
## (121bp design vs. 50bp source), so it would just systematically
## favor the longer sequence rather than the correct one. Disagreement
## is treated as contradictory evidence and the probe is dropped.

disagreeing_ids <- disagreements$probe_id

agreeing_unique <- agreement %>%
  filter(agrees) %>%
  transmute(probe_id, chr = chr_source, s_start = s_start_source,
            s_end = s_end_source, strand = strand_source,
            resolution = "unique_in_both_agree")

rescued_final <- rescued %>%
  filter(!probe_id %in% disagreeing_ids) %>%
  transmute(probe_id, chr = chr_design, s_start = s_start_design,
            s_end = s_end_design, strand = strand_design,
            resolution = "rescued_by_design")

usable_probes <- bind_rows(agreeing_unique, rescued_final) %>%
  filter(!probe_id %in% disagreeing_ids)

excluded_probes <- comparison %>%
  filter(probe_id %in% disagreeing_ids | category == "unresolved_in_both") %>%
  dplyr::select(probe_id, status_source, status_design, category)

cat("\n--- Final usable probe list ---\n")
cat("Usable (unique_in_both & agree, or rescued by design):", nrow(usable_probes), "\n")
cat("Excluded (disagreement or unresolved in both):", nrow(excluded_probes), "\n")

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

## Plot 5: e-value distribution (log10) for best hits — sanity check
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


### Extract exact location of the CpG site ####
## ============================================================
## Extract CpG position (in-probe + genomic) for each probe in the
## FINAL usable probe set (source-sequence hits that agree with the
## design-sequence hit, plus probes rescued by the design sequence).
##
## CpG location is always anchored to the [CG] bracket annotation in
## 'Forward_Sequence' in the manifest - see note in step 4 on why this
## single reference point works for both the source (V5/probe) and
## design (V2/V3/V4 context) alignments.
## ============================================================

library(data.table)
library(dplyr)
library(stringr)

# -----------------------------
# 1. LOAD MANIFEST + LOCATE [CG] IN FORWARD_SEQUENCE
# -----------------------------

probes <- fread("data/chip/GPL28271-57075.txt")

get_cpg_pos <- function(seq) {
  # 1-based position of the 'C' in the bracketed "[CG]" within Forward_Sequence
  loc <- str_locate(seq, "\\[CG\\]")
  return(loc[1])
}

probes$CpG_pos_in_Forward_Sequence <- sapply(probes$Forward_Sequence, get_cpg_pos)
probes$clean_forward_seq <- gsub("\\[|\\]", "", probes$Forward_Sequence)

## Quick symmetry diagnostic: the design/context sequence is only safe to
## reuse this single CpG index for (see step 4) if the flanking sequence is
## the same length on both sides of the CpG. Flag any probe where it isn't,
## so those can be spot-checked rather than silently trusted.
probes <- probes %>%
  mutate(
    upstream_len   = CpG_pos_in_Forward_Sequence - 1,
    downstream_len = nchar(clean_forward_seq) - CpG_pos_in_Forward_Sequence - 1,
    flank_symmetric = upstream_len == downstream_len
  )

# -----------------------------
# 2. LOAD FINAL USABLE PROBE SET
# -----------------------------
## Output of the source-vs-design comparison script: each probe here is
## either (a) unique in both alignments and they agree on locus, or
## (b) rescued by the design sequence. Disagreeing/unresolved probes were
## already excluded there.

usable <- read.csv("output/probe_alignment/probes_final_usable_with_coords.csv", stringsAsFactors = FALSE)

# -----------------------------
# 3. LOAD FULL BEST-HIT TABLES (need q_start/q_end/probe_length, not just
#    the final chosen coordinates)
# -----------------------------

source_hits <- read.csv("data/chip/probe_unique_best_hits.csv", stringsAsFactors = FALSE) %>%
  dplyr::select(probe_id = query_acc_ver,
                q_start_source = q_start, q_end_source = q_end,
                s_start_source = s_start, s_end_source = s_end,
                strand_source = strand, probe_length_source = probe_length)

design_hits <- read.csv("data/chip/probe_unique_best_hits_design.csv", stringsAsFactors = FALSE) %>%
  mutate(probe_length=22) %>%
  dplyr::select(probe_id = query_acc_ver,
                q_start_design = q_start, q_end_design = q_end,
                s_start_design = s_start, s_end_design = s_end,
                strand_design = strand, probe_length_design = probe_length)

# -----------------------------
# 4. PICK THE RIGHT ALIGNMENT COORDINATES + CpG-IN-QUERY POSITION PER PROBE
# -----------------------------
## Two cases, based on `resolution`:
##
## (a) "unique_in_both_agree" -> use the SOURCE (V5/probe, 50bp) alignment.
##     V5 is constructed to always END exactly at the CpG (its last two
##     bases are the "CG"), regardless of which genomic strand it hits -
##     so the CpG's position within the aligned query is simply
##     (probe_length_source - 1), no need to touch Forward_Sequence at all.
##
## (b) "rescued_by_design" -> use the DESIGN (121bp context) alignment.
##     Unlike V5, the design sequence has genomic context on BOTH sides of
##     the CpG, and which of V2/V3/V4 was actually submitted to BLAST can
##     vary per probe (forward vs. reverse complement). However, because
##     the context is symmetric-flanked and "CG" is its own reverse
##     complement, the CpG sits at the SAME index whether the forward or
##     reverse-complement version of the context was aligned. That means
##     the bracket position measured directly in Forward_Sequence
##     (CpG_pos_in_Forward_Sequence, step 1) is valid as the CpG-in-query
##     position for the design alignment too - PROVIDED the flank is
##     symmetric (flagged in step 1 if not).

df <- usable %>%
  left_join(source_hits, by = "probe_id") %>%
  left_join(design_hits, by = "probe_id") %>%
  left_join(probes %>% dplyr::select(ID, CpG_pos_in_Forward_Sequence, flank_symmetric),
            by = c("probe_id" = "ID")) %>%
  mutate(
    q_start = ifelse(resolution == "unique_in_both_agree", q_start_source, q_start_design),
    q_end   = ifelse(resolution == "unique_in_both_agree", q_end_source,   q_end_design),
    s_start = ifelse(resolution == "unique_in_both_agree", s_start_source, s_start_design),
    strand_used = ifelse(resolution == "unique_in_both_agree", strand_source, strand_design),
    CpG_pos_in_probe = ifelse(
      resolution == "unique_in_both_agree",
      probe_length_source - 1,          # last-but-one base of the 50bp probe
      CpG_pos_in_Forward_Sequence        # bracket position, valid via symmetry (case b)
    )
  )

# -----------------------------
# 5. CALCULATE CpG GENOMIC POSITION
# -----------------------------
## Same logic as before: BLAST reports q_start/q_end in the query's
## original (un-flipped) orientation; strand is conveyed via s_start vs
## s_end. For query position i (1-based):
##   plus strand:  genomic_pos = s_start + (i - q_start)
##   minus strand: genomic_pos = s_start - (i - q_start)

df <- df %>%
  mutate(
    CpG_genomic_pos = ifelse(
      strand_used == "+",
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

if (any(df$resolution == "rescued_by_design" & !df$flank_symmetric, na.rm = TRUE)) {
  n_flag <- sum(df$resolution == "rescued_by_design" & !df$flank_symmetric, na.rm = TRUE)
  cat("Warning:", n_flag,
      "rescued-by-design probes have asymmetric flanking sequence -",
      "their CpG_genomic_pos relies on the symmetry assumption and should",
      "be spot-checked manually.\n")
}

# -----------------------------
# 6. FINAL OUTPUT
# -----------------------------

result <- df %>%
  dplyr::select(probe_id, chr, CpG_genomic_pos, strand = strand_used,
                resolution, CpG_outside_alignment, flank_symmetric)

write.csv(result, "output/probe_alignment/aligned_CpG_positions_final.csv",
          row.names = FALSE)

head(result)

#### add annotation #####

####### Gene regions ###########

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

#promoter <- subset(promoter, ID != "ANN20946-RA") #one cpg matches 2 annotations, error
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
