pacman::p_load(stringr, dplyr, data.table, Rsamtools, GenomicAlignments)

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
write.csv(per_probe_summary, "output/probe_alignment_probe_mapping_summary.csv", row.names = FALSE)


## Can we solve ambiguous hits with longer alignments?? ##

blast_design <- read.delim("output/probe_alignment/blast_probe_alignments_design.txt", header = FALSE, comment.char = "#", 
                    col.names = c("query_acc_ver", "subject_acc_ver", "pct_identity",
                                  "alignment_length", "mismatches", "gap_opens",
                                  "q_start", "q_end", "s_start", "s_end",
                                  "evalue", "bit_score"))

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

best_hits_design <- blast_filt_design %>%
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

ambiguous_hits_design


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

library(dplyr)

# -----------------------------
# 1. LOAD SOURCE-SEQUENCE (V5 / probe) RESULTS
# -----------------------------

source_summary <- read.csv("output/probe_alignment/probe_mapping_summary.csv", stringsAsFactors = FALSE) %>%
  rename(status_source = status, n_hits_source = n_hits,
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
  rename(status_design = status, n_hits_design = n_hits,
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

cat("\nProbes rescued by design sequence:", nrow(rescued), "\n")
write.csv(rescued, "probes_rescued_by_design_sequence.csv", row.names = FALSE)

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
write.csv(disagreements, "probes_disagreeing_source_vs_design.csv", row.names = FALSE)
write.csv(agreement, "probes_agreement_source_vs_design.csv", row.names = FALSE)

# -----------------------------
# 6. FULL SUMMARY TABLE
# -----------------------------

write.csv(comparison, "source_vs_design_agreement_summary.csv", row.names = FALSE)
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
ggsave("plots/probes/plot_hits_per_probe.png", p1, width = 6, height = 4, dpi = 300)
ggsave("plots/probes/plot_bitscore_distribution.png", p2, width = 6, height = 4, dpi = 300)
ggsave("plots/probes/plot_identity_vs_coverage.png", p3, width = 6, height = 4, dpi = 300)
ggsave("plots/probes/plot_mapping_outcome.png", p4, width = 6, height = 4, dpi = 300)
ggsave("plots/probes/plot_evalue_distribution.png", p5, width = 6, height = 4, dpi = 300)


### Extract exact location of the CpG site ####

# -----------------------------
# 1. LOAD DATA
# -----------------------------

probes <- fread("data/chip/GPL28271-57075.txt")

# Output of the filtering script from before: one best hit per probe,
# already restricted to unambiguous (non-tied) mappings.
unique_hits <- read.csv("data/chip/probe_unique_best_hits.csv", stringsAsFactors = FALSE)

# -----------------------------
# 2. READ PROBE FILE
# -----------------------------

# Take the read stored in "Forward_Sequence"
# This sequence contains [CG] which indicates the exact location of the target CpG

# -----------------------------
# 3. EXTRACT CpG POSITION IN PROBE
# -----------------------------

get_cpg_pos <- function(seq) {
  # find "[CG]" explicitly
  loc <- str_locate(seq, "\\[CG\\]")
  return(loc[1])  # position of '[' (start of CpG) in the *bracketed* string
}

probes$CpG_pos_in_probe <- sapply(probes$Forward_Sequence, get_cpg_pos)

# -----------------------------
# 4. CLEAN SEQUENCE (remove [ ])
# -----------------------------

probes$clean_seq <- gsub("\\[|\\]", "", probes$Forward_Sequence)

# -----------------------------
# 5. MERGE BLAST HITS + PROBE INFO
# -----------------------------

df <- unique_hits %>%
  left_join(probes[,c("ID", "Forward_Sequence")], by = c("query_acc_ver" = "ID"))

# -----------------------------
# 6. CALCULATE CpG GENOMIC POSITION
# -----------------------------
## BLAST always reports q_start/q_end in the query's original 5'->3'
## orientation (unlike a BAM SEQ field, which is reverse-complemented
## for minus-strand hits). Strand is instead conveyed purely through
## s_start vs s_end (s_start > s_end == minus strand, as added in the
## filtering script).
##
## For a probe position i (1-based, in the original, unclipped probe):
##   plus strand:  genomic_pos = s_start + (i - q_start)
##   minus strand: genomic_pos = s_start - (i - q_start)
##
## This assumes the alignment is collinear/ungapped between q_start and
## the CpG position, which holds well given the >=90% identity/coverage
## filter already applied — but if the CpG bracket falls outside the
## aligned q_start:q_end window (i.e. in a soft-clipped, unaligned
## overhang), treat that position as an extrapolation, flagged below.

df <- df %>%
  mutate(
    CpG_genomic_pos = ifelse(
      strand == "+",
      s_start + (CpG_pos_in_probe - q_start),
      s_start - (CpG_pos_in_probe - q_start)
    ),
    CpG_outside_alignment = CpG_pos_in_probe < q_start | CpG_pos_in_probe > q_end
  )

if (any(df$CpG_outside_alignment, na.rm = TRUE)) {
  cat("Warning:", sum(df$CpG_outside_alignment, na.rm = TRUE),
      "probes have their [CG] site outside the aligned q_start:q_end window",
      "- their CpG_genomic_pos is an extrapolation, treat with caution.\n")
}

# -----------------------------
# 7. FINAL OUTPUT
# -----------------------------

result <- df %>%
  dplyr::select(probe_id = query_acc_ver, chr = subject_acc_ver,
                CpG_genomic_pos, strand, CpG_outside_alignment,
                pct_identity, bit_score)

# Save
write.csv(result, "output/probe_alignment/aligned_CpG_positions_from_probes.csv",
          row.names = FALSE)

head(result)

