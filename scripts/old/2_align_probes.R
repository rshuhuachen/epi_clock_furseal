pacman::p_load(stringr, dplyr, data.table, Rsamtools, GenomicAlignments)
# 
# # -----------------------------
# # 1. LOAD DATA
# # -----------------------------
# 
# probes <- fread("data/chip/GPL28271-57075.txt")
# bam_file <- "output/probe_alignment/bismark_output/probeseqs.fa_bismark_bt2.bam"
# 
# 
# # -----------------------------
# # 2. READ BAM FILE
# # -----------------------------
# 
# param <- ScanBamParam(
#   what = c("qname", "flag", "rname", "pos", "seq")
# )
# 
# bam <- scanBam(bam_file, param = param)[[1]]
# 
# bam_df <- data.frame(
#   probe_id = bam$qname,
#   flag     = bam$flag,
#   chr      = as.character(bam$rname),
#   pos      = bam$pos,
#   seq      = as.character(bam$seq),
#   stringsAsFactors = FALSE
# )
# 
# # -----------------------------
# # 3. READ PROBE FILE
# # -----------------------------
# 
# # Take the read stored in "Forward_Sequence"
# # This sequence contains [CG] which indicates the exact locatiaon of the target CpG
# 
# # -----------------------------
# # 4. EXTRACT CpG POSITION IN PROBE
# # -----------------------------
# 
# get_cpg_pos <- function(seq) {
#   # find "[CG]" explicitly
#   loc <- str_locate(seq, "\\[CG\\]")
#   return(loc[1])  # position of '[' (start of CpG)
# }
# 
# probes$CpG_pos_in_probe <- sapply(probes$Forward_Sequence, get_cpg_pos)
# 
# # -----------------------------
# # 5. CLEAN SEQUENCE (remove [ ])
# # -----------------------------
# 
# probes$clean_seq <- gsub("\\[|\\]", "", probes$Forward_Sequence)
# 
# # -----------------------------
# # 6. MERGE BAM + PROBE INFO
# # -----------------------------
# 
# df <- bam_df %>%
#   left_join(probes, by = c("probe_id" = "ID"))
# 
# # -----------------------------
# # 7. DETERMINE STRAND FROM FLAG
# # -----------------------------
# 
# df$strand <- ifelse(df$flag == 16, "-", "+")
# 
# # -----------------------------
# # 8. CALCULATE CpG GENOMIC POSITION
# # -----------------------------
# 
# read_length <- nchar(df$seq)
# 
# df <- df %>%
#   mutate(
#     CpG_genomic_pos = ifelse(
#       strand == "+",
#       pos + CpG_pos_in_probe - 1,
#       pos + (read_length - CpG_pos_in_probe)
#     )
#   )
# 
# # -----------------------------
# # 9. FINAL OUTPUT
# # -----------------------------
# 
# result <- df %>%
#   dplyr::select(probe_id, chr, CpG_genomic_pos, strand)
# 
# # Save
# write.csv(result, "output/probe_alignment/aligned_CpG_positions_from_probes.csv", row.names = FALSE)
# 
# head(result)

## ============================================================
## QC + filtering of blastn probe-vs-genome alignments
## Expects blastn run with -outfmt 6 (or 7, comments are skipped)
## ============================================================

library(dplyr)
library(ggplot2)
library(Biostrings)   # only needed to get total probe count / probe lengths

## ---- 1. Read in BLAST results -------------------------------------------
blast <- read.delim("output/probe_alignment/blast_probe_alignments.txt", header = FALSE, comment.char = "#", 
                    col.names = c("query_acc_ver", "subject_acc_ver", "pct_identity",
                                  "alignment_length", "mismatches", "gap_opens",
                                  "q_start", "q_end", "s_start", "s_end",
                                  "evalue", "bit_score"))

## Add strand info: if s_start > s_end, hit is on the reverse strand
blast <- blast %>%
  mutate(strand = ifelse(s_start > s_end, "-", "+"))

## ---- 2. Bring in probe lengths so we can judge "full-length" hits -------

probes <- readDNAStringSet("data/chip/probeseqs.fa")
probe_lengths <- data.frame(query_acc_ver = names(probes),
                            probe_length  = width(probes)) #all length of 50

blast <- blast %>%
  full_join(probe_lengths, by = "query_acc_ver") %>%
  mutate(pct_probe_covered = alignment_length / probe_length * 100)

## ---- 3. Basic hard filters before ranking --------------------------------
## Standard practice: don't even consider a hit "real" unless it covers
## most of the probe and is reasonably identical. Tune these thresholds
## to your probe length / expected divergence.

MIN_PCT_IDENTITY <- 90
MIN_PCT_COVERED  <- 90

blast_filt <- blast %>%
  filter(pct_identity >= MIN_PCT_IDENTITY,
         pct_probe_covered >= MIN_PCT_COVERED)

## ---- 4. Per-probe summary: how many hits, is there a clear winner? ------

## Per-probe hit stats, computed only from surviving (filtered) hits
hit_stats <- blast_filt %>%
  group_by(query_acc_ver) %>%
  summarise(
    n_hits        = n(),
    max_bit_score = max(bit_score),
    n_top_hits    = sum(bit_score == max_bit_score),   # ties at the top
    .groups = "drop"
  )

## Full universe of probes now comes straight from `blast` (thanks to the
## full_join above), so probes with zero surviving hits are represented
## explicitly rather than reconstructed via setdiff against probes.fa.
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

## ---- 5. THE FILTER: keep exactly one best hit per probe -----------------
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

## ============================================================
## PLOTS (supplement-ready QC figures)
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

