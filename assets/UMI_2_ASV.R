#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

########################################
#TEMP WHILE WORKING ON SCRIPT
#args[1]<-"/Users/mcallister/Desktop/03_Projects/12_UMI/TestRun1_P18S/01_cutadaptTest/test2/umi_reps_fasta" #Folder with umi rep fastas. sample name = x_highQuality_representatives.fasta
#args[2]<-0 #BP difference allowed for ASV clustering (0 or 1)
#args[3]<-"/Users/mcallister/Desktop/03_Projects/12_UMI/TestRun1_P18S/01_cutadaptTest/test2/" #Outdir
########################################

library(tidyverse)
library(Biostrings)
library(data.table)
library(DECIPHER)

setwd(as.character(args[3]))

#--------------------------------------------------
# Input fastas and sort headers
#--------------------------------------------------
input_dir <- as.character(args[1])

fasta_files <- list.files(
  input_dir,
  pattern = "_highQuality_representatives\\.fasta$",
  full.names = TRUE
)

amplicon_list <- lapply(fasta_files, function(fasta_file) {
  
  sample_name <- sub(
    "_highQuality_representatives\\.fasta$",
    "",
    basename(fasta_file)
  )
  
  seqs <- readDNAStringSet(fasta_file)
  
  data.table(
    sample = sample_name,
    umi_id = sub(" .*", "", names(seqs)),
    sequence = as.character(seqs)
  )
  
})

amplicons <- rbindlist(amplicon_list)

amplicons[, sequence_id := paste0(sample, "::", umi_id)]
amplicons[, seq_length := nchar(sequence)]

#--------------------------------------------------
# Cluster all sequences together and generate ASV rep
#--------------------------------------------------
dna <- DNAStringSet(amplicons$sequence)
names(dna) <- amplicons$sequence_id

median_length <- median(amplicons$seq_length)

if(as.numeric(args[2]) == 0) {
  cutoff <- 0
} else if (as.numeric(args[2]) == 1) {
  cutoff <- (( 1 / median_length) + ( 1 / (3 * median_length)))
} else {
  stop(
    "Invalid clustering level: must be either 0 (exact match) or 1 (allow 1 bp difference)."
  )
}

clusters <- Clusterize(
  myXStringSet = dna,
  cutoff = cutoff,
  minCoverage = -1,
  processors = NULL
)

amplicons[, cluster := clusters]

cluster_abundance <- amplicons[
  ,
  .(abundance = .N),
  by = cluster
][
  order(-abundance)
]

cluster_abundance[
  ,
  ASV := paste0("ASV_", seq_len(.N))
]

amplicons <- merge(
  amplicons,
  cluster_abundance[, .(cluster, ASV)],
  by = "cluster"
)

sequence_abundance <- amplicons[
  ,
  .(n = .N),
  by = .(ASV, sequence)
]

asv_sequences <- sequence_abundance[
  order(-n)
][
  ,
  .SD[1],
  by = ASV
]

asv_fasta <- DNAStringSet(asv_sequences$sequence)
names(asv_fasta) <- asv_sequences$ASV

writeXStringSet(
  asv_fasta,
  "ASVs.fa"
)

write.table(
  amplicons,
  file = "amplicons_details_table.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

#--------------------------------------------------
# ASV count table
#--------------------------------------------------
asv_counts <- dcast(
  amplicons,
  ASV ~ sample,
  value.var = "ASV",
  fun.aggregate = length
)

asv_counts <-asv_counts %>%
  dplyr::rename(x = ASV)

asv_counts <- asv_counts[
  order(as.numeric(sub("^ASV_", "", x)))
]

fwrite(
  asv_counts,
  "ASVs_counts.tsv",
  sep = "\t"
)

cat("Done.\n")
