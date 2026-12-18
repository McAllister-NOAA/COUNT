#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

########################################
#TEMP WHILE WORKING ON SCRIPT
# args[1]<-"/Users/mcallister/Desktop/03_Projects/12_UMI/TestRun1_P18S/01_cutadaptTest/test2/step1_reorient_barcode11.fq" #Oriented Full Amplicon FASTQ
# args[2]<-"/Users/mcallister/Desktop/03_Projects/12_UMI/TestRun1_P18S/01_cutadaptTest/test2/step2_reorient_NOprimers_barcode11.fq" #NO PRIMERS Oriented Full Amplicon FASTQ
# args[3]<-"/Users/mcallister/Desktop/03_Projects/12_UMI/TestRun1_P18S/01_cutadaptTest/test2/step3_forwardUMI_barcode11.fq" #Forward UMI Fastq
# args[4]<-"/Users/mcallister/Desktop/03_Projects/12_UMI/TestRun1_P18S/01_cutadaptTest/test2/step4_reverseUMI_barcode11.fq" #Reverse UMI Fastq
# args[5]<-"SUM_out_zero" #Output prefix
# args[6]<-"/Users/mcallister/Desktop/03_Projects/12_UMI/TestRun1_P18S/01_cutadaptTest/test2" #Output directory
# args[7]<-0 #Chosen distance cutoff for clustering
# args[8]<-95 #Percent acceptable PID mean for amplicon within cluster
# args[9]<-0.05 #Minimum dominant margin cutoff for export
# args[10]<-FALSE #Conduct clusterize sweep with summary
# args[11]<-FALSE #Drop singleton UMIs
# args[12]<-TRUE #Drop UMIs with swapped F/R
# args[13]<-FALSE #Drop singletons before swapping calc
########################################

library(tidyverse)
library(Biostrings)
library(data.table)
library(DECIPHER)

setwd(as.character(args[6]))

drop_singletons <- as.logical(args[11])
drop_swapped <- as.logical(args[12])
drop_singletons_before_swap <- as.logical(args[13])

#--------------------------------------------------
# Input fastqs
#--------------------------------------------------

fq_full <- readDNAStringSet(
  as.character(args[1]),
  format = "fastq"
)

fq_noprimer <- readDNAStringSet(
  as.character(args[2]),
  format = "fastq"
)

fq_forUMI <- readDNAStringSet(
  as.character(args[3]),
  format = "fastq"
)

fq_revUMI <- readDNAStringSet(
  as.character(args[4]),
  format = "fastq"
)

stopifnot(
  length(fq_full) > 0,
  length(fq_noprimer) > 0,
  length(fq_forUMI) > 0,
  length(fq_revUMI) > 0
)

#--------------------------------------------------
# Convert FASTQs to tables
#--------------------------------------------------

full_dt <- data.table(
  read_id = sub(" .*", "", names(fq_full)),
  full_amplicon = as.character(fq_full)
)

noprimer_dt <- data.table(
  read_id = sub(" .*", "", names(fq_noprimer)),
  amplicon_noprimer = as.character(fq_noprimer)
)

for_dt <- data.table(
  read_id = sub(" .*", "", names(fq_forUMI)),
  forward_umi = as.character(fq_forUMI)
)

rev_dt <- data.table(
  read_id = sub(" .*", "", names(fq_revUMI)),
  reverse_umi = as.character(fq_revUMI)
)

# Remove leading @ if present
full_dt[, read_id := sub("^@", "", read_id)]
noprimer_dt[, read_id := sub("^@", "", read_id)]
for_dt[, read_id := sub("^@", "", read_id)]
rev_dt[, read_id := sub("^@", "", read_id)]


#--------------------------------------------------
# Merge
#--------------------------------------------------

merged <- Reduce(
  function(x, y) merge(
    x,
    y,
    by = "read_id",
    all = FALSE
  ),
  list(full_dt, noprimer_dt, for_dt, rev_dt)
)

merged[
  ,
  combined_umi := paste0(
    forward_umi,
    reverse_umi
  )
]

if(nrow(merged) == 0){
  stop("No reads remained after merging")
}

raw_summary <- data.table(
  distance_cutoff = NA_real_,
  n_clusters = nrow(merged),
  largest_unique_cluster = 1,
  largest_read_cluster = 1,
  median_unique_cluster = 1,
  median_read_cluster = 1,
  pct_umi_singletons = 100,
  pct_read_singletons = 100
)


#--------------------------------------------------
# Count UMIs
#--------------------------------------------------

umi_counts <- merged[
  ,
  .(
    count = .N
  ),
  by = .(
    forward_umi,
    reverse_umi,
    combined_umi
  )
]

setorder(
  umi_counts,
  -count
)

zero_summary <- data.table(
  distance_cutoff = 0,
  n_clusters = nrow(umi_counts),
  largest_unique_cluster = 1,
  largest_read_cluster = max(umi_counts$count),
  median_unique_cluster = 1,
  median_read_cluster = as.numeric(median(umi_counts$count)),
  pct_umi_singletons = 100,
  pct_read_singletons = round(as.numeric(100 * mean(umi_counts$count == 1)),1)
)

#--------------------------------------------------
# Clusterize sweep
#--------------------------------------------------

#Combined UMI

clusterizeFlag <- as.logical(args[10])

umi_length <- nchar(merged$combined_umi[1])

bp_distance_to_cutoff <- function(bp, umi_length){
  ( bp / umi_length ) + ( 1 / ( 3 * umi_length ) )
}

exact_identity_cluster <- function(umi_vector) {
  unique_umis <- sort(unique(umi_vector))
  data.table(
    umi = unique_umis,
    cluster = seq_along(unique_umis)
  )
}

umis <- DNAStringSet(
  umi_counts$combined_umi
)

names(umis) <- umi_counts$combined_umi

if (clusterizeFlag == FALSE) {
  distances <- c(as.numeric(args[7]))
}


if (clusterizeFlag == TRUE) {

basic_distances <- c(
  1, 2, 3, 4, 5, 6
)

extra_pct <- c(
  0.20,
  0.30,
  0.40,
  0.50,
  0.75
)

extra_bp <- ceiling(
  umi_length * extra_pct
)

distances <- c(basic_distances, extra_bp)
distances <- unique(distances)
}

cutoffs <- bp_distance_to_cutoff(
  bp = distances,
  umi_length = umi_length
)

if (any(distances == 0)) {

  cat(
    "Distance 0 requested: using exact UMI identity instead of Clusterize"
  )
  
  zero_clusters <- exact_identity_cluster(
    umi_counts$combined_umi
  )
  
  zero_clusters[
    ,
    distance_cutoff := 0
  ]
  
  setnames(
    zero_clusters,
    "umi",
    "combined_umi"
  )
  
  cluster_results_dt <- zero_clusters[
    ,
    .(
      combined_umi,
      cluster,
      distance_cutoff
    )
  ]

} else {
cat(
  "Running Clusterize at distances:",
  paste(distances, collapse = ", "),
  "bp\n"
)

clust <- Clusterize(
  myXStringSet = umis,
  cutoff = cutoffs,
  minCoverage = 1,
  processors = NULL
)

cluster_results_dt <- as.data.table(
  clust,
  keep.rownames = "combined_umi"
)

cluster_results_dt <- melt(
  cluster_results_dt,
  id.vars = "combined_umi",
  variable.name = "cutoff_name",
  value.name = "cluster"
)

cutoff_lookup <- data.table(
  cutoff_name = colnames(clust),
  distance_cutoff = distances
)

cluster_results_dt <- merge(
  cluster_results_dt,
  cutoff_lookup,
  by = "cutoff_name",
  all.x = TRUE
)[
  ,
  .(
    combined_umi,
    cluster,
    distance_cutoff
  )
]

}


cluster_with_counts <- cluster_results_dt[
  umi_counts,
  on = "combined_umi"
]

cluster_summary <- cluster_with_counts[
  ,
  .(
    unique_umis = .N,
    read_count = sum(count)
  ),
  by = .(distance_cutoff, cluster)
][
  ,
  .(
    n_clusters = .N,
    
    largest_unique_cluster = as.integer(max(unique_umis)),
    median_unique_cluster = as.numeric(median(unique_umis)),
    
    largest_read_cluster = as.integer(max(read_count)),
    median_read_cluster = as.numeric(median(read_count)),
    
    pct_umi_singletons = round(as.numeric(100 * mean(unique_umis == 1)),1),
    pct_read_singletons = round(as.numeric(100 * mean(read_count == 1)),1)
  ),
  by = distance_cutoff
]

if (any(distances == 0)) {
  cluster_summary <- rbindlist(
    list(
      raw_summary,
      cluster_summary
    ),
    fill = TRUE
  )
  
} else {
cluster_summary <- rbindlist(
  list(
    raw_summary,
    zero_summary,
    cluster_summary
  ),
  fill = TRUE
)
}

cluster_summary

write.table(cluster_summary, file=paste0(args[5], "_cluster_summary.txt"), sep='\t', quote=FALSE, row.names=FALSE, col.names = TRUE)

chosen_cluster <- cluster_results_dt %>%
  filter(distance_cutoff == as.numeric(args[7]))

chosen_cluster <- chosen_cluster[
  ,
  .(
    combined_umi,
    cluster
  )
]

read_cluster_map <- merge(
  merged,
  chosen_cluster,
  by = "combined_umi",
  all.x = TRUE
)

read_cluster_map <-read_cluster_map %>%
  dplyr::rename(combined_cluster = cluster)

# Forward UMI Clustering

forward_counts <- merged[
  ,
  .(
    count = .N
  ),
  by = forward_umi
]

setorder(
  forward_counts,
  -count,
  forward_umi
)

chosen_forward_cluster <- forward_counts[
  ,
  .(
    forward_cluster = .GRP
  ),
  by = forward_umi
]

# Reverse UMI Clustering

reverse_counts <- merged[
  ,
  .(
    count = .N
  ),
  by = reverse_umi
]

setorder(
  reverse_counts,
  -count,
  reverse_umi
)

chosen_reverse_cluster <- reverse_counts[
  ,
  .(
    reverse_cluster = .GRP
  ),
  by = reverse_umi
]

#--------------------------------------------------
# Cluster summary table
#--------------------------------------------------

umi_pair_table <- merged[
  ,
  .(
    read_count = .N
  ),
  by = .(
    combined_umi,
    forward_umi,
    reverse_umi
  )
]

umi_pair_table <- merge(
  umi_pair_table,
  chosen_forward_cluster,
  by = "forward_umi",
  all.x = TRUE
)

umi_pair_table <- merge(
  umi_pair_table,
  chosen_reverse_cluster,
  by = "reverse_umi",
  all.x = TRUE
)

umi_pair_table <- merge(
  umi_pair_table,
  chosen_cluster,
  by = "combined_umi",
  all.x = TRUE
)

umi_pair_table <-umi_pair_table %>%
  dplyr::rename(combined_cluster = cluster)

read_cluster_map <- merge(
  read_cluster_map,
  unique(
    umi_pair_table[
      ,
      .(
        combined_umi,
        forward_cluster,
        reverse_cluster
      )
    ]
  ),
  by = "combined_umi",
  all.x = TRUE
)

#--------------------------------------------------
# Cluster purity statistics
#--------------------------------------------------

forward_cluster_stats <- umi_pair_table[
  ,
  .(
    total_reads = sum(read_count),
    n_reverse_clusters = uniqueN(reverse_cluster),
    n_reverse_umis = uniqueN(reverse_umi)
  ),
  by = forward_cluster
]

reverse_cluster_stats <- umi_pair_table[
  ,
  .(
    total_reads = sum(read_count),
    n_forward_clusters = uniqueN(forward_cluster),
    n_forward_umis = uniqueN(forward_umi)
  ),
  by = reverse_cluster
]

umi_pair_table_swap <- copy(
  umi_pair_table
)

if (
  drop_singletons &&
  drop_singletons_before_swap
) {
  umi_pair_table_swap <- umi_pair_table_swap[
    read_count > 1
  ]
}

forward_swaps <- umi_pair_table_swap[
  ,
  .(
    total_reads = sum(read_count),
    n_combined_clusters = uniqueN(combined_cluster)
  ),
  by = forward_cluster
][
  n_combined_clusters > 1
]

forward_swaps <- merge(
  umi_pair_table_swap,
  forward_swaps[, .(forward_cluster)],
  by = "forward_cluster"
)

forward_swaps[, swap_type := "forward"]

reverse_swaps <- umi_pair_table_swap[
  ,
  .(
    total_reads = sum(read_count),
    n_combined_clusters = uniqueN(combined_cluster)
  ),
  by = reverse_cluster
][
  n_combined_clusters > 1
]

reverse_swaps <- merge(
  umi_pair_table_swap,
  reverse_swaps[, .(reverse_cluster)],
  by = "reverse_cluster"
)

reverse_swaps[, swap_type := "reverse"]

swap_candidates <- rbindlist(
  list(
    forward_swaps,
    reverse_swaps
  ),
  use.names = TRUE,
  fill = TRUE
)

swap_candidates <- swap_candidates[
  ,
  .(
    swap_type = if(
      uniqueN(swap_type) == 2
    ){
      "both"
    } else {
      unique(swap_type)
    }
  ),
  by = .(
    combined_umi,
    forward_umi,
    reverse_umi,
    combined_cluster,
    forward_cluster,
    reverse_cluster,
    read_count
  )
]

swap_candidates <- swap_candidates[
  ,
  .(
    combined_umi,
    swap_type,
    forward_umi,
    reverse_umi,
    combined_cluster,
    forward_cluster,
    reverse_cluster,
    read_count
  )
]

percent_UMI_swap <- round(100*(nrow(swap_candidates) / nrow(umi_pair_table)), 2)
cat(
  "Sample",
  paste0(args[5]),
  ". . . For/Rev 100% identical UMI swapping:",
  percent_UMI_swap,
  "%\n"
)

if (drop_singletons) {
  umi_pair_table <- umi_pair_table[
    read_count > 1
  ]
}

if (drop_swapped) {
  umi_pair_table <- umi_pair_table[
    !combined_umi %in% swap_candidates$combined_umi
  ]
}

#--------------------------------------------------
# Calculate Cluster PID
#--------------------------------------------------
calc_pid_stats <- function(seqs){
  seq_tab <- table(seqs)
  
  unique_seqs <- names(seq_tab)
  weights <- as.numeric(seq_tab)
  
  if(length(unique_seqs) < 2){
    return(
      data.table(
        amplicon_pid_mean = 100,
        amplicon_pid_min = 100
      )
    )
  }
  
  dna <- DNAStringSet(unique_seqs)
  
  aln <- AlignSeqs(
    dna,
    verbose = FALSE
  )
  
  dist_mat <- as.matrix(
    DistanceMatrix(
      aln,
      correction = NA,
      processors = 1,
      verbose = FALSE
    )
  )
  
  pid_mat <- 100 * (1 - dist_mat)
  
  weighted_pid_sum <- 0
  total_weight <- 0
  
  for(i in seq_len(nrow(pid_mat))){
    for(j in i:ncol(pid_mat)){
      
      if(i == j){
        w <- choose(weights[i], 2)
      } else {
        w <- weights[i] * weights[j]
      }
      
      weighted_pid_sum <- weighted_pid_sum +
        pid_mat[i,j] * w
      
      total_weight <- total_weight + w
    }
  }
  
  weighted_mean_pid <- weighted_pid_sum / total_weight
  
  pid_vals <- 100 * (
    1 - dist_mat[upper.tri(dist_mat)]
  )
  
  data.table(
    amplicon_pid_mean = round(weighted_mean_pid, 2),
    amplicon_pid_min = round(min(pid_vals), 2)
  )
}

read_cluster_map <- read_cluster_map[
  umi_pair_table,
  on = "combined_umi",
  nomatch = 0
]

read_pov <- read_cluster_map[
  ,
  .(
    read_id,
    combined_cluster,
    forward_cluster,
    reverse_cluster,
    combined_umi,
    forward_umi,
    reverse_umi,
    full_amplicon,
    amplicon_noprimer
  )
]

amplicon_pid <- read_cluster_map[
  ,
  calc_pid_stats(amplicon_noprimer),
  by = combined_umi
]

umi_pair_table <- merge(
  umi_pair_table,
  amplicon_pid,
  by = "combined_umi",
  all.x = TRUE
)

umi_pov <- umi_pair_table[
  ,
  .(
    combined_umi,
    combined_cluster,
    forward_cluster,
    forward_umi,
    reverse_cluster,
    reverse_umi,
    read_count,
    amplicon_pid_mean,
    amplicon_pid_min
  )
]

swap_umis <- unique(
  swap_candidates$combined_umi
)

cluster_pov <- umi_pair_table[
  ,
  .(
    combined_umi_list =
      paste(sort(combined_umi), collapse = ";"),
    
    forward_clusters =
      paste(sort(unique(forward_cluster)), collapse = ";"),
    
    reverse_clusters =
      paste(sort(unique(reverse_cluster)), collapse = ";"),
    
    umi_count = uniqueN(combined_umi),
    
    read_count = sum(read_count),
    
    is_swap_candidate =
      any(combined_umi %in% swap_umis)
    
  ),
  by = combined_cluster
]

amplicon_pid <- read_cluster_map[
  ,
  calc_pid_stats(amplicon_noprimer),
  by = combined_cluster
]

cluster_pov <- merge(
  cluster_pov,
  amplicon_pid,
  by = "combined_cluster",
  all.x = TRUE
)

umi_pid <- read_cluster_map[
  ,
  calc_pid_stats(combined_umi),
  by = combined_cluster
]

umi_pid <-umi_pid %>%
  dplyr::rename(umi_pid_mean = amplicon_pid_mean)

umi_pid <-umi_pid %>%
  dplyr::rename(umi_pid_min = amplicon_pid_min)

cluster_pov <- merge(
  cluster_pov,
  umi_pid,
  by = "combined_cluster",
  all.x = TRUE
)


cluster_pov <- cluster_pov[
  ,
  .(
    combined_cluster,
    combined_umi_list,
    forward_clusters,
    reverse_clusters,
    read_count,
    umi_count,
    amplicon_pid_mean,
    amplicon_pid_min,
    umi_pid_mean,
    umi_pid_min,
    is_swap_candidate
  )
]

#--------------------------------------------------
# Write outputs
#--------------------------------------------------

write.table(read_pov, file=paste0(args[5], "_read_pov.txt"), sep='\t', quote=FALSE, row.names=FALSE, col.names = TRUE)

write.table(umi_pov, file=paste0(args[5], "_umi_pov.txt"), sep='\t', quote=FALSE, row.names=FALSE, col.names = TRUE)

write.table(cluster_pov, file=paste0(args[5], "_cluster_pov.txt"), sep='\t', quote=FALSE, row.names=FALSE, col.names = TRUE)

write.table(forward_cluster_stats, file=paste0(args[5], "_forward_cluster_stats.txt"), sep='\t', quote=FALSE, row.names=FALSE, col.names = TRUE)

write.table(reverse_cluster_stats, file=paste0(args[5], "_reverse_cluster_stats.txt"), sep='\t', quote=FALSE, row.names=FALSE, col.names = TRUE)

write.table(swap_candidates, file=paste0(args[5], "_swap_candidates.txt"), sep='\t', quote=FALSE, row.names=FALSE, col.names = TRUE)


#--------------------------------------------------
# Cluster representative export
#--------------------------------------------------

cluster_amplicons <- read_cluster_map[
  ,
  .(reads = .N),
  by = .(
    combined_cluster,
    amplicon_noprimer
  )
]

cluster_amplicon_stats <- cluster_amplicons[
  ,
  fraction := reads / sum(reads),
  by = combined_cluster
][
  order(combined_cluster, -reads)
][
  ,
  {
    max_reads <- max(reads)
    
    top_amplicons <- amplicon_noprimer[
      reads == max_reads
    ]
    
    representative_amplicon <- sample(
      top_amplicons,
      1
    )
    
    representative_method <- if(
      length(top_amplicons) > 1
    ){
      "random_tie_break"
    } else {
      "majority"
    }
    
    .(
      representative_amplicon =
        representative_amplicon,
      
      representative_method =
        representative_method,
      
      representative_reads =
        max_reads,
      
      total_reads =
        sum(reads),
      
      n_amplicons =
        .N,
      
      dominant_fraction =
        max(fraction),
      
      second_fraction =
        if(.N > 1){
          sort(fraction,
               decreasing = TRUE)[2]
        } else {
          0
        },
      
      dominant_margin =
        max(fraction) -
        if(.N > 1){
          sort(fraction,
               decreasing = TRUE)[2]
        } else {
          0
        }
    )
  },
  by = combined_cluster
]

cluster_amplicon_stats <- merge(
  cluster_amplicon_stats,
  cluster_pov[
    ,
    .(
      combined_cluster,
      amplicon_pid_mean,
      amplicon_pid_min
    )
  ],
  by = "combined_cluster",
  all.x = TRUE
)


cluster_amplicon_stats[
  ,
  keep_cluster :=
    (
      amplicon_pid_mean >= as.numeric(args[8])
    ) | 
    (
      amplicon_pid_mean < as.numeric(args[8]) &
       dominant_margin >= as.numeric(args[9])
    )
]

cat(
  "Kept clusters:",
  cluster_amplicon_stats[
    keep_cluster == TRUE,
    .N
  ],
  "\nDiscarded clusters:",
  cluster_amplicon_stats[
    keep_cluster == FALSE,
    .N
  ],
  "\n\nRepresentative methods:\n"
)

print(
  cluster_amplicon_stats[
    ,
    .N,
    by = representative_method
  ]
)

write.table(cluster_amplicon_stats, file=paste0(args[5], "_representative_amplicon_stats.txt"), sep='\t', quote=FALSE, row.names=FALSE, col.names = TRUE)


#Export fasta file of unique UMI representatives
keep_fasta <- paste0(
  ">umi_",
  cluster_amplicon_stats[
    keep_cluster == TRUE,
    combined_cluster
  ],
  " rep_method:",
  cluster_amplicon_stats[
    keep_cluster == TRUE,
    representative_method
  ],
  "_",
  round(
    cluster_amplicon_stats[
      keep_cluster == TRUE,
      dominant_fraction
    ],
    3
  ),
  "_",
  round(
    cluster_amplicon_stats[
      keep_cluster == TRUE,
      dominant_margin
    ],
    3
  ),
  " amplicon_pid_mean:",
  round(
    cluster_amplicon_stats[
      keep_cluster == TRUE,
      amplicon_pid_mean
    ],
    1
  ),
  " count_reads:",
  cluster_amplicon_stats[
    keep_cluster == TRUE,
    total_reads
  ],
  "\n",
  cluster_amplicon_stats[
    keep_cluster == TRUE,
    representative_amplicon
  ]
)

writeLines(
  keep_fasta,
  paste0(args[5], "_highQuality_representatives.fasta")
)

discard_fasta <- paste0(
  ">umi_",
  cluster_amplicon_stats[
    keep_cluster == FALSE,
    combined_cluster
  ],
  " rep_method:",
  cluster_amplicon_stats[
    keep_cluster == FALSE,
    representative_method
  ],
  "_",
  round(
    cluster_amplicon_stats[
      keep_cluster == FALSE,
      dominant_fraction
    ],
    3
  ),
  "_",
  round(
    cluster_amplicon_stats[
      keep_cluster == FALSE,
      dominant_margin
    ],
    3
  ),
  " amplicon_pid_mean:",
  round(
    cluster_amplicon_stats[
      keep_cluster == FALSE,
      amplicon_pid_mean
    ],
    1
  ),
  " count_reads:",
  cluster_amplicon_stats[
    keep_cluster == FALSE,
    total_reads
  ],
  "\n",
  cluster_amplicon_stats[
    keep_cluster == FALSE,
    representative_amplicon
  ]
)

writeLines(
  discard_fasta,
  paste0(args[5], "_removed_representatives.fasta")
)

cat("Done.\n")
