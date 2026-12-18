#!/bin/bash

# The purpose of this script is to apply swarm across a complete set of ASVs
# and reconstruct the ASV counts table. This script and swarm_merge_counts.pl should be in assets folder of ome_umi_sum.sh.
# Swarm in path.

unset outdirectory
unset fastapath
unset countsfilepath

workingdirectory=`pwd`
unset progdir
unset tempprogdir
tempprogdir=`which ome_umi_sum.sh`
progdir=`echo $tempprogdir | sed -E 's/\/ome_umi_sum\.sh$//'`

myInvocation="$(printf %q "$BASH_SOURCE")$((($#)) && printf ' %q' "$@")"

##########################################################################################
##
##    Get command line options
##
##########################################################################################
cflag=0
fflag=0
oflag=0

while getopts ":c:f:o:" opt; do
  case ${opt} in
    c ) cflag=1
        countsfilepath=$OPTARG #ASVs_counts.tsv
      ;;
    f ) fflag=1
        fastapath=$OPTARG #ASV fasta file
      ;;
    o ) oflag=1
        outdirectory=$OPTARG #Location for output files
        outdirectory=`echo $outdirectory | sed -E 's/\/$//'`
      ;;
    \? ) echo "Invalid option: -$OPTARG"
         echo "Usage: swarm_UMIsum.sh" #Invalid option provided
         echo "       -f ASVs.fa fasta file, headers ASV_1 etc."
         echo "       -c ASVs_counts.tsv file"
         echo "       -o Output directory"
         exit
      ;;
    : ) echo "Option is missing an argument: -$OPTARG"
        echo "Usage: swarm_UMIsum.sh"
         echo "       -f ASVs.fa fasta file, headers ASV_1 etc."
         echo "       -c ASVs_counts.tsv file"
         echo "       -o Output directory"
         exit
      ;;
  esac
done
shift $((OPTIND -1))

if [ $OPTIND -eq 1 ]
  then echo "Usage: swarm_UMIsum.sh" #No options passed
         echo "       -f ASVs.fa fasta file, headers ASV_1 etc."
         echo "       -c ASVs_counts.tsv file"
         echo "       -o Output directory"
         exit
    fi

if [[ $cflag -eq 0 || $fflag -eq 0 || $oflag -eq 0 ]]
  then echo "All options are required."
         echo "Usage: swarm_UMIsum.sh" #Missing required options
         echo "       -f ASVs.fa fasta file, headers ASV_1 etc."
         echo "       -c ASVs_counts.tsv file"
         echo "       -o Output directory"
         exit
      fi
      
##########################################################################################
##########################################################################################

mkdir -p ${outdirectory}/swarm
touch ${outdirectory}/swarm/swarm_run.log

exec &> >(tee -a ${outdirectory}/swarm/swarm_run.log)

echo
echo "Start of run:"
date
echo
echo "Invoked script options:"
echo "$myInvocation"
echo

awk 'NR==FNR {if (FNR>1) {sum[$1]=0; for(i=2;i<=NF;i++) sum[$1]+=$i}; next} /^>/ {id=substr($1,2); gsub("_","",id); print ">" id "_" sum[substr($1,2)]; next} {print}' ${countsfilepath} ${fastapath} > ${outdirectory}/swarm/ASVs_swarm.fa

swarm -t 6 -d 1 \
-j ${outdirectory}/swarm/ASVs_swarm_network.txt \
-i ${outdirectory}/swarm/ASVs_swarm_internalStructure.txt \
-l ${outdirectory}/swarm/ASVs_swarm.log \
-o ${outdirectory}/swarm/ASVs_swarm_out.txt \
-s ${outdirectory}/swarm/ASVs_swarm_stats.txt \
-w ${outdirectory}/swarm/ASVs_swarm_clusterReps.fa \
${outdirectory}/swarm/ASVs_swarm.fa

awk '{
    for(i=1;i<=NF;i++){
        sub(/_[0-9]+$/, "", $i)
        sub(/^ASV/, "ASV_", $i)
    }
    print
}' ${outdirectory}/swarm/ASVs_swarm_out.txt > ${outdirectory}/swarm/ASVs_swarm_out_dada2Names.txt

perl ${progdir}/assets/swarm_merge_counts.pl -a ${countsfilepath} -s ${outdirectory}/swarm/ASVs_swarm_out_dada2Names.txt > ${outdirectory}/swarm/ASVs_swarm_counts.tsv

cat ${outdirectory}/swarm/ASVs_swarm_clusterReps.fa | sed -E '/^>/ s/^>ASV([0-9]+)_[0-9]+/>ASV_\1/' > ${outdirectory}/swarm/ASVs_swarm_clusterReps_renamed.fa



