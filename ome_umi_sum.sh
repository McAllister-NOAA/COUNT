#!/bin/bash

#This pipeline is meant to process UMIs from amplicon sequences and feed into a separate REVAMP run for taxonomic assignment (starting after DADA2).
#ome_umi_sum.sh must be in PATH. Input files in (_R1/R2).fastq or (_R1/R2).fastq.gz only. 

unset parameterfilepath
unset readfolderpath
unset outdirectory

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
pflag=0
rflag=0
oflag=0
tflag=0
runREVAMP=FALSE
runSWARM=FALSE

while getopts ":p:i:t:o:vs" opt; do
  case ${opt} in
    p ) pflag=1
        parameterfilepath=$OPTARG #revamp_config.txt (see README)
      ;;
    i ) rflag=1
        readfolderpath=$OPTARG #Folder with fastq.gz raw read files with sample name for filename
      ;;
    o ) oflag=1
        outdirectory=$OPTARG #Location for output files
        outdirectory=`echo $outdirectory | sed -E 's/\/$//'`
      ;;
    t ) tflag=1
        num_threads=$OPTARG #Number of threads to use for multi-thread processes (see README)
      ;;
    v ) runREVAMP=TRUE
      ;;
    s ) runSWARM=TRUE
      ;;
    \? ) echo "Invalid option: -$OPTARG"
         echo "Usage: ome_umi_sum.sh" #Invalid option provided
         echo "       -p Config File"
         echo "       -i Input read folder"
         echo "       -o Output directory"
         echo "       -t Number of threads (CPUs) to use"
         echo "       -s Use swarm to simplify ASV results"
         echo "       -v Setup and run REVAMP on ASV results (default = FALSE)"
         echo "       See README for details"
         exit
      ;;
    : ) echo "Option is missing an argument: -$OPTARG"
        echo "Usage: ome_umi_sum.sh" #Arg for a called option not provided
        echo "       -p Config File"
        echo "       -i Input read folder"
        echo "       -o Output directory"
        echo "       -t Number of threads (CPUs) to use"
        echo "       -s Use swarm to simplify ASV results"
        echo "       -v Setup and run REVAMP on ASV results (default = FALSE)"
        echo "       See README for details"
        exit
      ;;
  esac
done
shift $((OPTIND -1))

if [ $OPTIND -eq 1 ]
  then echo "Usage: ome_umi_sum.sh" #No options passed
        echo "       -p Config File"
        echo "       -i Input read folder"
        echo "       -o Output directory"
        echo "       -t Number of threads (CPUs) to use"
        echo "       -s Use swarm to simplify ASV results"
        echo "       -v Setup and run REVAMP on ASV results (default = FALSE)"
        echo "       See README for details"
        exit
    fi

if [[ $pflag -eq 0 || $tflag -eq 0 || $rflag -eq 0 || $oflag -eq 0 ]]
  then echo "All options except -v and -s are required."
        echo "Usage: ome_umi_sum.sh" #Missing required options
        echo "       -p Config File"
        echo "       -i Input read folder"
        echo "       -o Output directory"
        echo "       -t Number of threads (CPUs) to use"
        echo "       -s Use swarm to simplify ASV results"
        echo "       -v Setup and run REVAMP on ASV results (default = FALSE)"
        echo "       See README for details"
        exit
      fi
      
##########################################################################################
##########################################################################################

##########################################################################################
##
##    Get program config file options
##
##########################################################################################
unset primerF
unset adapterF
unset forwardUMI
unset primerR
unset adapterR
unset reverseUMI
unset librarySetup
unset maxErrorRate
unset chosenUMIDistance
unset acceptableUMIClusterPID
unset acceptableUMIDominantMargin
unset clusterThresholdASV
unset conductClusterizeSweep
unset blastQueryCovCutoff
unset systemmemoryMB
unset locationNTdatabase
unset taxonomyCutoffs
unset blastMode
unset dropSingletons
unset dropSwappedUMI
unset dropSingletonsFirst
singleEndChoice=NA

source $parameterfilepath

##########################################################################################
##########################################################################################

##########################################################################################
##
##    Cleanup and prep
##
##########################################################################################

mkdir -p ${outdirectory}
touch ${outdirectory}/run.log
echo "Pipeline Run" >> ${outdirectory}/Rscript_arguments.log
cp ${parameterfilepath} ${outdirectory}/config_file.txt

exec &> >(tee -a ${outdirectory}/run.log)

echo
echo "Start of run:"
date
echo
echo "Invoked script options:"
echo "$myInvocation"
echo

#Discover input read files and cleanup names
if [[ "$librarySetup" != "single" && "$librarySetup" != "paired" ]]; then
    echo "ERROR: librarySetup must be either 'single' or 'paired'"
    exit 1
fi

cd "$readfolderpath"

for f in *; do

    [ -f "$f" ] || continue

    newname=$(echo "$f" | sed -E 's/[^A-Za-z0-9._-]/_/g')

    if [[ "$f" == "$newname" ]]; then
        continue
    fi

    if [[ -e "$newname" ]]; then
    echo "ERROR: Filename collision after cleaning:"
    echo "  $f"
    echo "  $newname"
    exit 1
    fi

    mv "$f" "$newname"

done


shopt -s nullglob

fastq_files=( *.fastq *.fq *.fastq.gz *.fq.gz )

if [ ${#fastq_files[@]} -eq 0 ]; then
    echo "ERROR: No FASTQ files found in $readfolderpath"
    exit 1
fi

samplefile="$workingdirectory/${outdirectory}/sample_names.txt"
> "$samplefile"

if [[ "$librarySetup" == "single" ]]; then

    for f in "${fastq_files[@]}"; do

        sample=$(basename "$f")
        sample=${sample%.fastq.gz}
        sample=${sample%.fq.gz}
        sample=${sample%.fastq}
        sample=${sample%.fq}

        echo "$sample" >> "$samplefile"

    done

fi

if [[ "$librarySetup" == "paired" ]]; then

    declare -A sample_seen

    for f in "${fastq_files[@]}"; do

        sample=$(basename "$f")

        sample=${sample%.fastq.gz}
        sample=${sample%.fq.gz}
        sample=${sample%.fastq}
        sample=${sample%.fq}

        if [[ "$sample" =~ _R1$ ]]; then

            sample=${sample%_R1}

            r2_found=0

            for ext in fastq fastq.gz fq fq.gz; do
                [ -f "${sample}_R2.${ext}" ] && r2_found=1
            done

            if [ $r2_found -eq 0 ]; then
                echo "ERROR: Missing R2 for sample $sample"
                exit 1
            fi

            sample_seen["$sample"]=1

        fi

    done

    for sample in "${!sample_seen[@]}"; do
        echo "$sample"
    done | sort > "$samplefile"

fi

cd "$workingdirectory"

##########################################################################################
##########################################################################################

##########################################################################################
##
##    Merge R1/R2 for paired reads
##
##########################################################################################
if [[ "$librarySetup" == "paired" ]]; then
    echo "Start Flash Merge: `date`"

    mkdir -p "${outdirectory}/flash"

    while read sample
    do

        R1=""
        R2=""

        for ext in fastq.gz fq.gz fastq fq
        do
            [[ -f "${readfolderpath}/${sample}_R1.${ext}" ]] && \
                R1="${readfolderpath}/${sample}_R1.${ext}"

            [[ -f "${readfolderpath}/${sample}_R2.${ext}" ]] && \
                R2="${readfolderpath}/${sample}_R2.${ext}"
        done

        if [[ ! -f "$R1" || ! -f "$R2" ]]; then
            echo "ERROR: Could not locate paired files for ${sample}"
            exit 1
        fi

        flash \
            -t "$num_threads" \
            --to-stdout -z \
            "$R1" \
            "$R2" > "${outdirectory}/flash/$sample.fastq.gz"

    done < "${outdirectory}/sample_names.txt"

    readfolderpath="${outdirectory}/flash"

    echo "Finished Flash Merge: `date`"
fi

##########################################################################################
##
##    Run CUTADAPT (v.3.7)
##
##########################################################################################
echo "Start Cutadapt: `date`"

mkdir -p ${outdirectory}/cutadapt

#Reverse complement primers (I is converted to N; T/U ok)
revcomp_primerF=`echo $primerF | tr ACGTUWSMKRYBDHVNIacgtuwsmkrybdhvni TGCAAWSKMYRVHDBNNtgcaawskmyrvhdbnn | rev`
revcomp_primerR=`echo $primerR | tr ACGTUWSMKRYBDHVNIacgtuwsmkrybdhvni TGCAAWSKMYRVHDBNNtgcaawskmyrvhdbnn | rev`
revcomp_adapterF=`echo $adapterF | tr ACGTUWSMKRYBDHVNIacgtuwsmkrybdhvni TGCAAWSKMYRVHDBNNtgcaawskmyrvhdbnn | rev`
revcomp_adapterR=`echo $adapterR | tr ACGTUWSMKRYBDHVNIacgtuwsmkrybdhvni TGCAAWSKMYRVHDBNNtgcaawskmyrvhdbnn | rev`

temp_primerF=`echo $primerF | tr Ii Nn`
temp_primerR=`echo $primerR | tr Ii Nn`
temp_adapterF=`echo $adapterF | tr Ii Nn`
temp_adapterR=`echo $adapterR | tr Ii Nn`
primerF=$temp_primerF
primerR=$temp_primerR
adapterF=$temp_adapterF
adapterR=$temp_adapterR

forwardUMIlength=${#forwardUMI}
reverseUMIlength=${#reverseUMI}

while read sample
do

    if [[ "$librarySetup" == "paired" ]]; then

        inputfile="${readfolderpath}/${sample}.fastq.gz"

    elif [[ "$librarySetup" == "single" ]]; then

        inputfile=""

        for ext in fastq.gz fq.gz fastq fq
        do
            if [[ -f "${readfolderpath}/${sample}.${ext}" ]]; then
                inputfile="${readfolderpath}/${sample}.${ext}"
                break
            fi
        done

        if [[ -z "$inputfile" ]]; then
            echo "ERROR: Could not locate input FASTQ file for sample: $sample"
            exit 1
        fi

    fi

    echo "======================================" >> ${outdirectory}/cutadapt/cutadapt_stats.txt
    echo "On sample: $sample" >> ${outdirectory}/cutadapt/cutadapt_stats.txt
    echo "======================================" >> ${outdirectory}/cutadapt/cutadapt_stats.txt
    echo >> ${outdirectory}/cutadapt/cutadapt_stats.txt

    echo "Step 1" >> ${outdirectory}/cutadapt/cutadapt_stats.txt
    echo >> ${outdirectory}/cutadapt/cutadapt_stats.txt
    cutadapt --discard-untrimmed -e ${maxErrorRate} -j ${num_threads} --report minimal \
    --action none \
    -a "${primerF};required...${revcomp_primerR};required" \
    --revcomp \
    -o ${outdirectory}/cutadapt/${sample}_step1_reorient.fastq \
    "$inputfile" \
    >> ${outdirectory}/cutadapt/cutadapt_stats.txt 2>&1

    echo "Step 2" >> ${outdirectory}/cutadapt/cutadapt_stats.txt
    echo >> ${outdirectory}/cutadapt/cutadapt_stats.txt
    cutadapt --discard-untrimmed -e ${maxErrorRate} -j ${num_threads} --report minimal -m 1\
    -a "${primerF};required...${revcomp_primerR};required" \
    --revcomp \
    -o ${outdirectory}/cutadapt/${sample}_step2_reorient_NOprimers.fastq \
    "$inputfile" \
    >> ${outdirectory}/cutadapt/cutadapt_stats.txt 2>&1

    echo "Step 3" >> ${outdirectory}/cutadapt/cutadapt_stats.txt
    echo >> ${outdirectory}/cutadapt/cutadapt_stats.txt
    cutadapt --discard-untrimmed -e ${maxErrorRate} -j ${num_threads} --report minimal \
    -m ${forwardUMIlength} -M ${forwardUMIlength} \
    -a "${adapterF};optional...${primerF};required" \
    -o ${outdirectory}/cutadapt/${sample}_step3_forwardUMI.fastq \
    ${outdirectory}/cutadapt/${sample}_step1_reorient.fastq \
    >> ${outdirectory}/cutadapt/cutadapt_stats.txt 2>&1

    echo "Step 4" >> ${outdirectory}/cutadapt/cutadapt_stats.txt
    echo >> ${outdirectory}/cutadapt/cutadapt_stats.txt
    cutadapt --discard-untrimmed -e ${maxErrorRate} -j ${num_threads} --report minimal \
    -m ${reverseUMIlength} -M ${reverseUMIlength} \
    -a "${revcomp_primerR};required...${revcomp_adapterR};optional" \
    -o ${outdirectory}/cutadapt/${sample}_step4_reverseUMI.fastq \
    ${outdirectory}/cutadapt/${sample}_step1_reorient.fastq \
    >> ${outdirectory}/cutadapt/cutadapt_stats.txt 2>&1

    echo >> ${outdirectory}/cutadapt/cutadapt_stats.txt
    echo >> ${outdirectory}/cutadapt/cutadapt_stats.txt

done < "${outdirectory}/sample_names.txt"
    
echo "Finished Cutadapt: `date`"

##########################################################################################
##
##    Run UMI_SUM.R
##
##########################################################################################

mkdir -p ${outdirectory}/umi_out

for sample in $(cat ${outdirectory}/sample_names.txt)
    do
        echo "Running UMI clustering on sample: ${sample}"
        Rscript --vanilla ${progdir}/assets/UMI_SUM.R ${workingdirectory}/${outdirectory}/cutadapt/${sample}_step1_reorient.fastq ${workingdirectory}/${outdirectory}/cutadapt/${sample}_step2_reorient_NOprimers.fastq ${workingdirectory}/${outdirectory}/cutadapt/${sample}_step3_forwardUMI.fastq ${workingdirectory}/${outdirectory}/cutadapt/${sample}_step4_reverseUMI.fastq ${sample} ${workingdirectory}/${outdirectory}/umi_out ${chosenUMIDistance} ${acceptableUMIClusterPID} ${acceptableUMIDominantMargin} ${conductClusterizeSweep} ${dropSingletons} ${dropSwappedUMI} ${dropSingletonsFirst} \
        1>> ${workingdirectory}/${outdirectory}/umi_out/umi_rscripts_out.log 2>&1
        echo "UMI_SUM.R   ${progdir}/assets/UMI_SUM.R ${workingdirectory}/${outdirectory}/cutadapt/${sample}_step1_reorient.fastq ${workingdirectory}/${outdirectory}/cutadapt/${sample}_step2_reorient_NOprimers.fastq ${workingdirectory}/${outdirectory}/cutadapt/${sample}_step3_forwardUMI.fastq ${workingdirectory}/${outdirectory}/cutadapt/${sample}_step4_reverseUMI.fastq ${sample} ${workingdirectory}/${outdirectory}/umi_out ${chosenUMIDistance} ${acceptableUMIClusterPID} ${acceptableUMIDominantMargin} ${conductClusterizeSweep} ${dropSingletons} ${dropSwappedUMI} ${dropSingletonsFirst}" >> ${outdirectory}/Rscript_arguments.log
done

mkdir -p ${outdirectory}/umi_out/umi_chosen_reps_fasta
mv ${workingdirectory}/${outdirectory}/umi_out/*_highQuality_representatives.fasta ${workingdirectory}/${outdirectory}/umi_out/umi_chosen_reps_fasta

echo "Finished UMI Clustering: `date`"

##########################################################################################
##
##    Run UMI_2_ASV.R
##
##########################################################################################
echo "Start UMI ASV Generation: `date`"

mkdir -p ${outdirectory}/ASVs_out

Rscript --vanilla ${progdir}/assets/UMI_2_ASV.R ${workingdirectory}/${outdirectory}/umi_out/umi_chosen_reps_fasta ${clusterThresholdASV} ${workingdirectory}/${outdirectory}/ASVs_out \
1>> ${workingdirectory}/${outdirectory}/ASVs_out/umi2asv_rscripts_out.log 2>&1

echo "UMI_2_ASV.R   ${progdir}/assets/UMI_2_ASV.R ${workingdirectory}/${outdirectory}/umi_out/umi_chosen_reps_fasta ${clusterThresholdASV} ${workingdirectory}/${outdirectory}/ASVs_out" >> ${outdirectory}/Rscript_arguments.log

echo "Finished UMI ASV Generation: `date`"


##########################################################################################
##
##    Run swarm_UMIsum.sh
##
##########################################################################################
if [[ "$runSWARM" == "TRUE" ]]; then

echo "Start swarm: `date`"

${progdir}/assets/swarm_UMIsum.sh -f ${outdirectory}/ASVs_out/ASVs.fa -c ${outdirectory}/ASVs_out/ASVs_counts.tsv -o ${outdirectory}

echo "Finished swarm: `date`"

fi

##########################################################################################
##
##    Prep basic REVAMP folder and run
##
##########################################################################################

if [[ "${runREVAMP}" = "TRUE" ]]; then
  echo "Start REVAMP: `date`"

  mkdir -p ${outdirectory}/REVAMP
  mkdir -p ${outdirectory}/REVAMP/dada2
  
  if [[ "$runSWARM" == "TRUE" ]]; then
    cp ${outdirectory}/swarm/ASVs_swarm_clusterReps_renamed.fa ${outdirectory}/REVAMP/dada2/ASVs.fa
    cp ${outdirectory}/swarm/ASVs_swarm_counts.tsv ${outdirectory}/REVAMP/dada2/ASVs_counts.tsv

    awk 'NR==1 {for(i=2;i<=NF;i++){sub(/^MP_/,"",$i);gsub(/[^A-Za-z0-9_]/,"_",$i);$i="MP_"$i}} 1' OFS='\t' ${outdirectory}/REVAMP/dada2/ASVs_counts.tsv > ${outdirectory}/REVAMP/dada2/tmp && mv ${outdirectory}/REVAMP/dada2/tmp ${outdirectory}/REVAMP/dada2/ASVs_counts.tsv

  else

    cp ${outdirectory}/ASVs_out/ASVs.fa ${outdirectory}/REVAMP/dada2/
    cp ${outdirectory}/ASVs_out/ASVs_counts.tsv ${outdirectory}/REVAMP/dada2/
    awk 'NR==1 {for(i=2;i<=NF;i++){sub(/^MP_/,"",$i);gsub(/[^A-Za-z0-9_]/,"_",$i);$i="MP_"$i}} 1' OFS='\t' ${outdirectory}/REVAMP/dada2/ASVs_counts.tsv > ${outdirectory}/REVAMP/dada2/tmp && mv ${outdirectory}/REVAMP/dada2/tmp ${outdirectory}/REVAMP/dada2/ASVs_counts.tsv

  fi
  
  echo "primerF=${primerF}" >> ${outdirectory}/REVAMP/config_file.txt
  echo "primerR=${primerR}" >> ${outdirectory}/REVAMP/config_file.txt
  echo "blastQueryCovCutoff=${blastQueryCovCutoff}" >> ${outdirectory}/REVAMP/config_file.txt
  echo "systemmemoryMB=${systemmemoryMB}" >> ${outdirectory}/REVAMP/config_file.txt
  echo "locationNTdatabase=${locationNTdatabase}" >> ${outdirectory}/REVAMP/config_file.txt
  echo "taxonomyCutoffs=${taxonomyCutoffs}" >> ${outdirectory}/REVAMP/config_file.txt
  echo "blastMode=${blastMode}" >> ${outdirectory}/REVAMP/config_file.txt
  
  echo "filterPercent=3" >> ${outdirectory}/REVAMP/figure_config_file.txt
  echo "filterPercentLowQualSamples=10" >> ${outdirectory}/REVAMP/figure_config_file.txt
  echo "pieScale=5.7" >> ${outdirectory}/REVAMP/figure_config_file.txt
  echo "filterLowQualSamples=FALSE" >> ${outdirectory}/REVAMP/figure_config_file.txt
  echo "removeNA=FALSE" >> ${outdirectory}/REVAMP/figure_config_file.txt
  echo "providedTaxaOfInterest=FALSE" >> ${outdirectory}/REVAMP/figure_config_file.txt
  echo "taxaOfInterestFile=NAN" >> ${outdirectory}/REVAMP/figure_config_file.txt
  echo "taxaOfInterestLevel=Order" >> ${outdirectory}/REVAMP/figure_config_file.txt
  
  echo "Sample" >> ${outdirectory}/REVAMP/sample_metadata.txt
  cat ${outdirectory}/sample_names.txt >> ${outdirectory}/REVAMP/sample_metadata.txt

  echo "cutadaptFinished=TRUE" >> ${outdirectory}/REVAMP/progress.txt
  echo "dada2_Finished=TRUE" >> ${outdirectory}/REVAMP/progress.txt

  cd "${outdirectory}"

  revamp.sh -p ${workingdirectory}/${outdirectory}/REVAMP/config_file.txt -f ${workingdirectory}/${outdirectory}/REVAMP/figure_config_file.txt -s ${workingdirectory}/${outdirectory}/REVAMP/sample_metadata.txt -r REVAMP -o REVAMP -t ${num_threads} -y -g

  echo "Finished REVAMP: `date`"
fi


