#!/usr/bin/bash

#SBATCH --cpus-per-task=4
#SBATCH -e "%x.e.%j.txt"
#SBATCH -o "%x.o.%j.txt"
#SBATCH --time=24:00:00
#SBATCH --qos=medium
#SBATCH --mem=15g

set -u
###################################################################################################
#extract variables
VARI=$1
splitVARI=$(echo "$1" | sed 's/,/\t/g;s/"//g')
eval "$splitVARI"
echo $1 | tr ',' '\n'

TIME=$(date "+%s")

printf "start of pipeline\n\n" >"${LOG}time-log.txt"

###################################################################################################
#setup-phase

TMPdirRAW=$TMPdir
echo $TMPdir
source ${SCRIPTdir}tools
THREADS=$(( $SLURM_CPUS_PER_TASK * 2 ))
###################################################################################################
#scaffold using RagTag

if [[ $skipSCAFF == N ]]; then
  rm -rf ${OPENdir}scaffold
  if [[ $COMPUTING == C ]]; then
    sbatch --parsable --wait --job-name=scaffold -o "%x.o.%A-%a.txt" -e "%x.e.%A-%a.txt" --cpus-per-task=10 --mem=25g --wrap="RagTag scaffold -r -t 20 -w -o ${OPENdir}scaffold $refFASTA $assemblyFASTA  " 
  else
    RagTag scaffold -r -t $THREADS -w -o ${OPENdir}scaffold $refFASTA $assemblyFASTA 
  fi

  FILLfile=${OPENdir}scaffold/ragtag.scaffold.fasta
  #run assembly eavluation pipeline
  annotateCOMMAND="annotate_assembly.sh -A ${OPENdir}scaffold/ragtag.scaffold.fasta   -N ragtag.scaffold   -r $rawFASTA -DHF"
  echo $annotateCOMMAND >> ${OPENdir}log.txt
  eval $annotateCOMMAND
else
  FILLfile=$assemblyFASTA
fi


###################################################################################################
###################################################################################################
#

VARI=${VARI},FILLfile=${FILLfile},OPENdir=${OPENdir}FILL_myCode/
mkdir $OPENdir/FILL_myCode/
COMMAND="${SCRIPTdir}fill_gaps.sh"

if [[ $COMPUTING == C ]]; then
  sbatch --wait $COMMAND ${VARI}
else
  #Simulate arrayID by adding it manually to VARI
  echo $OPENdir
  VARI="${VARI}"
  $COMMAND ${VARI} 2>&1 | tee ${OPENdir}log.txt
fi

cp ${TMPdir}fill_gaps/scaffolds.fa ${OPENdir}FILL_myCode/gap-filled.fa
#run assembly eavluation pipeline
annotateCOMMAND="annotate_assembly.sh -A ${OPENdir}FILL_myCode/gap-filled.fa -N filled_$finishNAME -V $VERSION  -r $rawFASTA -DHF"
echo $annotateCOMMAND >> ${OPENdir}log.txt
eval $annotateCOMMAND


exit
###################################################################################################
