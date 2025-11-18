#!/bin/bash

#SBATCH --cpus-per-task=20
#SBATCH --mem=150g
#$SBATCH -e "%x.e.%j.txt"
#$SBATCH -o "%x.o.%j.txt"
#SBATCH --qos=short
#SBATCH --partition=m
#SBATCH --time=4:00:00

hostname
set -u

###################################################################################################
#extract variables
VARI=$(echo "$1" | sed 's/,/\t/g;s/"//g')
eval "$VARI"

TIME=$(date "+%s")

###################################################################################################
#setup-phase

#create path variables
locTMP=${TMPdir}fill_gaps/
RERUN=N

#if rerun is requested wipe content of locTMP
if [[ $RERUN == Y ]]; then
  rm -rf ${locTMP}*
fi

#create directories
mkdir $locTMP

#load tools
source ${SCRIPTdir}tools

#calculate THREADS
THREADS=$(($SLURM_CPUS_PER_TASK * 2))
echo $THREADS
###################################################################################################
#prepare analysis

if [[ ! -s ${locTMP}reads.fa ]]; then
  seqkit fq2fa --line-width 0 $rawFASTA > ${locTMP}reads.fa
fi

#!set assembly variable - even if file only copied in next step
currASSEMBLY=${locTMP}scaffolds.fa
NANOPOREreads=${locTMP}reads.fa

#only run if fresh gap-filling run or if a re-run is requested
#!took away if statement as it is problematic if different scaffolding settings are tested
#!better to always run longer script here than to risk looking at the wrong version
#@ if [[ ! -s ${locTMP}all-gaps.ID.seq.txt ]]; then
  #copy genome to local TMP
  rm -rf ${locTMP}scaffolds.fa*
  rm -rf ${OPENdir}gap-filling.log.txt

  #convert to single-line fasta and remove extra name-tag entires
  seqkit seq --only-id --upper-case --line-width 0 $FILLfile | seqkit rename --line-width 0 >${locTMP}scaffolds.fa
  cp $FILLfile ${locTMP}/
  #convert genome to 2bit
  faToTwoBit $currASSEMBLY ${locTMP}scaffolds.2bit

  #create choromosome size file
  seqkit fx2tab -n -l $currASSEMBLY | sort -k1,1 | tr -s '\t' '\t' >${locTMP}chrom.sizes

  #created file containing all gaps with names and identification-sequence
  twoBitInfo ${locTMP}scaffolds.2bit -nBed stdout  >${locTMP}all-gaps.bed

  #extend gap-locations by 1kb
  awk -v OFS="\t" '{
      $2=$2-1000
      $3=$3+1000
      $4=$1"::"NR
      print 
    }' ${locTMP}all-gaps.bed >${locTMP}all-gaps.extended.bed

  #extract gap-sequences for later gap-identification
  bedtools getfasta -tab -name -fi $currASSEMBLY -fo - -bed ${locTMP}all-gaps.extended.bed >${locTMP}all-gaps.ID.seq.txt
#@ fi

#---------------------------------------------------------------------------------------------------------
#create coordinates for flanking regions
if [[ ! -s ${locTMP}/flank_mapping_reads.fa ]]; then
  awk -v OFS="\t" -v SIZE=20000 -v CHROMsizes=${locTMP}chrom.sizes -v locTMP=$locTMP '
      BEGIN{
        while((getline LINE < CHROMsizes) > 0) {
          split(LINE,splitLINE,/\t| /)
          CHRsize[splitLINE[1]]=splitLINE[2]
        }
      }
      {
        print $0,$1"::"NR > locTMP "all-gaps.named.bed"
        if($2<SIZE+5000){
          print $1,5000,$2,$1"::"NR":!:US"
        }else{
          print $1,$2-SIZE,$2,$1"::"NR":!:US"
        }
        if($3+SIZE+5000 > CHRsize[$1]){
          print $1,$3,CHRsize[$1]-5000,$1"::"NR":!:DS"
        }else{
          print $1,$3,$3+SIZE,$1"::"NR":!:DS"
        }
      }' ${locTMP}all-gaps.bed >${locTMP}flanking-regions.bed

  mv ${locTMP}all-gaps.named.bed ${OPENdir}gaps.original.bed

  #extract sequence for flanking regions
  bedtools getfasta -fo ${locTMP}flanking-regions.fa -fi $currASSEMBLY -bed ${locTMP}flanking-regions.bed -name

  #map reads onto flanking regions
  minimap2 -2 -Q -ax map-ont --secondary=no -t 60 $currASSEMBLY ${NANOPOREreads} >${locTMP}reads_mapped_to_flankingRegions.sam

  samtools sort -@ $THREADS --output-fmt BAM ${locTMP}reads_mapped_to_flankingRegions.sam | bedtools bamtobed -i - > ${locTMP}reads_mapped_to_flankingRegions.bed

  bedtools intersect -wao -f 0.75 -a ${locTMP}flanking-regions.bed  -b ${locTMP}reads_mapped_to_flankingRegions.bed > ${locTMP}flank_mapping_reads.txt
  cut -f 8 ${locTMP}flank_mapping_reads.txt | sort | uniq > ${locTMP}flank_mapping_reads.IDs.txt
  seqkit grep --line-width 0 -f ${locTMP}flank_mapping_reads.IDs.txt ${NANOPOREreads} >${locTMP}/flank_mapping_reads.fa
fi

#---------------------------------------------------------------------------------------------------------
#!get gap-coordinate in current genome version
twoBitInfo ${locTMP}scaffolds.2bit -nBed stdout

#get the first gap
currGAP=$(twoBitInfo ${locTMP}scaffolds.2bit -nBed stdout | head -n1 | tail -n 1)
#@ currGAP=$(grep "5505594" ${locTMP}all-gaps.bed )
echo abc $currGAP

#extend gap-locations by 1kb
awk -v OFS="\t" '{
  $2=$2-1000
  $3=$3+1000
  $4=$1"::"NR
  print 
}' <(echo $currGAP) >${locTMP}currGAP.extended.bed

#extract gap-sequences for later gap-identification
bedtools getfasta -tab -name -fi $currASSEMBLY -fo - -bed ${locTMP}currGAP.extended.bed >${locTMP}currGAP.ID.seq.txt

#extract GAP ID based on sequence
currGAPseq=$(cut -f 2 ${locTMP}currGAP.ID.seq.txt)
GAPid=$(grep $currGAPseq ${locTMP}all-gaps.ID.seq.txt | cut -f 1)

#---------------------------------------------------------------------------------------------------------
#prepare loop
#clear
rm -rf ${locTMP}replaced.all.fa
rm -rf ${OPENdir}original-GapCoord.bed
rm -rf ${OPENdir}new-GapCoord.bed

#initiate skip-ahead variable
SKIP=0
allGAPprocessed=1
splitCONTIG=
BRIDGING=N
skipBRIDGING=N
nGAP=1
allGAPprocessed=0
nGAPtotal=$(cat ${locTMP}all-gaps.ID.seq.txt | wc -l)

############################################################################################################################################################################################################################################################################################################################################################################################################
#loop through all the gaps
while [[ ! -z $currGAP ]]; do

  printf "\n\n\nprocessing $GAPid \n\n\n"
  printf "ID=                 $GAPid\n">>${OPENdir}gap-filling.log.txt
  origGAP=$( grep $GAPid ${OPENdir}gaps.original.bed  | 
    awk -v OFS="\t" '{
      $2=$2-15000
      $3=$3+15000
      print
    }' )
  printf "originalLOCATION=   $origGAP \n" >>${OPENdir}gap-filling.log.txt
  echo $origGAP  | tr ' ' '\t' >> ${OPENdir}original-GapCoord.bed
  #@ echo $nGAP $allGAPprocessed $nGAPtotal >>${OPENdir}gap-filling.log.txt

  #echo currGAPseq >>${OPENdir}gap-filling.log.txt

  CHR=$(echo $currGAP | tr ' ' '\t' | cut -f 1)
  START=$(echo $currGAP | tr ' ' '\t' | cut -f 2)
  STOP=$(echo $currGAP | tr ' ' '\t' | cut -f 3)

  currTMP=${locTMP}${GAPid}/

  if [[ $skipBRIDGING == N ]]; then
    rm -rf ${currTMP}
  fi
  mkdir $currTMP

  #only run identifiaction of flanking regions and associated reads if not already existing
  if [[ ! -s ${currTMP}/reads.fa ]]; then
    #create coordinates for flanking regions
    grep $GAPid ${locTMP}flanking-regions.bed >${currTMP}flanking-regions.bed

    #extract sequence for flanking regions
    grep -A 1 $GAPid ${locTMP}flanking-regions.fa >${currTMP}flanking-regions.fa

    #map reads onto flanking regions
    grep $GAPid ${locTMP}flank_mapping_reads.txt >${currTMP}reads_mapped_to_flankingRegions.bed

    #extract IDs of reads overlapping the flanking regions
    cut -f 8  ${currTMP}reads_mapped_to_flankingRegions.bed | sort | uniq >${currTMP}IDs.txt

    #extract gap-reads from the full fasta file
    seqkit grep --line-width 0 -f ${currTMP}/IDs.txt ${locTMP}/flank_mapping_reads.fa | seqkit fx2tab |
      awk -v OFS="\t" '{
        print length($NF),$1,$NF
      }' | 
      sort -k1,1rn | cut -f 1 --complement | seqkit tab2fx --line-width 0 >${currTMP}/reads.fa
  fi

  #determine if both fanking regions contained within a single read
  rm -rf ${currTMP}bridging-ID.longest.txt
  awk -v OFS="\t" '{
    #@ if($9-$8 > $7*0.8 && $4+5000 < $2){
      split($4,splitNAME,/:!:/)
      X[$8]["COUNT"]+=1
      X[$8][splitNAME[2]]=$0
    #@ }
  }
  END{
    for(READ in X){
      if("US" in X[READ] && "DS" in X[READ] && X[READ]["COUNT"]==2 ){
        split(X[READ]["US"],splitUS,/ |\t/)
        split(X[READ]["DS"],splitDS,/ |\t/)
        
        if( splitUS[5] == splitDS[5]){
          n=split(READ,splitREAD,/::|=/)
          for(i=1; i<=n; i++0){if(splitREAD[i]=="length") READlength=splitREAD[i+1]}
          print READ,READlength
        }
      }
    }
  }' ${currTMP}reads_mapped_to_flankingRegions.bed | sort -k2,2nr | cut -f1  >${currTMP}bridging-ID.longest.all.txt

  #preset empty SCAFFstat variable
  SCAFFstat=

  #if a bridging read exists use this for polishing and then gapfilling
  if [[ -s ${currTMP}bridging-ID.longest.all.txt && $skipBRIDGING == N ]]; then
    printf "MODE=               bridgingRead \n" >>${OPENdir}gap-filling.log.txt

    BRIDGING=Y
    nREADS=$(cat ${currTMP}bridging-ID.longest.all.txt | wc -l)
    printf "nBridgingReads=     $nREADS \n" >>${OPENdir}gap-filling.log.txt

    #get sequence for longest bridging read
    #!switched completely to gap-reads - unclear if ok for polishing
    head -n 1 ${currTMP}bridging-ID.longest.all.txt > ${currTMP}bridging-ID.longest.txt

    seqkit grep --line-width 0 -f ${currTMP}bridging-ID.longest.txt ${currTMP}/reads.fa | gzip >${currTMP}/longest-read.fa.gz
    seqkit grep --line-width 0 -v -f ${currTMP}bridging-ID.longest.txt ${currTMP}/reads.fa >${currTMP}/reads.exclLongest.fa

    #test how often flanks map - prevents wasting time for polishing on bad reads
    rm -rf ${currTMP}error.bridging.txt
    minimap2 -2 -Q -x map-ont -t $THREADS ${currTMP}/longest-read.fa.gz ${currTMP}flanking-regions.fa | 
      awk -v OFS="\t" -v TMP=$currTMP '{
        if($4-$3>$2*0.8){
          X[$1]+=1
        }
      }
      END{
        for(i in X){
          if (X[i]>1){
            print "flank "i" mapping multiple times on bridging" > TMP "error.bridging.txt"
          }
        }
      }'
      
    if [[ ! -s ${currTMP}error.bridging.txt ]]; then

      #map all reads to the bridging read
      minimap2 -2 -Q -x map-ont --secondary=no -t $THREADS ${currTMP}/longest-read.fa.gz ${currTMP}/reads.exclLongest.fa >${currTMP}reads_mapped_bridging.paf

      #polish bridging read
      racon -m 8 -x -6 -g -8 -w 500 -t $THREADS ${currTMP}/reads.exclLongest.fa ${currTMP}reads_mapped_bridging.paf ${currTMP}/longest-read.fa.gz >${currTMP}bridging.polished.fa

      #generate contig.raw.fa required for replacing the gap in the genome
      rm -rf ${currTMP}contig.raw.fa
      cp ${currTMP}bridging.polished.fa ${currTMP}contig.raw.fa
    else
      printf "bridgingERROR= \n" >>${OPENdir}gap-filling.log.txt
      cat ${currTMP}error.bridging.txt >>${OPENdir}gap-filling.log.txt
      touch ${currTMP}contig.raw.fa
    fi
  elif [[ $skipBRIDGING == Y ]]; then
    #delete contig to skip-ahead to assembly
    rm -rf ${currTMP}contig.raw.fa
    skipBRIDGING=N
  fi

  if [[ ! -s ${currTMP}contig.raw.fa && $BRIDGING == N ]]; then
    printf "MODE=               assembleReads \n" >>${OPENdir}gap-filling.log.txt

    #prepare reads for assembly
    cat ${currTMP}/reads.fa | gzip >${currTMP}/reads.fa.gz
  
    #assemble reads
    wtdbg2 -x ont -g 100k -i ${currTMP}/reads.fa.gz -t 16 -fo ${currTMP}wtdbg2-out
    wtpoa -t 16 -i ${currTMP}wtdbg2-out.ctg.lay.gz -fo ${currTMP}dbg.raw.fa

    #test if both flanking regions contained in a single contig
    minimap2 -2 -Q -x map-ont  -t 60 ${currTMP}dbg.raw.fa ${currTMP}flanking-regions.fa >${currTMP}flanking_mapped_to_contigs.paf

    #reset variable and splitCONTIG file for next round
    OKcontig=
    rm -rf ${currTMP}splitCONTIG.bed
    #test if a contig or scaffold containing both flanking regions exist
    OKcontig=$(awk -v OFS="\t" -v currTMP=$currTMP '
    {  
        if($4-$3 >$2*0.4){
          if( ($1~"US" && $4 > $2-2000) || ($1~"DS" && $3 < 2000) ) {
            split($1,splitNAME,/:!:/)
            X[$6][splitNAME[2]]=$0
          }
        }
    }
    END{
      for(i in X){
        if("US" in X[i] && "DS" in X[i]){
          OK=i
          nOK+=1
        }
      }
      if(nOK == 1){
        print OK
      }else{
        for(i in X){
          if("US" in X[i] ){
            nUS+=1
            US=i
            split(X[i]["US"], splitLINE,/ |\t/)
            USstrand=splitLINE[5]
            USstart=splitLINE[8]
            USlength=splitLINE[7]
          }
          if("DS" in X[i] ){
            nDS+=1
            DS=i
            split(X[i]["DS"], splitLINE,/ |\t/)
            DSstrand=splitLINE[5]
            DSstart=splitLINE[8]
            DSlength=splitLINE[7]
          }
        }
        if(nUS == 1 && nDS == 1 ){
          if(USstart < DSstart){
            print US,0,USlength,"1-UScontig",0,USstrand > currTMP "splitCONTIG.bed"
            print DS,0,DSlength,"2-DScontig",0,DSstrand > currTMP "splitCONTIG.bed"
          }else{
            print DS,0,DSlength,"2-DScontig",0,DSstrand > currTMP "splitCONTIG.bed"
            print US,0,USlength,"1-UScontig",0,USstrand > currTMP "splitCONTIG.bed"
          }
        }else{
          print "not exactly 1 contig or scaffold containing both flanking regions or clean split-contigs" > currTMP "evaluation.log"
        }
      }
    }' ${currTMP}flanking_mapped_to_contigs.paf)

    rm -rf ${currTMP}contig.raw.fa


    if [[ ! -z $OKcontig ]]; then

      printf "contigStatus=       $OKcontig contains both flanking regions \n" >>${OPENdir}gap-filling.log.txt
      seqkit grep --line-width 0 -p $OKcontig ${currTMP}dbg.raw.fa >${currTMP}contig.tmp.fa

      minimap2 -2 -Q -x map-ont  -t $THREADS ${currTMP}contig.tmp.fa ${currTMP}/reads.fa >${currTMP}reads_mapped_wtcbg-contig.paf
      racon -m 8 -x -6 -g -8 -w 500 -t $THREADS ${currTMP}/reads.fa ${currTMP}reads_mapped_wtcbg-contig.paf ${currTMP}contig.tmp.fa >${currTMP}contig.raw.fa

      #set variable if scaffold used for gapfilling
      SCAFFstat=$(grep -v ">" ${currTMP}contig.raw.fa | grep N)
    elif [[ -s ${currTMP}splitCONTIG.bed ]]; then
      splitCONTIG=Y
      printf "contigStatus=       split contig available - fusing with Ns \n" >>${OPENdir}gap-filling.log.txt
      sort -k4,4n ${currTMP}splitCONTIG.bed > ${currTMP}splitCONTIG.sort.bed
      bedtools getfasta -tab -s -name -fi ${currTMP}dbg.raw.fa -fo ${currTMP}splitCONTIG.tab -bed ${currTMP}splitCONTIG.sort.bed
       
      grep $UScontig ${currTMP}splitCONTIG.tab | cut -f 2
      awk -v OFS="\t" '
      {
        if(NR==1){
          print ">splitCONTIG"
          X=$NF"NNNNNNNNNNNNNNN"
        }else{
          X=X$NF
        }
      }
      END{
        print X
      }' ${currTMP}splitCONTIG.tab > ${currTMP}contig.tmp.fa

      minimap2 -2 -Q -x map-ont  -t $THREADS ${currTMP}contig.tmp.fa ${currTMP}/reads.fa >${currTMP}reads_mapped_wtcbg-contig.paf
      racon -m 8 -x -6 -g -8 -w 500 -t $THREADS ${currTMP}/reads.fa ${currTMP}reads_mapped_wtcbg-contig.paf ${currTMP}contig.tmp.fa >${currTMP}contig.raw.fa
    fi

  fi

  #!if only single contig
  if [[ -s ${currTMP}contig.raw.fa ]]; then
    #verify that both flanking regions are contained in the contig
    minimap2 -2 -Q -x map-ont -t 60 ${currTMP}contig.raw.fa ${currTMP}flanking-regions.fa >${currTMP}flanking_to_contig.paf

    if [[ $BRIDGING == Y ]]; then
      cp ${currTMP}flanking_to_contig.paf ${currTMP}flanking_to_bridging.paf
    fi

    #test output if only 2 valid flanking region mappings are present
    awk -v OUTFILE=${OPENdir}gap-filling.log.txt -v currTMP=$currTMP '
    {
        #@ if($4-$3 > $2*0.8 ){
        if( ($1~"US" && $4 > $2-2000) || ($1~"DS" && $3 < 2000) && $4-$3 > 5000 ){
          split($1,splitNAME,/:!:/)
          X["COUNT"]+=1
          X["FLANK"][splitNAME[2]]=$0 }
      }
      END{
        if(X["COUNT"]==2) {
          if("US" in X["FLANK"] && "DS" in X["FLANK"]){
            split(X["FLANK"]["US"],splitUS,/ |\t/)
            split(X["FLANK"]["DS"],splitDS,/ |\t/)
            if(splitUS[5] == splitDS[5]){
              if(splitUS[8] < splitDS[8]){
                ctgSTART=splitUS[8]
                ctgEND=splitDS[9]
                #@ if(splitUS[8]<15000){ctgSTART=0;}else{ctgSTART=splitUS[8]-0}
                #@ if(splitDS[7]<splitDS[9]+15000){ctgEND=splitDS[7];}else{ctgEND=splitDS[9]+15000}
                print splitUS[6],ctgSTART,ctgEND,"ctg",0,splitUS[5] >currTMP "ctgRegion.bed.raw"
              }else{
                ctgSTART=splitDS[8]
                ctgEND=splitUS[9]
                #@ if(splitDS[8]<15000){ctgSTART=0;}else{ctgSTART=splitDS[8]-15000}
                #@ if(splitUS[7]<splitUS[9]+15000){ctgEND=splitUS[7];}else{ctgEND=splitUS[9]+15000}
                print splitUS[6],ctgSTART,ctgEND,"ctg",0,splitUS[5] >currTMP "ctgRegion.bed.raw"
              }
              print "OK"
            }else{
              print "flanking mapping in different orientation" 
            }
            
          }else{
            print "not both flanks present" 
          }
        }else{
          if(X["COUNT"]<2){
            print "less than 2 flanking region-mappings" 
          }else{
            print "more than 2 flanking region-mappings" 
          }
        }
      }' ${currTMP}flanking_to_contig.paf >${currTMP}evaluation.log

    #!evaluate status
    STATUS=$(cat ${currTMP}evaluation.log)
    echo $STATUS

    #!STATUS test
    if [[ $STATUS == OK ]]; then
      #delete error.txt
      rm -rf ${currTMP}error.txt

      cat ${currTMP}ctgRegion.bed.raw | tr ' ' '\t' > ${currTMP}ctgRegion.bed
      #extract relevan region from contig
      rm -rf ${currTMP}contig.raw.fa.fai
      bedtools getfasta -s -fi ${currTMP}contig.raw.fa -fo ${currTMP}contig.fa -bed ${currTMP}ctgRegion.bed
      #!cp ${currTMP}contig.raw.fa ${currTMP}contig.fa

      #map contig to the genome
      minimap2 -2 -Q -x map-ont --secondary=no -t 60 $currASSEMBLY ${currTMP}contig.fa >${currTMP}contig_to_scaffold.paf
      #check if everything is ok and if so output the bed-files required for sequence replacement
      awk -v OFS="\t" -v SIZE=15000 -v currTMP=$currTMP -v CHR=$CHR -v START=$START -v STOP=$STOP '{
          if($4-$3>SIZE && $6 == CHR && ($3<3000 || $4>$2-3000)){
            X+=1
            Y[NR]=$0  
          }
        }
        END{
          #only alow up to 2 mappings (either spanning gap or split alignment)
          if(X <= 2){
            contigSTART=10000000000
            contigSTOP=0
            chromSTART=1000000000000000
            chromSTOP=0
            n=1
            for( i in Y){
              split(Y[i],splitLINE,/ |\t/)
              if(n == 1){
                STRAND=splitLINE[5]
                print STRAND
                n=n+1
              }
              if( STRAND == splitLINE[5]){
                CONTIG=splitLINE[1]
                if(splitLINE[3]<contigSTART){contigSTART=splitLINE[3]}
                if(splitLINE[4]>contigSTOP){contigSTOP=splitLINE[4]}
                CHROM=splitLINE[6]
                print Y[i]
                if(splitLINE[8]<chromSTART){chromSTART=splitLINE[8]}
                if(splitLINE[9]>chromSTOP){chromSTOP=splitLINE[9]}

              }else{
                print "different strands" > currTMP "error.txt"
                for(i in Y){
                  print Y[i]> currTMP "error.txt"
                }
                exit 1
              }
            }
            if( CHROM==CHR && chromSTART<START && chromSTOP>STOP){
              print CONTIG,contigSTART,contigSTOP,"contig",1,STRAND > currTMP "contig.bed"
              print CHROM,chromSTART,chromSTOP,"chrom",1,"+" > currTMP "chrom.bed"
            }else{
              print "ohoh",CHROM"=="CHR,chromSTART"<"START,chromSTOP">"STOP > currTMP "error.txt"
            }

          }else{
            print  "not 2 mappings" > currTMP "error.txt"
            for(i in Y){
              print Y[i]> currTMP "error.txt"
            }
            exit 1
          }
        } ' ${currTMP}contig_to_scaffold.paf

      #if everything is fine replace the sequence
      if [[ ! -s ${currTMP}error.txt ]]; then
        #extract contig sequence
        rm -rf ${currTMP}contig.fa.fai
        rm -rf ${currASSEMBLY}.fai
        bedtools getfasta -s -tab -fi ${currTMP}contig.fa -fo ${currTMP}replacement.tab -bed ${currTMP}contig.bed
        bedtools getfasta -s -tab -fi $currASSEMBLY -fo ${currTMP}toReplace.tab -bed ${currTMP}chrom.bed

        toREPLACE=$(cat ${currTMP}toReplace.tab | cut -f 2)
        cat ${currTMP}replacement.tab | cut -f 2 >${currTMP}contig.seq

        seqkit fx2tab --line-width 0 $currASSEMBLY |
          awk -v contigSEQ=${currTMP}contig.seq -v chromBED=${currTMP}chrom.bed '
          BEGIN{
            while((getline LINE < chromBED) > 0) {
              split(LINE,splitLINE,/ |\t/)
              CHROM=splitLINE[1]
              START=splitLINE[2]
              STOP=splitLINE[3]
            }
            while((getline LINE < contigSEQ) > 0) {
              SEQ=LINE
            }
          }
          {
            if($1 == CHROM){
              print ">"$1"\n" substr($NF,1,START) SEQ substr($NF,STOP,length($NF))
              #print length(SEQ)
            }else{
              print ">"$1 "\n" $NF 
              #a=b
            }
          }' >${currTMP}genome.fa

        rm -rf ${currASSEMBLY}
        rm -rf ${currASSEMBLY}.fai
        cp ${currTMP}genome.fa $currASSEMBLY

        #add inserted sequence to file for later mapping to get coordinates
        echo ">"$currGAP >>${locTMP}replaced.all.fa
        cut -f 2 ${currTMP}replacement.tab >>${locTMP}replaced.all.fa

        #add replaced and replacement length to log
        replacementLENGTH=$( awk '{print length($NF) }' ${currTMP}replacement.tab ) 
        replacedLENGTH=$( awk '{print length($NF) }' ${currTMP}toReplace.tab )
        DIFF=$(( $replacementLENGTH - $replacedLENGTH ))
        printf "replacedLENGTH=     $replacedLENGTH \n" >>${OPENdir}gap-filling.log.txt
        printf "replacementLENGTH=  $replacementLENGTH \n" >>${OPENdir}gap-filling.log.txt
        printf "CHANGE=             $DIFF \n" >>${OPENdir}gap-filling.log.txt

        #determine position of the replaced region in the genome
        awk -v OFS="\t" -v ID=$GAPid '{
          print ">"ID"\n" $2
        }' ${currTMP}replacement.tab > ${currTMP}replacement.fa
        minimap2 ${currASSEMBLY} ${currTMP}replacement.fa | awk -v OFS="\t" '{
          print $6,$8,$9,$1
        }' >${currTMP}replacement.coordinate.bed
        newGAP=$(cat ${currTMP}replacement.coordinate.bed )
        printf "newLOCATION=        $newGAP \n" >>${OPENdir}gap-filling.log.txt
        echo $newGAP | tr ' ' '\t' >> ${OPENdir}new-GapCoord.bed

        printf "RESULT=             succesfully replaced gap \n\n\n" >>${OPENdir}gap-filling.log.txt

        #reset variables
        BRIDGING=N

        if [[ $splitCONTIG == Y ]]; then
          SKIP=$(($SKIP + 1))
        fi
        splitCONTIG=
      elif [[ $BRIDGING == Y ]]; then
        skipBRIDGING=Y
        BRIDGING=N
        cat ${currTMP}error.txt >>${OPENdir}gap-filling.log.txt
        printf "RESULT=             retry with assembly \n" >>${OPENdir}gap-filling.log.txt
      else
        printf "PROBLEM= \n">>${OPENdir}gap-filling.log.txt
        cat ${currTMP}error.txt >>${OPENdir}gap-filling.log.txt
        echo $currGAP - error.txt present
        SKIP=$(($SKIP + 1))
        newGAP=$(cat ${locTMP}currGAP.extended.bed )
        echo newLOCATION=        $newGAP >>${OPENdir}gap-filling.log.txt
        printf "RESULT=             contig does not match genome position \n\n\n" >>${OPENdir}gap-filling.log.txt
      fi
    elif [[ $BRIDGING == Y ]]; then
      skipBRIDGING=Y
      BRIDGING=N
      printf "RESULT=             retry with assembly \n" >>${OPENdir}gap-filling.log.txt
    else
      echo ctgEval=  $currGAP - OK status not validated:
      echo $STATUS
      SKIP=$(($SKIP + 1))
      newGAP=$(cat ${locTMP}currGAP.extended.bed )
      echo newLOCATION=        $newGAP >>${OPENdir}gap-filling.log.txt
      printf "RESULT=             contig status not OK \n\n\n" >>${OPENdir}gap-filling.log.txt
    fi

  elif [[ $BRIDGING == Y ]]; then
    skipBRIDGING=Y
    BRIDGING=N
    printf "RESULT=             retry with assembly \n" >>${OPENdir}gap-filling.log.txt
  else
    echo $currGAP - multiple contigs
    SKIP=$(($SKIP + 1))
    newGAP=$(cat ${locTMP}currGAP.extended.bed )
    echo newLOCATION=        $newGAP >>${OPENdir}gap-filling.log.txt
    printf "RESULT=             multiple contigs \n\n\n" >>${OPENdir}gap-filling.log.txt
  fi

  if [[ $skipBRIDGING == N ]]; then
    #convert genome to 2bit
    rm -rf ${locTMP}*.fai
    rm -rf ${locTMP}scaffolds.2bit
    faToTwoBit $currASSEMBLY ${locTMP}scaffolds.2bit

    #create choromosome size file
    seqkit fx2tab -n -l $currASSEMBLY | sort -k1,1 | tr -s '\t' '\t' >${locTMP}chrom.sizes

    #if scaffold was used for filling add new flanking regions to ID-file
    if [[ ! -z $SCAFFstat ]]; then
      #created file containing all gaps with names and identification-sequence
      twoBitInfo ${locTMP}scaffolds.2bit -nBed stdout | head -n 1 >${locTMP}scaff-gap.bed

      #extend gap-locations by 1kb
      awk -v OFS="\t" -v GAPid=$GAPid '{
      $2=$2-1000
      $3=$3+1000
      $4=GAPid"::"NR"::sacffold"
      print 
    }' ${locTMP}scaff-gap.bed >${locTMP}scaff-gap.extended.bed

      #extract gap-sequences for later gap-identification
      rm -rf ${currASSEMBLY}.fai
      bedtools getfasta -tab -name -fi $currASSEMBLY -fo - -bed scaff-gap.extended.bed >>${locTMP}all-gaps.ID.seq.txt
    fi

    #!get next gap location
    #add skip ahead to extract the next gap to process
    nGAP=$((1 + $SKIP))
    allGAPprocessed=$(($allGAPprocessed + 1))
    
    echo $nGAP $allGAPprocessed $nGAPtotal

    currGAP=
    GAPswitch=N
    while [[ $GAPswitch == N ]]; do
      #@ if [[ $allGAPprocessed -le $nGAPtotal ]]; then
        currGAP=$(twoBitInfo ${locTMP}scaffolds.2bit -nBed stdout | sed -n  ${nGAP}p )
        twoBitInfo ${locTMP}scaffolds.2bit -nBed stdout 
        echo $currGAP $nGAP $allGAPprocessed

        if [[ ! -z $currGAP ]]; then

          #extend gap-locations by 1kb
          awk -v OFS="\t" '{
            $2=$2-1000
            $3=$3+1000
            $4=$1"::"NR
            print 
          }' <(echo $currGAP) >${locTMP}currGAP.extended.bed

          #extract gap-sequences for later gap-identification
          bedtools getfasta -tab -name -fi $currASSEMBLY -fo - -bed ${locTMP}currGAP.extended.bed >${locTMP}currGAP.ID.seq.txt

          #extract GAP ID based on sequence
          currGAPseq=$(cut -f 2 ${locTMP}currGAP.ID.seq.txt)
          GAPid=$(grep $currGAPseq ${locTMP}all-gaps.ID.seq.txt | cut -f 1)

          if [[ -z $GAPid && $allGAPprocessed -le $nGAPtotal ]]; then
            #if gap is not identifiable anymore skip to the next one
            printf "gap not identifiable - skipping ahead \n\n\n" >>${OPENdir}gap-filling.log.txt
            nGAP=$(( 1 + $nGAP ))
            SKIP=$(( $SKIP + 1 ))
            allGAPprocessed=$(( $allGAPprocessed + 1 ))
          elif [[ $allGAPprocessed -le $nGAPtotal ]]; then
            GAPswitch=Y
          else
            printf "all done \n\n\n" >>${OPENdir}gap-filling.log.txt
            GAPswitch=Y
          fi
        #@ fi
      else 
        GAPswitch=Y
      fi
    done
  fi
done

exit
