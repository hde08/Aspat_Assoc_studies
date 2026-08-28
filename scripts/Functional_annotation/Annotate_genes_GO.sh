#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/Functional_annotation/Annotate_genes_GO.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=pecnea-02
#SBATCH --partition=local

### JOB NAME
#SBATCH -J FuncA

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=50G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/go_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/go_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=8		# number of cores per job

#SBATCH --array=1  	# job array 1-6%2      

### Ressources

# This job's working directory :
echo Working Directory is $SLURM_SUBMIT_DIR
export PBS_O_WORKDIR=$SLURM_SUBMIT_DIR

echo Running on host `hostname`
echo Time is `date`
echo Directory is `pwd`
echo NTASKS $SLURM_NTASKS

echo This job runs on the following processors :
##PBS_NODEFILE=`srun hostname`
PBS_NODEFILE=$SLURM_SUBMIT_DIR/node_list_$SLURM_JOB_ID.txt
printf '%s\n' `srun hostname` > $PBS_NODEFILE
export PBS_NODEFILE=$PBS_NODEFILE

###echo `cat $SLURM_JOB_NODELIST`
#`scontrol show hostnames $SLURM_JOB_NODELIST`

NPROCS=`wc -l < $PBS_NODEFILE`
NNODES=`uniq $PBS_NODEFILE | wc -l`
echo This job has allocated $NPROCS cpus
echo This job has allocated $NNODES servers


rm $PBS_NODEFILE

###############################################################################################
########### 1. Retrieve GO terms associated with reference genome              ################
###############################################################################################

REFDIR="/home/hdenis/Github/Aspat_Assoc_studies/data/Ref_genomes/"
REF="Amil_scaffolds_final_v3"


module load conda
conda activate gffread_env

#1. Extract coding sequences using gffread 
#gffread ${REFDIR}Amil_v2.gff \
#-g GCF_013753865.1_Amil_v2.1_genomic.fna \
#-y ${REFDIR}Amil_v2_proteins.fa
#
##Extract coding sequences from previous reference genome version 
#gffread ${REFDIR}${REF}.gff \
#-g ${REFDIR}${REF}.fa \
#-y ${REFDIR}${REF}_proteins.fa

#Make protein sequences from the two reference genome version
conda activate blast 

makeblastdb -in ${REFDIR}${REF}_proteins.fa -dbtype prot

#blastp \
#  -query ${REFDIR}Amil_v2_proteins.fa \
#  -db ${REFDIR}${REF}_proteins.fa \
#  -outfmt "6 qseqid sseqid pident length evalue bitscore" \
#  -max_target_seqs 1 \
#  -evalue 1e-20 \
#  >  ${REFDIR}Amil_v2_v3_protein_mapping.tsv
#  
##Strict filtering of the mapping between reference genomes 
#awk '$3 >= 90 && $5 <= 1e-20' ${REFDIR}Amil_v2_v3_protein_mapping.tsv > ${REFDIR}Amil_v2_v3_protein_mapping_filtered.tsv
#
##Convert transcriptID to locusID for the old genome 
#awk -F'\t' '
#BEGIN{OFS="\t"}
#
#$3=="gene"{
#    loc=""
#    if(match($9,/Name=([^;]+)/,a)) loc=a[1]
#}
#
#$3=="mRNA"{
#    tx=""
#    if(match($9,/ID=([^;]+)/,a)) tx=a[1]
#    sub(/^rna-/,"",tx)
#    print tx,loc
#}
#' ${REFDIR}Amil_v2.gff > ${REFDIR}transcript_to_LOC.tsv
#
##Append LocID to BLAST output
#awk 'BEGIN{OFS="\t"}
#FNR==NR{
#    map[$1]=$2
#    next
#}
#{
#    tx=$1
#    sub(/^rna-/,"",tx)
#    print $0,map[tx]
#}
#' ${REFDIR}transcript_to_LOC.tsv ${REFDIR}Amil_v2_v3_protein_mapping_filtered.tsv > ${REFDIR}Amil_v2_v3_protein_mapping_LOC.tsv

#NOTE : Now we can use the correspondance file NCBI_REFseq_assemblyID_mapping.txt to map the new reference genome transcript to the assemblyID of the previous version and see if they are differentially expressed under heat stress in the Dixon 2020 meta-analysis 
  

#2. Retrieve GO terms associated with proteins 

#Correct formatting issue with a small subset of transcripts 
#sed '/^>/! s/\./X/g' \
#${REFDIR}${REF}_proteins.fa \
#> ${REFDIR}${REF}_proteins_clean.fa



/home/hdenis/Programs/interproscan/interproscan-5.78-109.0/interproscan.sh \
-i ${REFDIR}${REF}_proteins_clean.fa \
-f tsv \
-goterms \
-cpu 8 \
-o ${REFDIR}${REF}_proteins_GO_annotation.tsv

#Consider re-running interproscan to get exact protein names 

#Retrieve molecular functions specifally once interproscan installed 


#NOTE UniProtKB ID can be linked to Entrez name here :
#https://www.uniprot.org/tool-dashboard



/home/hdenis/Programs/interproscan/interproscan-5.78-109.0/interproscan.sh \
-i ${REFDIR}${REF}_proteins_clean_test.fa \
-f tsv \
-goterms \
-cpu 8 \
-o ${REFDIR}${REF}_proteins_GO_annotation_test.tsv


















