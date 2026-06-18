#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/pop_structure/LD_decay_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=nea-sms 
#SBATCH --partition=local

### JOB NAME
#SBATCH -J LD_decay

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=5G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/ld_decay_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/ld_decay_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1-4%4     	# job array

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

### Ressources : Load compatible java version
#module load gcc-11.4.1/jdk/17.0.2_openjdk-rplh5ry


# This job's working directory :
echo Working Directory is $PBS_O_WORKDIR
cd $PBS_O_WORKDIR

ulimit -s unlimited

rm $PBS_NODEFILE

################################################################################
########### 1. Computation of LD decay within each population ##################
################################################################################

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Postfilter_data/"
OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/ld_decay/"

G=${SLURM_ARRAY_TASK_ID}

BASE="aspat_clean"

GQ=15
MISS=30
FILT="_allrelated"

VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_imputed"
LD_FILE="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_imputed"

#Parameters :
#Retain 10% of variants
#Compute r2 in a 100kb distance 
#Compute r2 for a maximum of 999999 variants 
#Prevent error due to unrecognized chromosome codes 
#maf>0.1

#1. Compute LD decay from imputed genotypes
#Low relatedness between individuals (r<0.2)

plink --allow-extra-chr --ld-window 999999 --ld-window-kb 100 --ld-window-r2 0 --maf 0.1 --out "${LD_FILE}" --r2 --thin 0.1 --vcf "${VCF}.vcf.gz" --threads 1 --const-fid 0  

rm "${LD_FILE}.nosex"
rm "${LD_FILE}.log"
    


