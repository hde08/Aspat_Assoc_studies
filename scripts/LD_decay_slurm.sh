#!/bin/bash
#Execute file : sbatch /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/LD_decay_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
#SBATCH --nodelist=R740xd
#SBATCH --partition=local

### JOB NAME
#SBATCH -J LD

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=10G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/ld_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/ld_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1-4%4        	# job array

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

#PATH
#INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/"
#OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/LD_decay/"
#BASE="aspat_clean"
#cd ${OUTDIR}
#
#G=${SLURM_ARRAY_TASK_ID}
#
##Remove related individuals for computation of LD decay 
#KEEP="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/aspat_clean_filtered2_Group${G}_noclones.filelist.txt"
#awk '{print "0", $0}' "${KEEP}" > "/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/aspat_clean_filtered2_Group${G}_noclones_plinkformat.filelist.txt"
#KEEP_PLINK="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/aspat_clean_filtered2_Group${G}_noclones_plinkformat.filelist.txt"
#
#
##Parameters :
##Retain 1% of variants
##Compute r2 in a 100kb distance 
##Compute r2 for a maximum of 999999 variants 
##Prevent error due to unrecognized chromosome codes 
##Compute LD decay on set of high quality variants (no max genotype filtering) : mac>1, missing=05/20%, 5<mean-DP<20
##maf>0.1
#
##1. From set of variants with GQ>20 
#MISS=(05 20)
#for M in ${MISS[@]};
#    do
#    
#    start=`date +%s`
#    echo `Start computing LD decay`
#    plink --allow-extra-chr --ld-window 999999 --ld-window-kb 100 --ld-window-r2 0 --maf 0.1 --keep "${KEEP_PLINK}"  --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_${M}mis_nomaf_Group${G}" --r2 --thin 0.5 --vcf "${INDIR}${BASE}_all_chr_SNP_filtered_2_${M}mis_nomaf_Group${G}.vcf.gz" --threads 1 --const-fid 0  
#    end=`date +%s`
#    echo Execution time was `expr $(( ($end - $start) / 60))` minutes.  
#    
#done

#2. From set of variants with GQ>15


#3. Compute LD decay from imputed genotypes
#Low relatedness between individuals (r<0.2)
INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/LD_decay/"
BASE="aspat_clean"
r="0.2"
G=${SLURM_ARRAY_TASK_ID}

GQ_LIST=(15 20)
for GQ in ${GQ_LIST[@]};
    do
    
    start=`date +%s`
    echo `Start computing LD decay`
    plink --allow-extra-chr --ld-window 999999 --ld-window-kb 100 --ld-window-r2 0 --maf 0.1 --keep "${INDIR}Imputed_files/${BASE}_filtered2_Group${G}_relat${r}_plinkformat.filelist.txt" --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_maf0.1_Group${G}_relat${r}" --r2 --thin 0.1 --vcf "${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_nomaf_Group${G}.vcf.gz" --threads 1 --const-fid 0  
    end=`date +%s`
    echo Execution time was `expr $(( ($end - $start) / 60))` minutes.  
    
done


