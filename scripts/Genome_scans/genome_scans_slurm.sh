#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/Genome_scans/genome_scans_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=pecnea-02
#SBATCH --partition=lake

### JOB NAME
#SBATCH -J SELSCAN

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=10G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/selscan_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/selscan_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1-4%4   	# job array 1-6%2      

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
########### 1. Detect loci under selection using genome scans  ################################
###############################################################################################

#Script to perform selective sweeps genomic scans using selscan v2.1.0

INDIR="/nvme/bio/data_hdenis/Genome_scans/"
OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/genome_scans/"
BASE="aspat_clean"

GQ=15
MISS=30

G=${SLURM_ARRAY_TASK_ID} 

VCF="${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_sp_bg_imputed_maf0.05"

#1.1 Pairwise genetic diversity (pi) 

#Given the rate of LD decay within populations (R2<0.2 within 1.2-2.6kb) and marker density (spacing of 90-160bp between SNPs based on global marker density and size of the reference genome) we compute pi using two distinct window size : 2kb and 5kb

#for chr in scaffold_{1..14}; do
#    
#    #Generate map file 
#    bcftools query -r $chr -f '%CHROM\t%CHROM:%POS\t0\t%POS\n' "${INDIR}${VCF}.vcf.gz" > "${INDIR}${VCF}_${chr}.map"
#    
#    #Extract chromosome vcf 
#    bcftools view \
#    -r "$chr" \
#    -Oz \
#    -o "${INDIR}${VCF}_${chr}.vcf.gz" \
#    "${INDIR}${VCF}.vcf.gz"
#    
#    tabix "${INDIR}${VCF}_${chr}.vcf.gz"
#    
#    #Perform selscan in 2kb windows 
#    selscan \
#    --pi \
#    --vcf "${INDIR}${VCF}_${chr}.vcf.gz" \
#    --pi-win 2000 \
#    --out "${INDIR}${VCF}_${chr}" \
#    --map "${INDIR}${VCF}_${chr}.map" \
#    --pmap #Use physical distances as recombination rates are unknown 
#    
#    #Perform selscan in 5kb windows 
#    selscan \
#        --pi \
#        --vcf "${INDIR}${VCF}_${chr}.vcf.gz" \
#        --pi-win 5000 \
#        --out "${INDIR}${VCF}_${chr}" \
#        --map "${INDIR}${VCF}_${chr}.map" \
#        --pmap #Use physical distances as recombination rates are unknown 
#        
#    # Add chromosome name to output
#    awk -v chr="$chr" 'BEGIN{OFS="\t"} {$1=chr; print}' \
#        "${INDIR}${VCF}_${chr}.pi.2000bp.out" \
#        > "${INDIR}${VCF}_${chr}.pi.2000bp.out.with_chr"
#        
#    awk -v chr="$chr" 'BEGIN{OFS="\t"} {$1=chr; print}' \
#        "${INDIR}${VCF}_${chr}.pi.5000bp.out" \
#        > "${INDIR}${VCF}_${chr}.pi.5000bp.out.with_chr"
#
#done

##Aggregate result files 
#cat ${INDIR}${VCF}_scaffold_*.pi.2000bp.out.with_chr > "${OUTDIR}${VCF}_all_chr.pi.2000bp.out"
#
#cat ${INDIR}${VCF}_scaffold_*.pi.5000bp.out.with_chr > "${OUTDIR}${VCF}_all_chr.pi.5000bp.out"

    
#1.2 Number of segregating sites by lengtht (nSL)
#This statistic is computed for each individual SNP so there is no need to specify a window size
#When aggregating SNP scores, using the median (rather than max) nSL value in the window is more appropriate Horscroft et al., 2019

#1.2.1 Without subsampling each population 
#for chr in scaffold_{1..14}; do
#
#    selscan \
#    --nsl \
#    --vcf "${INDIR}${VCF}_${chr}.vcf.gz" \
#    --out "${INDIR}${VCF}_${chr}"
#    
#done
#
##Joint normalization of all nsl outputs
# norm --nsl \
#     --files ${INDIR}${VCF}_scaffold*.nsl.out
#     
## Add chromosome name to normalized output
#for file in ${INDIR}${VCF}_scaffold_*.nsl.out.100bins.norm; do
#
#    chr=$(basename "$file" | sed "s/^${VCF}_//" | sed 's/\.nsl.*//')
#
#    awk -v chr="$chr" 'BEGIN{OFS="\t"} NR > 1 {$1=chr; print}' \
#        "$file" \
#        > "${file}.with_chr"
#
#done
#
##Aggregate result files 
#cat ${INDIR}${VCF}_scaffold_*.nsl.out.100bins.norm.with_chr > "${OUTDIR}${VCF}_all_chr.nsl.out.100bins.norm"

     
#1.2.2 With subsampling of each population (n=70)

#shuf -n 70 <(bcftools query -l "${INDIR}${VCF}.vcf.gz") > "${INDIR}${VCF}_random70.txt"
#
#bcftools view -S "${INDIR}${VCF}_random70.txt" -Oz -o "${INDIR}${VCF}_subsampled70.vcf.gz" "${INDIR}${VCF}.vcf.gz"
#tabix -p vcf "${INDIR}${VCF}_subsampled70.vcf.gz"
#
#for chr in scaffold_{1..14}; do
#
#    #Extract chromosome vcf 
#    bcftools view \
#    -r "$chr" \
#    -Oz \
#    -o "${INDIR}${VCF}_subsampled70_${chr}.vcf.gz" \
#    "${INDIR}${VCF}_subsampled70.vcf.gz"
#    
#    tabix "${INDIR}${VCF}_subsampled70_${chr}.vcf.gz"
#    
#    selscan \
#    --nsl \
#    --vcf "${INDIR}${VCF}_subsampled70_${chr}.vcf.gz" \
#    --out "${INDIR}${VCF}_subsampled70_${chr}"
#    
#    norm --nsl \
#     --files "${INDIR}${VCF}_subsampled70_${chr}.nsl.out"
#done
#
#cat ${INDIR}${VCF}_subsampled70_scaffold_?.nsl.out.100bins.norm > "${OUTDIR}${VCF}_all_chr.nsl.out.100bins.norm"
     
#1.2.3 Haplotype homozygosity (H12) and H2/H1 ratio

#This is computed from the GARUD scripts accessible at https://github.com/ngarud/SelectionHapStats/ and implemented in lassip program v1.2.1 
#accessed at https://github.com/szpiech/lassip

#THis is ran on each chromosome separately

#Try without the MAF threshold 
VCF="${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_sp_bg_imputed_nomaf"

tabix "${INDIR}${VCF}.vcf.gz"

SAMPLES_N=$(bcftools query -l "${INDIR}${VCF}.vcf.gz" | wc -l)

SNP_SIZE=400
STEP=100

#Create a pop txt file 
bcftools query -l "${INDIR}${VCF}.vcf.gz" | \
awk -v G="Group${G}" '{print $0 "\t" G}' \
> "${INDIR}${VCF}_Group${G}_pop.txt"

for chr in scaffold_{1..14}; do
    
    #1.2.3.1 Separate each chromosome 
    bcftools view -r "$chr" \
    "${INDIR}${VCF}.vcf.gz" \
    -Ov -o "${INDIR}${VCF}_${chr}.vcf"
    
    #Compute haplotype statistics
   
    /home/hdenis/Programs/lassip/bin/linux/lassip-v1.2.1 --vcf "${INDIR}${VCF}_${chr}.vcf" --avg-spec --hapstats --salti --winsize $SNP_SIZE --winstep $STEP --out "${INDIR}${VCF}_${chr}_salti" --pop "${INDIR}${VCF}_Group${G}_pop.txt"
        

done

#1.2.3.6 Concatenate results across chromosomes 
first=true

for file in ${INDIR}${VCF}_scaffold*_salti.Group${G}.lassip.hap.stats.gz; do
    if $first; then
        zcat "$file" > "${OUTDIR}${VCF}_all_chr_${SNP_SIZE}SNP_hap_stats_tagged.txt"
        first=false
    else
        zcat "$file" | tail -n +2 >> "${OUTDIR}${VCF}_all_chr_${SNP_SIZE}SNP_hap_stats_tagged.txt"
    fi
done

#Remove intermediary files 
rm ${INDIR}${VCF}_scaffold*_salti.Group${G}.lassip.hap.stats.gz


#
###OLD VERSION
#
#for chr in scaffold_{1..14}; do
#    
#    #1.2.3.1 Convert vcf.gz file to haplotype table 
#    bcftools query -r $chr \
#        -f '%POS\t%REF\t%ALT[\t%GT]\n' "${INDIR}${VCF}.vcf.gz" > "${INDIR}${VCF}_${chr}_raw_genotypes.txt"
#        
#    /home/hdenis/Programs/lassip/bin/linux/lassip-v1.2.1 --vcf chr9.vcf --avg-spec --hapstats --salti --winsize $SIZE --winstep $STEP --out chr9_salti --pop chr9_onepop.txt
#    
#    #1.2.3.2 Convert haplotype table to haplotype matrix
#    python /home/hdenis/Github/Aspat_Assoc_studies/scripts/Genome_scans/vcf_to_haplotypes.py "${INDIR}${VCF}_${chr}_raw_genotypes.txt" "${INDIR}${VCF}_${chr}_haplotypes.txt" $SAMPLES_N
#
#    #1.2.3.3 Compute haplotype 1 and 2 frequency (H1, H2, H12)
#    #Using a window size (number of SNPs) of 30 and 50 SNPs (approximately 3-8kb)
#    #This script utilizes python2
#    module load conda
#    conda activate h12_env
#    
#    python2 /home/hdenis/Github/Aspat_Assoc_studies/scripts/Genome_scans/H12_H2H1.py "${INDIR}${VCF}_${chr}_haplotypes.txt" $SAMPLES_N  \
#        -w $SIZE \
#        -j 10 \
#        -o "${INDIR}${VCF}_${chr}_H12.txt"
#    
#    #1.2.3.4 Detect H12 peaks 
#    python2 /home/hdenis/Github/Aspat_Assoc_studies/scripts/Genome_scans/H12peakFinder.py "${INDIR}${VCF}_${chr}_H12.txt" \
#        -o "${INDIR}${VCF}_${chr}_H12_peaks.txt" \
#        -t 0.1
#    
#    #1.2.3.5 Add chromosome information
#    awk -v chr=$chr 'BEGIN{OFS="\t"} {print chr, $0}' \
#        "${INDIR}${VCF}_${chr}_H12_peaks.txt" > "${INDIR}${VCF}_${chr}_H12_peaks_tagged.txt"
#        
#    awk -v chr=$chr 'BEGIN{OFS="\t"} {print chr, $0}' \
#        "${INDIR}${VCF}_${chr}_H12.txt" > "${INDIR}${VCF}_${chr}_H12_tagged.txt"
#
#done
#
##1.2.3.6 Concatenate results across chromosomes 
#cat ${INDIR}${VCF}_scaffold_*_H12_peaks_tagged.txt > "${OUTDIR}${VCF}_all_chr_H12_${SIZE}_peaks_tagged.txt"
#
#cat ${INDIR}${VCF}_scaffold_*_H12_tagged.txt > "${OUTDIR}${VCF}_all_chr_H12_${SIZE}_tagged.txt"
#
##Remove intermediary files 
#rm ${INDIR}${VCF}_scaffold_?_raw_genotypes.txt
#rm ${INDIR}${VCF}_scaffold_?_haplotypes.txt
#rm ${INDIR}${VCF}_scaffold_?_H12_peaks.txt
#rm ${INDIR}${VCF}_scaffold_?_H12_peaks_tagged.txt