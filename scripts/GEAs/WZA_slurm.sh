#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/WZA_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=pecnea-02
#SBATCH --partition=local

### JOB NAME
#SBATCH -J WZA

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=10G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/wza_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/wza_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1,3,4        	# job array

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

#PATH
GENO_DIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Postfilter_data/"

REFDIR="/home/hdenis/Github/Aspat_Assoc_studies/data/Ref_genomes/"
REF="Amil_scaffolds_final_v3"

SIZE="$1"
VCF="$2"
WZA_FILE="$3"
RDA_OUTPUT="$4"
WZA_OUTPUT="$5"
PERMUTATION="$6"
METHOD="$7"


###############################################################################################
########### 1. Create windows BED file                                       ##################
###############################################################################################

#THis needs to be run only once at the beggininig of the analysis 

## Input .dict file
#DICT_FILE="${REFDIR}${REF}.dict"
#OUTPUT_BED="${REFDIR}${REF}_windows_${SIZE}bp.bed"
#
## Extract the first 14 scaffolds and their lengths (chromosomes) 
#grep "@SQ" "$DICT_FILE" | head -n 14 | awk '{split($2,a,":"); split($3,b,":"); print a[2], b[2]}' > temp_scaffolds.txt
#
## Create/overwrite output BED file
#echo -e "#chrom\tstart\tend\twindow_name" > "$OUTPUT_BED"
#
## Loop through scaffolds and split into 10kb windows
#while read -r scaffold length; do
#    window_size=$SIZE  # 10 kb
#    num_windows=$(( (length + window_size - 1) / window_size ))  # Compute number of windows
#
#    for (( i=0; i<num_windows; i++ )); do
#        start=$(( i * window_size ))
#        end=$(( start + window_size ))
#
#        # Ensure the last window doesn't exceed scaffold length
#        if [ "$end" -gt "$length" ]; then
#            end="$length"
#        fi
#
#        # Write to BED file
#        echo -e "$scaffold\t$start\t$end\t${scaffold}_window_$((i+1))" >> "$OUTPUT_BED"
#    done
#done < temp_scaffolds.txt
#
## Cleanup temporary file
#rm temp_scaffolds.txt

###############################################################################################
########### 2. Format INPUT Files                                            ##################
###############################################################################################

#Change directories if working with permutted dataset
INDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/"
OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/WZA/"

if [ "$METHOD" == "kendall" ] && [ "$PERMUTATION" == "T" ]; then
    INDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/kendall_thau/permutations/"
    OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/WZA/kendall_thau/permutations/"
elif [ "$METHOD" == "kendall" ]; then
    INDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/kendall_thau/"
    OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/WZA/kendall_thau/"
elif [ "$METHOD" == "RDA" ] && [ "$PERMUTATION" == "T" ]; then
    INDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/permutations/"
    OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/WZA/permutations/"  
fi

echo $PERMUTATION
echo $METHOD
echo $INDIR
echo $OUTDIR

#2.1 Compute Minor allele frequencies for loci used in the GEA analyses. 
#In the WZ score, SNPs are weighted by their expect heterosygosity. This is because SNPs with highest heterosigosity contain more information about ancestry. The expected heterosigosity is computed as Het = 2p*q = 2p*(1-p) where p is the minor allele frequency
#plink --vcf "${GENO_DIR}${VCF}.vcf.gz" --allow-extra-chr --freq --out "${GENO_DIR}${VCF}" --const-fid --set-missing-var-ids @:#[Aspat]

plink --bfile "${GENO_DIR}${VCF}" --allow-extra-chr --freq --out "${GENO_DIR}${VCF}" --const-fid --set-missing-var-ids @:#[Aspat]

#2.2 Create a WZA formatted file including SNP p-values, MAF, and their corresponding window
OUTPUT_BED="${REFDIR}${REF}_windows_${SIZE}bp.bed"

### For each of the SNPs, assign its window and add it to the csv under the window_names column

#Make sure the file is correctly ordered

#Order BED file to lexicographic order to make sure it matches the SNP file order
awk '
BEGIN{
    split("1 10 11 12 13 14 2 3 4 5 6 7 8 9",a)
    for(i=1;i<=length(a);i++)
        ord["scaffold_" a[i]]=i
}
{
    print ord[$1], $0
}' OFS="\t" $OUTPUT_BED \
| sort -k1,1n -k3,3n \
| cut -f2- > $OUTPUT_BED.sorted

# Read the BED file and store window info in the array
awk '
BEGIN{OFS=","}

#Read windows BED file 
NR==FNR{

    # skip header
    if($1 ~ /^#/) next

    if(!($1 in scaf_id))
        scaf_id[$1]=++nscaf

    chr[++n]=scaf_id[$1]
    chrname[n]=$1
    start[n]=$2+0
    end[n]=$3+0
    win[n]=$4

    next
}

#Read SNP file 
{
    split($3,a,":")
    scaf=a[1]

    split(a[2],b,"\\[")
    pos=b[1]+0
    
    sid=scaf_id[scaf]

    # move window pointer forward
    while(i<n &&
         (chr[i]<sid ||
         (chr[i]==sid && pos>=end[i])))
        i++

    # match
    if(chr[i]==sid &&
       pos>=start[i] &&
       pos<end[i])
        print $1,$2,$3,win[i]
}
' "$OUTPUT_BED.sorted" "${INDIR}${RDA_OUTPUT}" > "${OUTDIR}${WZA_FILE}"

rm "$OUTPUT_BED.sorted"

#Change the header name 
sed -i '1i p.values,q.values,locus,window_name' "${OUTDIR}${WZA_FILE}"

### Append the MAF column to the file 
paste -d ',' "${OUTDIR}${WZA_FILE}" <(awk '{print $5}' "${GENO_DIR}${VCF}.frq") > "${OUTDIR}${WZA_FILE}.tmp"

mv "${OUTDIR}${WZA_FILE}.tmp" "${OUTDIR}${WZA_FILE}"

#2.3 To account for variable SNP-density, randomly downsample the top 5% windows with most SNP to the 95th percentile of global distribution
#Again this is now done directly in the WZA script 

#2.3.1 Compute number of SNPs per window
awk -F',' 'NR>1 {count[$4]++} END {for (w in count) print w, count[w]}' \
"${OUTDIR}${WZA_FILE}" > "${OUTDIR}${WZA_FILE}.window_counts.txt"

#2.3.2 Compute 95th percentile 
awk '{print $2}' "${OUTDIR}${WZA_FILE}.window_counts.txt" | sort -n | \
awk '{
  a[NR]=$1
}
END {
  q=int(NR*0.95)
  print a[q]
}' > "${OUTDIR}${WZA_FILE}.p95.txt"

p95=$(cat "${OUTDIR}${WZA_FILE}.p95.txt")

##Extract top 5% windows 
#awk -v thr="$p95" '$2 >= thr {print $1}' "${OUTDIR}${WZA_FILE}.window_counts.txt" \
#> "${OUTDIR}${WZA_FILE}.top5_windows.txt"
#
##2.3.3 Subset SNPs in top 5% windows to the 95th percentile 
#seed=12345
#
#awk -F',' -v seed="$seed" -v keep="$p95" '
#BEGIN{srand(seed)}
#
## Read top5 window names
#NR==FNR{
#    top[$1]=1
#    next
#}
#
## Save header
#FNR==1{
#    header=$0
#    keepLine[1]=header
#    next
#}
#
#{
#    w=$4
#
#    # Keep all SNPs from windows not in top 5%
#    if (!(w in top)) {
#        keepLine[FNR]=$0
#        next
#    }
#
#    # Store SNPs from dense windows
#    n[w]++
#    line[w,n[w]]=$0
#    lineno[w,n[w]]=FNR
#}
#
#END{
#
#    # Downsample top windows
#    for (w in n) {
#
#        # create index vector
#        for (i=1; i<=n[w]; i++)
#            idx[i]=i
#
#        # shuffle indices
#        for (i=n[w]; i>1; i--) {
#            j=int(rand()*i)+1
#            t=idx[i]
#            idx[i]=idx[j]
#            idx[j]=t
#        }
#
#        # number to keep
#        m=(n[w]<keep ? n[w] : keep)
#
#        # store selected SNPs using original line numbers
#        for (i=1; i<=m; i++)
#            keepLine[lineno[w,idx[i]]] = line[w,idx[i]]
#
#        delete idx
#    }
#
#    # Print in original order
#    for(i=1; i<=FNR; i++)
#        if(i in keepLine)
#            print keepLine[i]
#}
#' "${OUTDIR}${WZA_FILE}.top5_windows.txt" \
#"${OUTDIR}${WZA_FILE}" \
#> "${OUTDIR}${WZA_FILE}.downsample.tmp"
#
#mv "${OUTDIR}${WZA_FILE}.downsample.tmp" "${OUTDIR}${WZA_FILE}"

rm "${OUTDIR}${WZA_FILE}.window_counts.txt"
rm "${OUTDIR}${WZA_FILE}.p95.txt"
rm "${OUTDIR}${WZA_FILE}.top5_windows.txt"

###############################################################################################
########### 2. Apply WZA method                                              ##################
###############################################################################################
source activate WZA

python3 /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/general_WZA_script.py --sample_snps ${p95} --resamples 100 --correlations "${OUTDIR}${WZA_FILE}" --summary_stat p.values --window "window_name" --MAF MAF --output "${OUTDIR}${WZA_OUTPUT}" --sep ","


######### PREVIOUS VERSIONS 


######APPLY TO KENDALL THAU 
#3. pvalues from each loci, SNPs windows and MAF are aggregated to create the input format required to run the WZA
#We repeat the same procedure for the different environmental variables

#COR="Kendall_thau"
#ENV=(SST_AR MMM_5km DHW_avg_5km SSTmean_change)
#MAF="${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat0.2.frq"
#
#STATDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/Univariate/"
#
#
#for V in ${ENV[@]};
#  do
#  STATFILE="${STATDIR}${COR}_correlation_${V}_Group${G}_GQ${GQ}.csv"
#  OUTFILE="${STATDIR}${COR}_correlation_${V}_Group${G}_GQ${GQ}_WZA_format.csv"
#  
#  ### For each of the SNPs, assign its window and add it to the csv under the window_names column
#  
#  # Read the BED file and store window info in the array
#  awk -F'\t' 'NR==FNR {
#    win[$1][NR] = $2","$3","$4  # Store windows indexed by scaffold
#    next
#} 
#{
#    split($1, a, ":"); split(a[2], b, "["); scaffold=a[1]; pos=b[1];
#    
#    # Ensure scaffold exists in our window index
#    if (scaffold in win) {
#        for (i in win[scaffold]) {
#            split(win[scaffold][i], w, ",");
#            if (pos >= w[1] && pos < w[2]) {  # If SNP falls within the window range
#                print $0","w[3];  # Append window name
#                next;  # Stop checking further windows for this SNP (optimization)
#            }
#        }
#    }
#    print $0",NA";  # If no window found, append NA
#}' "$OUTPUT_BED" "$STATFILE" > "$OUTFILE"
#
#  #Change the header name 
#  sed -i '1s/NA/window_names/' "$OUTFILE"
#
#  ### Append the MAF column to the file 
#  paste -d ',' "$OUTFILE" <(awk '{print $5}' "$MAF") > tmp.csv
#  mv tmp.csv "$OUTFILE"
#
#done


#4. Perform the WZA analyses
#source activate base
#conda activate WZA
#
#for V in ${ENV[@]};
#  do
#  INFILE="${STATDIR}${COR}_correlation_${V}_Group${G}_GQ${GQ}_WZA_format.csv"
#  
#  #python3 /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/general_WZA_script.py --help
#  
#  python3 /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/general_WZA_script.py --correlations ${INFILE} --summary_stat pVal --window "window_names" --MAF MAF --output "${OUTDIR}${COR}_${V}_Group${G}_GQ${GQ}_WZA.csv" --sep ","
#  
#done


#6. Grep specific SNPs and genotypes in specific windows of interest
#INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Imputed_files/"
#OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/PicMin/"
#
#G=${SLURM_ARRAY_TASK_ID}
#
#
#INFILE="${INDIR}aspat_clean_all_chr_SNP_filtered_2_GQ15_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat0.2.vcf.gz"
#REGION_FILE="${OUTDIR}PicMin_results_Group134.txt"  
#OUTPUT_FILE="${OUTDIR}RDA_PicMin_windows_genotypes_subset_Group${G}.txt"
#  
##Create a regions file in bcftools/tabix format (scaffold:start-end)
#awk 'NR>1 {print $1 "\t" $9 "\t" $10}' $REGION_FILE > regions.bed
#  
#tabix $INFILE 
##Extract SNPs in the desired windows using bcftools
#bcftools query -R regions.bed -f '[%CHROM\t%POS\t%SAMPLE\t%GT\n]' $INFILE > $OUTPUT_FILE
#  
#echo "SNPs successfully filtered and saved to $OUTPUT_FILE"






  