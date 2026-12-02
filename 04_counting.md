make a directory
```
mkdir 03_featureCounts
cd 03_featureCounts
```
> i'm naming it this just for ease of scripting based on in-class labs moving forward...



Script for feature counts!

```
#!/bin/bash
#SBATCH --job-name ftrCnts
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=rsalani@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# Run star on each of the sequence sets
for BAM in /lustre/isaac24/proj/UTK0505/rsalani/exam4/analyses/STAR/*bam
do

    # Build a short sample name. ../02_star/Col_0h_rep1Aligned.sortedByCoor$
    # Step 1: ${VAR##*/} removes everything up to and including the last "/$
    # Step 2: ${VAR%pattern} removes "pattern" from the END, leaving just t$
    SAMPLE="${BAM##*/}"
    SAMPLE="${SAMPLE%Aligned.sortedByCoord.out.bam}"

    echo "$BAM $SAMPLE"

    featureCounts \
    -p \
    -s 2 \
    -T 8 \
    -t gene \
    -g ID \
    -F GTF \
    -a /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/geno$
    -o ${SAMPLE}.counts.txt \
   $BAM
done
```

mutiqc report path: ` /lustre/isaac24/proj/UTK0505/rsalani/exam4/analyses/03_featureCounts/multiqc_report.html `