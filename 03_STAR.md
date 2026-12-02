__Make a STAR directory__
```
mkdir STAR
cd STAR
```

__Make index for reference genome__

`nano index.sh`
```
#!/bin/bash
#SBATCH --job-name star_index
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=rsalani@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

mkdir -p Star_index

STAR \
--runMode genomeGenerate \
--genomeDir ./Star_index \
--genomeFastaFiles /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/re$
--runThreadN 8 \
--genomeSAindexNbases 12 \
--sjdbGTFfile /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/referen$
--sjdbGTFtagExonParentTranscript Parent \
--sjdbOverhang 149
```

`sbatch index.sh`



__Map reads using STAR__

`nano star.sh`
```
#!/bin/bash
#SBATCH --job-name star
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=rsalani@vols.utk.edu
#SBATCH --mem=64G

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# Run star on each of the sequence sets
for R1 in /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/*1.fast$
do

 # Get R2 name by switching the _1 with _2, retaining the full path
    R2="${R1/_1.fastq/_2.fastq}"

    # Build a short sample name.
    # Step 1: ${VAR##*/} removes everything up to and including the last "/$
    # Step 2: ${VAR%pattern} removes "pattern" from the END, leaving just t$
    SAMPLE="${R1##*/}"
    SAMPLE="${SAMPLE%_1.fastq.gz}"

    echo "$R1 $R2 $SAMPLE"

    STAR \
     --quantMode GeneCounts \
     --genomeDir ./Star_index \
     --readFilesIn $R1 $R2 \
     --readFilesCommand zcat \
     --outFileNamePrefix ${SAMPLE}. \
     --outSAMtype BAM SortedByCoordinate \
     --runThreadN 8 \
     --outTmpDir ./tmp_${SAMPLE}

done
```

`sbatch star.sh`


__Run multiqc__

`multiqc .`

renaming this so i can re-run multiqc after running samtools
` mv multiqc_report.html STAR_initial_multiqc_report.html `

Path to multiqc report: ` /lustre/isaac24/proj/UTK0505/rsalani/exam4/analyses/STAR/STAR_initial_multiqc_report.html `

> BAM files are within STAR directory

### samtools ###
I tried to run samtools but it wasn't in this environment so I activated a past environment

` conda activate snps `

write script for running samtools
` nano samtools.sh `
```
#!/bin/bash
#SBATCH --job-name star
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=rsalani@vols.utk.edu
#SBATCH --mem=64G

for bamfile in *bam
do
	# Remove the STAR BAM filename suffix
	SAMPLE=${bamfile%.Aligned.sortedByCoord.out.bam}
	echo $SAMPLE

	samtools stats -@ 2 $bamfile > $SAMPLE.stats.txt
	samtools flagstat -@ 2 $bamfile > $SAMPLE.flagstat.txt
	samtools coverage $bamfile > $SAMPLE.coverage.txt

done
```
run script
` sbatch samtools.sh `

run multiqc
` multiqc . `

Path to samtools multiqc: ` /lustre/isaac24/proj/UTK0505/rsalani/exam4/analyses/STAR/multiqc_report.html `



### STAR Mapping Summary ###
Sample ID | Input Reads | Uniquely Mapped Reads | Uniquely Mapped (%) | Multi-mapped Reads | Multi-mapped (%) | Unmapped: Too Short (%)
-- | -- | -- | -- | -- | -- | --
Col_0h_rep1 | 25,963,950 | 25,283,688 | 97.38 | 282,886 | 1.09 | 1.53
Col_0h_rep2 | 26,387,873 | 25,683,053 | 97.33 | 283,924 | 1.08 | 1.59
Col_0h_rep3 | 24,861,325 | 24,190,692 | 97.30 | 272,476 | 1.10 | 1.60
Col_3h_rep1 | 26,889,089 | 26,177,791 | 97.35 | 288,894 | 1.07 | 1.57
Col_3h_rep2 | 28,472,222 | 27,763,006 | 97.51 | 287,141 | 1.01 | 1.48
Col_3h_rep3 | 25,054,679 | 24,374,512 | 97.29 | 289,253 | 1.15 | 1.56

