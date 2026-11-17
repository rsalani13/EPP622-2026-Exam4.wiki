__Move to analyses directory__
```
cd analyses
```
__Make directory for fastqc and move to that working directory__
```
mkdir fastqc
cd fastqc
```

__Make a script for fastqc__

`nano fastqc.sh`

```
#!/bin/bash
#SBATCH --job-name fastqc
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=rsalani@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# make output dir if it doesn't already exist
mkdir -p fastqc_output

# run fastqc on all files
fastqc --outdir ./fastqc_output -t 4 /lustre/isaac24/proj/UTK0505/module4_r$

# summarize with multiqc
multiqc ./fastqc_output
```

__Run the script__
`sbatch fastqc.sh`

> Note: I copied files to my exam4 directory for ease of access, but this script links directly to the original files. Either work, but I kept this path to reduce room for error.


__Path to multiqc report: __

`/lustre/isaac24/proj/UTK0505/rsalani/exam4/analyses/fastqc/multiqc_report.html`