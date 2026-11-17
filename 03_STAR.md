Make a STAR directory
```
mkdir STAR
cd STAR
```

make index for reference genome
`nano index.sh`
```
SCRIPT
```
`sbatch index.sh`



Map reads using star
`nano star.sh`
```
SCRIPT
```
`sbatch star.sh`


run multiqc
`multiqc .`