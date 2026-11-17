Activate conda environment
```
conda activate rnaseq
```

Make directories
```
mkdir exam4
cd exam4
mkdir analyses

```

copy data directory into exam4 directory
```
cp -r /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/ .
```
> this also copied over subdirectory "final_project", which I don't have access to the materials in. I removed this empty directory using `rmdir final_project`