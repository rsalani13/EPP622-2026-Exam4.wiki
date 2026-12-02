> Within your list of top DEGs, what is the log 2 fold expression between normal and cold stress for COR and CBF? (See figure 9 in the paper) Are the COR and CBF up or down regulated in the cold stressed samples?

gene| log2FoldChange | category
-- | -- | -- 
AT4G25470 | 9.487002693 | CBF2
AT1G11210 | 7.407336229 | DUF761
AT1G76650 | 6.795398676 | CML38 (CBF regulator)
AT5G37260 | 6.015618586 | RVE2
AT1G22570 | 5.698948215 | superfamily facilitator protein

CBF genes are upregulated in the cold stressed samples. COR genes are both up- and down- regulated, but the majority of COR genes are upregulated. 179 of the top 200 DEG genes have positive log2 fold change and are upregulated.

> Walk through your mapping qc and featureCounts output. What fraction of reads mapped uniquely? Is anything in those numbers a red flag, and how would you know? What percent of reads are unmapped, multimapping and no feature? What do each of these categories mean? Is anything in those numbers a red flag, and how would you know?

Sample ID | Uniquely Mapped in STAR (%) | Assigned in counts (%) | Unassigned Multi-mapped (%) | Unassigned No features
-- | -- | -- | -- | -- 
Col_0h_rep1 | 97.38 | 96.4 | 2.7 | 0.6
Col_0h_rep2 | 97.33 | 96.5 | 2.7 | 0.6
Col_0h_rep3 | 97.30 | 96.4 | 2.8 | 0.5
Col_3h_rep1 | 97.35 | 96.4 | 2.7 | 0.7
Col_3h_rep2 | 97.51 | 96.5 | 2.5 | 0.7
Col_3h_rep3 | 97.29 | 96.2 | 2.8 | 0.7

I do not see any red flags in these numbers. The mapping and assignment rates seem to be good, indicating that the reference genome is appropriate for annotating this data. A red flag in this data would be if the percentages were too low or if they were perfect 100%. 

The unmapped, multimapped, and no feature rates also seem appropriate for this data. A red flag in these number would be if there were extreme difference between replications or treatments. 

Unmapped reads are reads that could not be aligned to the reference genome. Multi-mapped reads are reads that align to multiple places in the reference genome. No feature reads are successfully mapped but they do not overlap with an annotated trait on the reference genomes (between genes, introns, etc)



> Look at your PCA or sample-distance plot. Do the samples group by treatment? If a replicate misbehaves in an RNASeq analysis, what would you do about it in a real project and what are the consequences of dropping it?

The samples group very clearly by treatment, with 96% of variation caused by the treatment being accounted for by PC 1. 

If a replicate misbehaves, it can be identified based on whether or not it clusters with the other replicates in the PCA plot. The sample should be checked at all the quality control points in the pipeline; if it is a technical issue, this can likely be seen as a red-flag in multiqc reports. Dropping it can lead to false negatives or false positives, lower statistical power, and it can introduce biases in the data. If dropping seems necessary, the data should be analyzed with and without the replicate in order to determine the effects of dropping it. 

<img width="844" height="326" alt="image" src="https://github.com/user-attachments/assets/e0d94a51-ce4a-470e-912f-ba323b7e2625" />


> Counting reads per gene requires an annotation. Name one specific way your annotation choice (its completeness, how it handles isoforms, how reads on feature boundaries are assigned) could change which genes come out significant.

Choosing to analyze your gene counts using the completeness of the annotation makes your significant genes depend on whether or not the gene is present. In a very complete annotation, you have a higher chance of identifying the gene of interest. In a less complete annotation, the main gene(s) may be missed due to them not being present in the reference. 
