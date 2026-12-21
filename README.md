# reanalyzerGSE

reanalyzerGSE is a pipeline to assist with and streamline transcriptomic analyses of various datasets (i.e. microarrays, RNA-seq, scRNA-seq) by automatically reanalyzing raw data submitted to public databases like [GEO](https://www.ncbi.nlm.nih.gov/geo/), [ENA](https://www.ebi.ac.uk/ena/browser/home) or [SRA](https://www.ncbi.nlm.nih.gov/sra). Local data can also be provided by the user. The pipeline is based on several steps implementing standard tools and novel scripts. (i.e. data download, quality control, alignment to reference genome, quantification, differential gene expression analyses, functional enrichment analyses...)

## Installation

reanalyzerGSE is distributed as an Apptainer/Singularity container (~2 GB), which is the recommended and supported way to install it. You can either:

1. Use the .def file to create the .sif image by executing:

   ```
   git clone https://github.com/BioinfoIPBLN/reanalyzerGSE
   # May need to set or clean APPTAINER_TMPDIR or APPTAINER_CACHEDIR
   apptainer build reanalyzerGSE.sif reanalyzerGSE/external_software/installation/reanalyzerGSE.def | tee -a reanalyzerGSE.sif.build.log
   ```

   The image packs the latest commit of the main branch. To pack a release instead, which is what a publication should cite, pass its tag (or a full commit hash): `apptainer build --build-arg REANALYZERGSE_REF=v4.3.6 reanalyzerGSE.sif ...`. The commit used is written into the image, and every run records it in `provenance/` (see Output).
   The organism annotation packages packed in the image are set with `--build-arg ORGDBS=...` (comma-separated Bioconductor `org.*.db` names; the default packs all 18 organisms that the pipeline supports). Any of the 18 organisms listed under `-O` in the help gets the built-in functional enrichment once its package is in the image or in a bound R library.

2. Download the ready-to-use .sif image, attached to the [releases](https://github.com/BioinfoIPBLN/reanalyzerGSE/releases):

   ```
   wget -q https://github.com/BioinfoIPBLN/reanalyzerGSE/releases/latest/download/reanalyzerGSE.sif -O reanalyzerGSE.sif
   ```

   This is the image of the latest release, built from its tag. A release that carries an image has it at `https://github.com/BioinfoIPBLN/reanalyzerGSE/releases/download/<tag>/reanalyzerGSE.sif`.

Alternatively, and much less recommended, you can manually install the required software.
If you want to manually install the software, check out the list of required tools in the .def file (Apptainer/Singularity) within the folder 'external_software/installation'. Please be aware that many scripts (bash, perl...) within the 'scripts' folder are also used, so you may need to manually change the interpreter in the corresponding statements (first line #!) to ensure that everything works in your system, and to make them executable ('chmod' command).

## Quick start / Minimal examples

Please go to test_data/README and follow instructions.

## reanalyzerGSE arguments

Please be aware that inline parameters can be provided (see 'reanalyzerGSE.sh -h' or the [options script](https://github.com/BioinfoIPBLN/reanalyzerGSE/blob/main/scripts/parse_options.sh)) or a yaml file with all arguments can be provided via '-options' (see [template](https://github.com/BioinfoIPBLN/reanalyzerGSE/blob/main/scripts/config_template.yaml))

```
# Recommended execution:
reanalyzerGSE.sh -options config.yaml | tee -a output.log
```

See also a [quick example](https://github.com/BioinfoIPBLN/reanalyzerGSE/tree/main/test_data)

Parameters are not positional. If you did not provide a required parameter, the pipeline may exit or use default values if possible. For example, if not provided, strandedness will be predicted using Salmon and transcript sequences would be required. Other input such as reference genome and annotation are always required for the alignment and quantifying steps.

Several different pipeline modes can be activated but others are automatic. For example, depending on whether a folder containing raw sequences (.fastq.gz) or a GEO entry (GSEXXXXX) are provided as input, GEO reanalysis or local analysis modes will be triggered.

It is advisable to fine tune parameters such as the maximum RAM available, number of cores to be used in steps allowing multithreading, or number of samples to be processed simultaneously when possible (mostly leveraging GNU's parallel).

On clusters where the home folder is on NFS and file locking hangs on some nodes, which shows as tools waiting forever on lock files under `~/.cache`, use `-nfsL yes` (`nfs_lock_workaround: "yes"`). The caches of R and the other tools then go to a node-local folder under `/tmp`, deleted at the end of the run, and pathway drawings in the functional enrichment that exceed their time limit are killed instead of left waiting.

### Aligning different samples to different reference genomes

By default, all samples are aligned to the single genome in `-r`, and a comma-separated list in `-a` produces one independent quantification per annotation. If instead you need different subsets of samples aligned to _different_ genomes, use `-rG` with semicolon-separated `label:regex:fasta` triplets:

```
-r /ref/genomeA.fa -a /ref/annotation.gtf \
-rG "hostA:^(A|B|C)_:/ref/genomeA.fa;hostB:^(D|E|F)_:/ref/genomeB.fa"
```

The regex is matched against sample names (the file name without the `_1`/`_2.fastq.gz` suffix), and every sample must match exactly one group. Each group is aligned and counted separately, and the per-sample count tables are then merged into a single matrix, so differential expression, functional enrichment and the final report all run once over the whole cohort as usual.

This is only valid because every group is quantified with the **same annotation**, i.e. all samples end up in one shared feature space. The typical use cases are variant-personalized genomes (built by substituting SNPs, so coordinates are preserved) and a common assembly plus sample-specific extra contigs (transgenes, plasmids, viral constructs). The pipeline verifies before aligning that the annotation is coordinate-valid on every genome, and refuses to merge if the resulting count tables do not share the same features. Assemblies with shifted coordinates (indels, different builds) are therefore rejected.

Two caveats. Genome groups require a single annotation and are incompatible with `-ri` and with the kallisto aligner. And if the genome group turns out to be perfectly confounded with the experimental design (no condition present in more than one group), the pipeline warns: in that situation the merged differential expression cannot separate the biological effect from the reference/mapping effect, and only within-group comparisons are interpretable.

### Human orthologs, regulatory context from ENCODE, and transcription factor activity

These optional steps run after the DEG tables are annotated, and are off by default.

`-faa`/`proteome_faa` takes the protein FASTA of the analysed organism. `-od`/`ortho_detection` then detects the **human orthologs** of those proteins, taking one of the values of the `ortho_detection` parameter of `orthologr::orthologs()`: `DIAMOND_RBH`, `DIAMOND_BH`, `RBH` or `BH` (`no` by default). The DIAMOND methods are the practical choice on a whole proteome; `RBH`/`BH` are the same logic on BLAST+ and are much slower. The human reference proteome is downloaded once from UniProt unless `-odH`/`ortho_human_proteome` points at one. This step is skipped when the organism already is _Homo sapiens_.

`-enc`/`encode_regulatory` then looks the DEGs of each comparison up in [ENCODE](https://www.encodeproject.org): the ENCODE-rE2G element-gene links give each gene its candidate **regulatory regions** (promoter/enhancer class, distance to TSS, score), ENCODE TF ChIP-seq gives the **transcription factors** with a peak in those regions, and further assays over the same regions (DNase-seq, ATAC-seq, histone ChIP-seq) are recorded alongside. When the organism is not human the DEGs are translated through the orthologs above first, so `-enc` needs `-od` in that case. Each TF is finally checked against the differential expression table of the same comparison, so a TF whose own encoding gene (or its ortholog) is itself a DEG is flagged in the `TF_is_DEG` column.

```
-faa /ref/proteins.faa -od DIAMOND_RBH -enc yes \
-enca "--genes-per-sense 25 --biosample liver"
```

Pick a biosample close to your tissue: `encode_regulatory.py --list-biosamples` prints the ENCODE rE2G biosamples available. One HTTP round trip per genomic region dominates the runtime, so the number of regions is capped (`--max-regions`) and every region is cached, meaning a re-run only fetches what is new. Results land in `<results>/orthologs_human/` and `<results>/DGE/encode/`, and get their own section in the final report.

`-tfa`/`tf_activity` (`yes`; `no` by default) infers the **activity of the transcription factors** in each comparison: decoupleR's univariate linear model scores each TF of [CollecTRI](https://github.com/saezlab/CollecTRI) (signed TF-target interactions from OmniPath) from the expression changes of its targets, so a TF can come out more active in one condition even when its own expression does not change. Human, mouse and rat use their own regulons; other organisms are scored with the human regulons through the orthologs of `-od`. The network is downloaded once into `reads_study_info/collectri_cache/`; the results are in `DGE/tf_activity/` and in a section of the report.

### Studies in ENA/SRA but not in GEO

`-i`/`input` also takes ENA/SRA accessions (BioProject `PRJNA…`/`PRJEB…`, study `SRP…`, sample `SAMN…`/`SRS…`, experiment `SRX…` or run `SRR…`, several separated by comma). The runs, samples, library layout, organism and study title are read from the ENA portal, non-RNA runs of a BioProject are left out, the runs of one sample are merged into one FASTQ per mate, and the samples are named after their titles (`reads_study_info/ena_samples.tsv` keeps the mapping). The design is given as for local reads with `-D`/`design_custom_local`: one condition per sample in the printed order, `auto` (replicate numbers dropped from the titles) or `llm`. `-O`/`organism` overrides the organism reported by ENA.

```
dry_run: "yes"        # prints the samples ENA would return, so the design can be written before the real run
```

### Checking a configuration before running

`-dry`/`dry_run: yes` validates the whole configuration and exits without creating the output folder: input files or accessions, design, reference files and the featureCounts fields in the annotation, databases, tools in `PATH`, R packages, and a summary of what the run would do.

### Small RNA-seq (miRNA) studies

`-sR`/`small_rna: yes` switches to the small RNA recipe of [miARma-seq](https://github.com/eandresleon/miARma-seq): fastp trims the adapter (detected, plus the known kit adapters in `assets/small_rna_adapters.fa`, or the one given with `small_rna_adapter`) and keeps reads of `small_rna_length` (15-35 nt by default), bowtie1 aligns them (`-k 1 --best`), and featureCounts counts the `miRNA` features of the miRBase GFF3 of the organism, which is the annotation to give in `-a` (`https://www.mirbase.org/download/<species>.gff3`). Differential expression, QC and the report are then the same as for mRNA. The functional enrichment works on the validated (or predicted) [multiMiR](https://bioconductor.org/packages/multiMiR/) targets of the DE miRNAs, with the targets of every tested miRNA as background (human, mouse and rat), and the DE miRNAs behind each term are listed in the tables. With `mirna_novel: yes` and the miRBase `mature.fa`/`hairpin.fa`, miRDeep2 predicts novel miRNAs into `miARma_out0/miRDeep2_results` (reported, not counted). Decontamination, rRNA QC, host removal, splicing and Qualimap are skipped in this mode.

```
small_rna: "yes"
annotation: "/ref/hsa.gff3"            # miRBase GFF3
reference_genome: "/ref/GRCh38.fa"
strand: "yes"
```

### Differential expression

`-Des`/`differential_expr_software` chooses the engine: `edgeR` (default, quasi-likelihood F-test), `DESeq2` (Wald test), `limma` (voom with robust empirical Bayes) or `wilcoxon` (rank-sum test on TMM-normalised CPM, meant for population-scale cohorts of roughly 8 or more samples per condition, where the negative-binomial models can report too many false positives). All of them see the same filtered counts, design and comparisons and write the same tables, so everything downstream is unchanged. `-eT exact` brings back edgeR's exactTest, which was used without covariables up to v4.1.0. To reproduce results from before April 2024 (up to v2.5.5), add `-eDp classic`/`edger_dispersion: "classic"`: the exactTest then uses edgeR's classic common and tagwise dispersions (`estimateCommonDisp`, `estimateTagwiseDisp`) instead of `estimateDisp`.

Genes are filtered with edgeR's `filterByExpr` by default (`-f`), which adapts the threshold to the library sizes and to the smallest group. `-lfc`/`lfc_threshold` tests against a minimum fold change (edgeR glmTreat, DESeq2 `lfcThreshold`, limma treat), which is the valid way to require one, and `-lfS yes` adds DESeq2's shrunk fold changes as an extra column. `-C`/`covariables` takes several covariables separated by `;` (e.g. `"1,1,2,2;F,M,F,M"` with `-Cf "num;fact"`); without `-C`, a batch vector given with `-b yes` is used as the covariable unless it is confounded with the condition. `DGE/de_methods.txt` and the report state the test, filter and samples of every comparison.

With a GEO series, every grouping of the samples found in the GEO metadata becomes a design (`reads_study_info/design_possible_full_N`, listed with their groups in `possible_designs_all.txt`), and each one is analysed. `-d`/`design_custom` keeps only some of them by number (e.g. `"3"` or `"1,3"`, which also applies when resuming at step4), or replaces them with your own conditions, one per sample in the order of `reads_study_info/sample_names.txt` and `/` between designs; `yes` asks for them interactively after the download. A design left with a single group once `-pR`/`pattern_to_remove` has removed samples is skipped, and so is a `-Dec`/`differential_expr_comparisons` entry whose two conditions are not both in a design. The differential expression stops only when no design can be analysed. One comparison of a 2x2 genotype x treatment series, run on its own:

```
design_custom: "3"
pattern_to_remove: "GSM0000005|GSM0000006|GSM0000007"
differential_expr_comparisons: "ko_nmvswt_nm"
```

Every pair of conditions of each design is compared by default. `-Dfm`/`design_formula` adds a custom model on top of them: an R formula on the designs (`D1`, `D2`, … in the order given) and the covariables (`Cov1`, …), tested through named contrasts in `-Dcon`/`design_contrasts` (limma `makeContrasts` syntax on the coefficient names, which the log prints at the start of the differential expression). This is how a 2x2 genotype x treatment study gets its interaction term or a within-level comparison, with edgeR, DESeq2 or limma; each contrast becomes one more `DGE_analysis_compN` table with the usual enrichment and report sections, and `DGE/custom_model.txt` records the model.

```
design_custom_local: "WT,WT,WT,WT,KO,KO,KO,KO/ctrl,ctrl,MCAO,MCAO,ctrl,ctrl,MCAO,MCAO"
design_formula: "~ 0 + D1:D2"
design_contrasts: "KO_vs_WT_in_MCAO=D1KO.D2MCAO-D1WT.D2MCAO;interaction=(D1KO.D2MCAO-D1KO.D2ctrl)-(D1WT.D2MCAO-D1WT.D2ctrl)"
```

The clusterProfiler GSEA of GO, KEGG and Reactome runs on every gene tested, ranked by log2FC, in every run (`clusterProfiler_gsea`, 'yes' by default), so it does not depend on the number of DEGs; `clusterProfiler_full` keeps the slower WikiPathways, KEGG module and disease analyses. The plot previews of the functional enrichment report are PNG files in `DGE/functional_enrichment_report_files/` next to the HTML (`report_images: folder`), which keeps the report light; `embedded` writes one self-contained file instead. Without DEGs, `expression_level_enrichment` (`-Ele`; `yes`, or `auto` to run only when no comparison has DEGs at FDR < 0.05) splits the genes that passed the expression filter into fifths by their mean log2(TPM + 1) in each condition and tests the Very_High, High, Low and Very_Low fifths, and the genes of each fifth that are at least two fifths away in every other condition, for GO, KEGG and Reactome over-representation against the filtered genes. The results are descriptive, since the sets come from no test between conditions; they are in `expression_level_enrichment/` of the results and in a section of the report.

### Alignment of intronless genomes and BAM filters

With `spliced_alignment: auto` (default), hisat2 and STAR stop looking for introns when fewer than 1% of the annotated transcripts have more than one exon (bacteria, trypanosomatids), since spurious introns there join reads or mates of neighbouring genes and paralogs. In paired-end runs the BAM filters (`-mQ`, `-Fex`, `-Freq`, `-Fcust`) keep a fragment only when both mates pass (`bam_filter_pairs`), so no orphan mate is left flagged as properly paired. With hisat2, keep `--no-softclip` next to `--very-sensitive` (as in the template): that preset otherwise accepts alignments anchored on 10-25 bp, which lets reads of other organisms align by chance.

### Sample outliers and leave-out runs

Every run checks each sample against the other samples of its condition: the median Pearson correlation of the log2-CPM as a robust z-score (flagged 'outlier' at z <= -3, 'check' at z <= -2), and the number of genes at least 2x or 4x above the highest, or below the lowest, of the other replicates. The table is in the report and in `QC_and_others/sample_outliers/`. No sample is removed automatically; `-pR`/`pattern_to_remove` does that.

To see how much a sample drives the results before removing it, `-los`/`leave_out_samples` repeats the differential expression without each non-empty combination of the samples given (2^n - 1 runs, at most 63, so up to 6 samples), with the same engine, filter, covariates and comparisons. `auto` takes the samples flagged by the check above. The main run is never changed. For each run and comparison, `DGE/leave_out/` holds the DEGs up/down, the DEGs lost and gained against the main run with their gene tables, the logFC correlation with it, and the DEGs that stay significant in every run; the report gets a section with the same tables.

```
leave_out_samples: "auto"                    # or e.g. "S1_Rep1,S2_Rep3", or GSM IDs for GEO datasets like "GSM6285638"
```

### Meta-analysis of several runs

Every DE table has a `lfcSE` column with the standard error of the log2 fold change, so the same comparison analysed in several studies, one run each, can be pooled afterwards with `R_meta_analysis.R`. It checks that the studies agree in direction (pairwise correlation of the log2FC; a negative one flags a reversed contrast), then pools every gene with a random-effects model (metafor; tau², I², 95% prediction interval), a fixed-effect model and a Stouffer combination, and with three or more studies repeats the model without each study to mark the genes that do not depend on any one of them. The design follows [metaXpress](https://github.com/hossainlab/metaXpress).

```
apptainer exec -B /data reanalyzerGSE.sif R_meta_analysis.R studies.tsv meta_out 8
```

`studies.tsv` lists one study per row (`study`, `path` to a run's results folder or DE table, `comparison` as a number or `KO vs WT`); see the [wiki](https://github.com/BioinfoIPBLN/reanalyzerGSE/wiki/Meta-Analysis) for the columns, options and output.

An updated version of [miARma-seq](https://github.com/eandresleon/miARma-seq) has been included in reanalyzerGSE [here](https://github.com/BioinfoIPBLN/reanalyzerGSE/tree/main/external_software/miARma-seq).

Please refer to the help ('-h') or contact us for any further clarification.

## Output

Everything is written into `OUTPUT_FOLDER/PROJECT_NAME/`. Two places cover most needs:

- **`final_report.html`**, inside the results folder below together with the `sphinx_report/` folder it links to, is the entry point to the run. It is an HTML report, with sections you can fold, linking to the sample and design summary, a sample outlier check, the per-sample alignment summary, the count matrices, the DEG tables, volcano plots and Venn diagrams, the leave-out runs when requested, the functional enrichment report (plus a lighter tables-only version, `functional_enrichment_report_minimal.html`, for runs with many comparisons), the QC PDFs and the MultiQC/Qualimap reports, the pipeline timing and Gantt chart, and the objects for interactive exploration. It uses relative links, so keep it next to `sphinx_report/` (move or archive the whole results folder if you need to share it).
- **`final_results_reanalysis0_<OUTPUT_FOLDER_NAME>/`** is the results folder itself, holding the final report, the count matrices plus `QC_and_others/` (QC PDF, a `README_QC_*.txt` describing each block of it, the tables behind every figure in `tables/` (and `tables_adjusted/` for the batch-adjusted QC PDF), and `sample_outliers/`: per-sample correlation z-scores and the genes 2x/4x above or below the other replicates of the condition) and `DGE/` (differential expression, functional enrichment and network analyses, and `leave_out/` when `leave_out_samples` is set).

- **`provenance/`** records how the results were produced: the options of every invocation as a YAML file that `-options` accepts back, the pipeline version, commit and container, tool and package versions, and the checksums of the reference files. It is summarised in the Provenance section of the report.

Microarray and single-cell studies follow a shorter route that stops after a template script, so they produce a smaller `final_results_reanalysis/` and no `final_report.html`.

Please refer to the [wiki](https://github.com/BioinfoIPBLN/reanalyzerGSE/wiki/Output-Structure) for the full directory structure, file by file, and for the output of a test run.

## AI-assisted development

AI coding agents were used to assist with code refinement, comments, and documentation. The design and implementation of the software remain the responsibility of the authors, and all AI-assisted changes were reviewed and tested by the authors.

## Citation

Please cite this reference when using reanalyzerGSE for your publications:

> Ruiz, J. L., Terrón-Camero, L. C., Castillo-González, J., Fernández-Rengel, I., Delgado, M., Gonzalez-Rey, E., & Andrés-León, E. (2023). reanalyzerGSE: tackling the everlasting lack of reproducibility and reanalyses in transcriptomics. bioRxiv, 2023-07. https://doi.org/10.1101/2023.07.12.548663

```
@article{ruiz2023reanalyzergse,
  title={reanalyzerGSE: tackling the everlasting lack of reproducibility and reanalyses in transcriptomics},
  author={Ruiz, Jose L and Terr{\'o}n-Camero, Laura Carmen and Castillo-Gonz{\'a}lez, Julia and Fern{\'a}ndez-Rengel, Iv{\'a}n and Delgado, Mario and Gonzalez-Rey, Elena and Andr{\'e}s-Le{\'o}n, Eduardo},
  journal={bioRxiv},
  pages={2023--07},
  year={2023},
  publisher={Cold Spring Harbor Laboratory}
}

```

Please cite as well the tools used by the pipeline that have been relevant to your analyses.

## Support

Please report any [issue](https://github.com/BioinfoIPBLN/reanalyzerGSE/issues) or [contact us](mailto:bioinformatica@ipb.csic.es?subject=[GitHub]%20Source%20reanalyzerGSE%20Support) to request support or any further clarification.
