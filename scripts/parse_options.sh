#!/bin/bash
CURRENT_DIR_SCRIPTS=$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )
export PATH=$CURRENT_DIR_SCRIPTS:$PATH; echo -e "\n\nAdding to PATH the scripts folder...$CURRENT_DIR_SCRIPTS"
REANALYZER_VERSION=$(cat "$(dirname "$CURRENT_DIR_SCRIPTS")/VERSION" 2>/dev/null || echo "unknown")

##### From the command line, get arguments by looping through an index...
_arg_pos=0
while [ $_arg_pos -lt ${#arguments[@]} ]; do
	argument=${arguments[_arg_pos]}
	index=$((_arg_pos + 1))
	_arg_next=$((_arg_pos + 2))

### Gather the parameters, default values, exit if essential not provided...
	case $argument in
		-h | -help) echo "reanalyzerGSE v${REANALYZER_VERSION} - usage: reanalyzerGSE.sh [options]
	        -h | -help # Type this to get help
	        -options | Provide a YAML configuration file containing the parameters to be used. You can adapt the file 'config_template.yaml' provided in the scripts folder. CLI arguments override values from the YAML file.)

	        #### Input/output:
	        -i | -input # GEO_ID (GSEXXXXXX, separated by comma if more than one), or folder containing raw reads (please provide full absolute path, e.g. /path/folder_name/, containing only fastq.gz files and not folders, links or any other item, and please rename samples with meaningful names if possible), or almost any accession from ENA/SRA to download .fastq from (any of the ids with the prefixes PRJEB,PRJNA,PRJDB,ERP,DRP,SRP,SAMD,SAME,SAMN,ERS,DRS,SRS,ERX,DRX,SRX,ERR,DRR,SRR, please separated by commas if more than one id as input)
	        -iG | -input_GEO_reads # If you want to combine downloading metadata from GEO with reads from GEO or any database already downloaded, maybe from a previous attempt, please provide an absolute path
	        -n | -name # Name of the project/folder to create and store results
	        -o | -output_folder # Destination folder
	        -g | -genes # Genes to highlight their expression in plots (one or several, separated by comma and no space, none by default)
	        -TMP | -TMPDIR # Directory to export the environmental variable TMPDIR (by default or if left empty an internal folder of the output directory is used, or please enter 'system' to use system's default, or an absolute pathway that will be created if it does not exist)
	        -nfsL | -nfs_lock_workaround # For clusters where the home folder is on NFS and file locking hangs on some nodes ('no' by default, or 'yes'): the caches of R and the other tools (XDG_CACHE_HOME and R_USER_CACHE_DIR) go to a new folder under /tmp of the node, deleted at the end of the run, and pathway drawings in the functional enrichment that exceed their time limit are killed with SIGKILL instead of SIGTERM. Cached data, such as the graphite Reactome pathways, is downloaded again in every run
	        -dry | -dry_run # Validate the configuration and exit without running anything ('no' by default, or 'yes'): checks the input, the reference files, the databases and the tools in PATH, prints the design and, for ENA/SRA accessions, the runs and samples that would be downloaded, and does not create or modify the output folder

	        #### Reference and databases:
	        -r | -reference_genome # Reference genome to be used (.fasta file or .gz, absolute pathway). You can provide a comma-separated list of genomes, and one fully independent analysis (alignment, quantification, DGE and report) will be produced per genome. In that case '-a' must be either a single annotation, which is then used to quantify every genome, or exactly one annotation per genome, paired in the order given (first genome with first annotation, second with second, and so on). Several genomes are incompatible with '-ri' and with '-rG'. Optional if '-rG' is used
	        -ri | -reference_genome_index # If the reference genome to be used already has an index that would like to reuse, please provide full pathway here (by default the provided genome is indexed)
	        -rG | -reference_genome_groups # Align different subsets of samples to different reference genomes, then quantify them ALL with the single shared annotation given in '-a', so that one merged count matrix and one differential expression analysis are produced. Provide a semicolon-separated list of 'label:regex:fasta' triplets, e.g. 'hostA:^(A|B|C)_:/ref/genomeA.fa;hostB:^(D|E|F)_:/ref/genomeB.fa'. The regex is matched against the sample names (file names in the reads folder without the _1/_2.fastq.gz suffix). Every sample must match exactly one group (samples matching none, or more than one, are an error). Requires a single annotation in '-a' and is incompatible with '-ri' and with the kallisto aligner. Intended for variant-personalized references or a common assembly plus sample-specific extra contigs: the shared annotation MUST be coordinate-valid on every genome (this is verified before aligning), otherwise the resulting counts are not comparable
	        -a | -annotation # Reference annotation to be used (absolute pathway). GTF, GFF and GFF3 are all accepted, and the format is detected from the content of the file (column 9) and not from its extension, so the file name does not matter. Two practical consequences. First, featureCounts is told which fields to read through '-t'/-optionsFeatureCounts_feat (feature type, column 3, e.g. 'exon' in GTF and often 'exon' or 'CDS' in GFF3) and '-g'/-optionsFeatureCounts_seq (attribute in column 9, e.g. 'gene_name' or 'gene_id' in GTF, and typically 'ID', 'Name', 'gene_id' or 'Parent' in GFF3), so please set both to names that exist in YOUR file; they are checked before aligning and the run stops listing the values available in the file if they do not match. Second, 'qualimap rnaseqqc' needs GTF-style attributes (key \"value\"), so it is run for GTF and automatically skipped, with a message, for GFF3-style annotations (key=value); alignment, quantification and every downstream step are unaffected. You can provide a comma-separated list of the pathways to different annotation, and one fully independent analysis (quantification, DGE and report) will be generated per annotation. Note that the aligner index is built per annotation, so the reads are aligned once per annotation rather than requantified from a single alignment. See '-r', which accepts a comma-separated list of genomes and pairs them with these annotations
	        -t | -transcripts # Reference transcripts to be used (.fasta cDNA file, absolute pathway, only used if '-s' argument not provided so salmon prediction of strandness is required)
	        -Dk | -kraken2_databases # Comma-separated list of Kraken2 database folders (e.g. '/path/to/core_nt,/path/to/gtdb'). Any input here activates the kraken2-based decontamination step. All DB+confidence combinations will be run for the reports; the reads are then filtered with the first database (which must contain a taxdump folder) and the first confidence, keeping only the reads assigned to the organism, its ancestors or its descendants, plus the unclassified ones, and those decontaminated reads are the ones used from then on
	        -Kc | -kraken2_confidence # Comma-separated confidence scores for Kraken2 classification (default '0', e.g. '0,0.20,0.50'). Each score is run for each database
	        -Ds | -sortmerna_databases # The database (absolute pathway) that should be used by SortMeRNA (any input here, e.g. '/path/to/rRNA_databases/smr_v6.0.2_sensitive_db.fasta', would activate the sortmerna-based rRNA removal step)
	        -rRq | -rrna_qc_databases # Comma-separated list of rRNA reference FASTA paths for preliminary rRNA QC mapping (e.g. '/path/SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz,/path/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz'). Any input here activates the Bowtie2-based rRNA mapping QC step. Output goes to preliminar_rrna_qc/
	        -rRs | -rrna_qc_min_score # Min Bowtie2 alignment score for rRNA QC filtering (default -20)
	        -Df | -databases_function # Comma-separated list of the EXACT databases to use for automatic functional enrichment of DEGs (autoGO/enrichR; see autoGO::choose_database()). This is the COMPLETE set — nothing is auto-added, so include pathway sets (e.g. Reactome_2022, KEGG_2021_Mouse, WikiPathways_2019_Mouse) yourself if you want them. Default: GO_Biological_Process_2025,GO_Molecular_Function_2025,GO_Cellular_Component_2025
	        -nrf | -non_reference_funct_enrichm # Pathway to a file containing functional annotation (GAF, GMT, GFF, GTF, or a 2-column TSV/TXT mapping) to be used for functional enrichment. Required for Kallisto mode or when the organism has no built-in annotation package (see -O). If provided, this file is parsed for GO and KEGG terms, overriding the default behavior of searching the main reference annotation file. These terms are used for the over-representation of the DEGs and for GSEA of all the tested genes (ranked by -log10(p-value) times the sign of logFC), which also runs when there are no DEGs.

	        #### Metadata and sample info:
	        -D | -design_custom_local # Specifying here the experimental design for the local dataset (by default an interactive prompt will ask for a comma-separated list of the same length than the number of samples, if you want to avoid that manual input please provide the list in this argument. If no design, please provide a dummy one, e.g. with every sample in the same group or a separate one. If more than one design to provide, please input comma-separated list separated by a '/', without spaces. Please avoid naming that would match the same pattern in grep, e.g. XXXX and XXXX_TREAT. Use 'auto' to take each sample's condition from its name, dropping the '_Rep<N>' replicate suffix and everything after it (e.g. s1_Ctrl_Rep2 becomes s1_Ctrl); every sample must then carry such a suffix. Use 'llm' to have the LLM given in -llm_endpoint and -llm_model propose one condition per sample from the sample names (i.e. the files left after -regex and -regexExclude), printed in the log so it can be reused as an explicit design. The number of conditions must equal the number of samples, otherwise the run stops)
	        -d | -design_custom # Experimental design of a GEO download ('no' by default: every design detected in the GEO metadata is analysed; they are listed with their groups in possible_designs_all.txt as design_possible_full_N). 'yes' asks for it interactively after the download, as a comma-separated list with one condition per sample, and '/' between designs. To skip the prompt, give either the numbers N of the designs to analyse, comma-separated (e.g. '3' or '1,3'; this also applies when resuming at step4), or the conditions themselves in the format of the prompt, in the order of reads_study_info/sample_names.txt (e.g. 'KO,KO,WT,WT/NM,OGD,NM,OGD'). The first design (the lowest number, when numbers are given) becomes the condition column of reads_study_info/samples_info.txt. In the differential expression, a design left with a single group once -pR has removed samples is skipped, and so is a comparison of -Dec whose two conditions are not both in the design; the step stops only when no design can be analysed)
	        -O | -organism # Specifying here the scientific name of the organism for the local dataset (by default an interactive prompt will ask for it, if you want to avoid that manual input please provide the full organism name in this argument, please use underline instead of space). Built-in functional annotation (clusterProfiler, ReactomePA, Panther, REVIGO and gene annotation) exists for Homo sapiens, Mus musculus, Rattus norvegicus, Danio rerio, Drosophila melanogaster, Caenorhabditis elegans, Saccharomyces cerevisiae, Arabidopsis thaliana, Gallus gallus, Sus scrofa, Bos taurus, Canis lupus familiaris, Macaca mulatta, Pan troglodytes, Xenopus laevis, Escherichia coli, Anopheles gambiae and Plasmodium falciparum, as long as the corresponding Bioconductor org.*.db package is in the container (ORGDBS build argument of the image, all 18 by default) or in a bound R library. Any other organism falls back to the annotation-file based enrichment of -nrf
	        -Tx | -taxon_id # NCBI's taxon id of the organism
	        -R | -number_reads_to_subsample # Subsample raw reads to reach an approximate target library size (none by default). Provide a comma-separated pair: path to the 'reads_numbers.txt' file from a previous execution, and target library size (i.e. the number of counted/mapped reads you want to reach, NOT the number of raw reads). The pipeline will use the raw-read and library-size columns in reads_numbers.txt to compute the proportional number of raw reads to keep for each sample so that the resulting library size is approximately +-10% of the target. If the sample already has fewer reads than the target, all its reads are kept.
	        -bv | -batch_vector # Comma-separated list of numbers for use as batch vector with Combat-seq
	        -bc | -batch_biological_covariable # Comma-separated list of numbers for use as batch vector of covariables of biological interest with Combat-seq
			    -bf | -batch_format # Format of the provided batch variables ('num' for numeric/vector variables or 'fact' for factors, by default)
	        -C | -covariables # Covariables to include in the differential expression model (and in limma's removeBatchEffect for the adjusted counts): one comma-separated list per covariable, with one value per sample in the order of samples_info.txt, and several covariables separated by ';' (e.g. '1,1,2,2;F,M,F,M'). In each design, a covariable that is constant over the samples analysed or confounded with the condition (or with the covariables before it) is left out of that design, with a note in R_process_reanalyzer.log. If not given and '-b yes', the batch vector is used as a factor covariable, unless it is confounded with the condition
	        -Cf | -covariables_format # Format of each covariable in '-C', in the same order and separated by ';' ('num' for numeric, by default, or 'fact' for factors, e.g. 'num;fact'). A single value applies to every covariable
	        -T | -target # Protopical target file for attempts to differential gene expression analyses (containing filenames and covariates, automatically built if not provided)

	        #### Activate alternative modes:
	        -Dm | -debug_module # For debugging, step to remove the content of the corresponding folders and to resume a failed or incomplete run without repeating (one of 'step1', 'step1a', 'step1b', 'step1c', 'step1d', 'step2', 'step2b', 'step3a', 'step3b', 'step4', 'step4b', 'step5', 'step6', 'step7', 'step8', 'step9', or 'all' to execute everything, by default)
	        -Es | -end_step # Mirror of -Dm, but for the end: the step after which to force-stop the pipeline. All steps up to and including this one are run, and any later steps are skipped (one of 'step1', 'step1a', 'step1b', 'step1c', 'step1d', 'step2', 'step2b', 'step3a', 'step3b', 'step4', 'step4b', 'step5', 'step6', 'step7', 'step8', 'step9', or 'none' to run to completion, by default). Must not be earlier than -Dm
	        -q | -qc_raw_reads # Whether to perform quality control on the raw reads ('yes' by default, or 'no')
	        -fd | -full_differential_analyses # Whether to perform full differential enrichment analyses (for example including computation of DEGs or Venn diagrams, 'no' or 'yes', by default)
	        -fe | -functional_enrichment_analyses # Whether to perform functional enrichment analyses ('no' or 'yes', by default)
	        -sR | -small_rna # Small RNA-seq mode for miRNA studies ('no' by default, or 'yes'). The reads are adapter-trimmed with fastp and kept between the lengths in -sRl, aligned with bowtie1 (-k 1 --best, the miARma-seq recipe), counted with featureCounts on the miRNA features of the annotation given in '-a', which has to be the miRBase GFF3 of the organism (https://www.mirbase.org/download/<species>.gff3, so -Of is 'miRNA' and -Os is 'Name' unless set), and tested for differential expression as in any other run. The functional enrichment is then done on the validated targets of the DE miRNAs (multiMiR, human, mouse and rat only) instead of on the miRNA names. Decontamination, rRNA QC, host removal, splicing analyses and Qualimap are skipped, and the strand is 'yes' unless given in '-s'
	        -sRa | -small_rna_adapter # Adapter of the small RNA libraries: 'auto' (by default: fastp detects it and also trims the known small RNA adapters listed in assets/small_rna_adapters.fa), 'none', or the adapter sequence (e.g. TGGAATTCTCGGGTGCCAAGG for Illumina TruSeq Small RNA, NEXTflex and Lexogen, AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC for NEBNext, AACTGTAGGCACCATCAAT for QIAseq). Random 4N ends (NEXTflex) are removed with -fpe '--trim_front1 4 --trim_tail1 4'. The run stops if most reads stay longer than the maximum of -sRl, which means the adapter was not found
	        -sRl | -small_rna_length # Minimum and maximum read length kept after trimming in small RNA mode, separated by comma ('15,35' by default)
	        -Ab | -bowtie1_extra_args # Extra arguments appended verbatim to the bowtie1 command line in small RNA mode (by default '-n 1 -l 20 -e 70 --best -k 1 --nomaqround' is used)
	        -sRn | -mirna_novel # Whether to predict novel miRNAs with miRDeep2 in small RNA mode ('no' by default, or 'yes'). Needs -sRm and -sRh. The known and novel precursors reported by miRDeep2 (result html/csv, pdfs and the quantifier counts) are written to miARma_out0/miRDeep2_results and are NOT added to the count matrix
	        -sRm | -mirna_mature_fa # miRBase mature.fa (https://www.mirbase.org/download/mature.fa, all species; the organism and the other species are split automatically), required by -sRn
	        -sRh | -mirna_hairpin_fa # miRBase hairpin.fa (https://www.mirbase.org/download/hairpin.fa), required by -sRn
	        -sRt | -mirna_target_tables # multiMiR tables used to collect the targets of the DE miRNAs in small RNA mode: 'validated' (by default, miRTarBase, TarBase and miRecords), 'predicted' (top 20 percent of the predictions of each database) or 'all'
	        -cPf | -clusterProfiler_full # Whether to perform additional functional enrichment analyses with multiple databases using clusterProfiler, by default only ORA for GO BP, GO MF and GO CC, and KEGG and REACTOME enrichment, will be performed, as additional analyses may be slow if many significant DEGs or multiple number of comparisons ('yes' or 'no', by default)
	        -cPc | -clusterProfiler_cores # Minimum number of gene lists enriched at the same time within each comparison (3 by default). The comparisons run in parallel, -p divided by this value at a time, and when there are fewer comparisons than that, each one gets an equal share of -p instead. The ceiling here is KEGG, not CPU: enrichKEGG/gseKEGG and the pathview snapshots query rest.kegg.jp, so every unit of concurrency multiplies the request rate against a shared public service. Raise it only when '-cPf no' (which removes the GSEA-KEGG and module-KEGG calls) or when KEGG enrichment is not needed
	        -b | -batch # Batch effect present? (no by default, yes if correction through Combat-seq and model is to be performed, and info is going to be required in other arguments or prompts). The ComBat-seq counts are used for the QC figures only; the differential expression adjusts for the batch through the model, with '-C' or, if '-C' is not given, with the batch vector itself
	        -B | -bed_mode # Whether to convert list of files to bed format so they can be visualized in genome browsers ('yes' or 'no', by default)
	        -Dc | -deconvolution # Deconvolution method for bulk RNA-seq data: 'no' (default), 'CDSeq' (unsupervised, may take hours), or 'BisqueRNA' (reference-based, requires -scM, -scP, and -bulkM)
	        -scM | -sc_count_matrix # Path to sc/snRNA count matrix for BisqueRNA deconvolution (tab-delimited, first column 'Gene', remaining columns are cells, values are counts)
	        -scP | -sc_phenotype # Path to sc/snRNA phenotype file for BisqueRNA (tab-delimited, columns: 'SubjectName' and 'cellType', rows = cell IDs matching count matrix columns)
	        -bulkM | -bulk_expression_matrix # Path to bulk expression matrix for BisqueRNA (tab-delimited, first column 'Gene', remaining columns are samples)
	        -vv | -perform_volcano_venn # Whether to perform all Volcano plots and Venn diagrams, which may take a long time if many comparisons ('no' or 'yes', by default)
	        -aP | -aPEAR_execution # Whether to simplify pathway enrichment analysis results by detecting clusters of similar pathways and visualizing enrichment networks by aPEAR package, which may be slow ('yes' or 'no', by default)
	        -Ti | -tidy_tmp_files # Space-efficient run, with a last step removing raw reads if downloaded, converting bam to cram, removing tmp files... etc ('yes' or 'no', by default)
	        -Tr | -tidy_report_files # Whether to shrink the built report tree once Sphinx is done ('yes', by default, or 'no'). Sphinx copies whole result folders into 'sphinx_report/html', which duplicates most of the analysis; this drops the copies no page links to and hard-links the ones that are linked back to their originals. A file is only ever touched when the same file still exists elsewhere in the output folder, so nothing is lost and every link in the report keeps working
	        -Txls | -convert_tables_excel # Convert all tables in results from .txt format, without limitation of size to Excel's .xlsx format, with a limitation of 32,767 characters ('yes' or 'no', by default)
	        -Tc | -time_course # Whether to perform additional time-course analyses as a last step ('yes' or 'no', by default)
	        -bnb | -bonobo # Whether to add BONOBO single-sample gene regulatory networks to the network analyses ('yes' or 'no', by default). Requires '-Na yes' and netzoopy. BONOBO writes one dense gene-by-gene network per sample, so on a few thousand DEGs it produces several GB per sample and tens of GB per comparison; leave it off unless single-sample networks are the point of the analysis
	        -Na | -network_analyses # Whether to perform network analyses ('yes' or 'no', by default). WGCNA is organism-agnostic; STRINGdb supports any organism with a valid taxon ID
	        -Wm | -wgcna_mode # WGCNA mode: 'all' (canonical, runs on all expressed genes, by default) or 'degs' (runs on DEGs only, per comparison)
	        -Wg | -wgcna_max_genes # Number of most variable genes (variance of the variance-stabilised counts) that WGCNA uses (5000 by default, or 0 for all of them). Co-expression modules from tens of thousands of mostly noisy genes and a few samples are unstable, and 5000 also keeps blockwiseModules in a single block; the module enrichment then uses these genes as background
	        -apl | -auto_panther_log # Whether to perform additional autoGO and Panther analyses for DEGs separated by log2Fc positive or negative ('yes' or 'no', by default)
	        -eDe | -exploreDE # Whether to write an exploreDE file (.h5ad) with the counts, the differential expression and the clusterProfiler GO over-representation and GSEA results, to explore them interactively in the exploreDE Shiny app (https://github.com/fgcz/exploreDE) ('yes' or 'no', by default). It is saved in 'final_results_reanalysis*/exploreDE/' and linked from the report together with how to open it. The YAML key 'exploreDE_se' of earlier versions is still read
	        -sO | -splicing_option # Splicing analysis method: 'no' (default), 'saser' (differential splicing via saseR with adapted offsets in edgeR), or 'isoformswitchr' (isoform switch analysis via IsoformSwitchAnalyzeR, requires transcript-level quantification from Kallisto or Salmon)
	        -lit | -literature # Whether to gather bibliographic context for the top DEGs of each comparison ('yes' or 'no', by default). Queries NCBI Gene and PubMed (E-utilities) for the strongest genes in each direction, saving the curated RefSeq summary and the most recent linked papers into a 'literature' folder and a section of the report. Requires outbound access to eutils.ncbi.nlm.nih.gov, and gene identifiers that NCBI recognises for the organism (custom assembly identifiers will not resolve). Set NCBI_API_KEY in the environment to raise the rate limit from 3 to 10 requests/s
	        -lita | -literature_args # Args passed verbatim to scripts/lit_gather.py (default '--genes-per-sense 5 --papers-per-gene 5'). Options: '--genes-per-sense N' (top N genes per direction, ranked by FDR), '--papers-per-gene N' (most recent linked papers to keep per gene), '--email ADDRESS' (contact address sent to NCBI)

	        #### Human orthologs and ENCODE regulatory context (optional):
	        -faa | -proteome_faa # Protein FASTA (.faa or .faa.gz, absolute pathway) of the analysed organism. Required to detect human orthologs with '-od', and used to link the DEGs to their proteins. The protein identifiers must be the ones the annotation carries in its 'protein_id' attributes, or the headers must carry a gene identifier ('GN=', 'gene_symbol:', 'gene=' or '[gene=]')
	        -od | -ortho_detection # Ortholog detection method for finding the HUMAN orthologs of the analysed organism's proteins, passed to the 'ortho_detection' parameter of orthologr::orthologs(): 'no' (default, off), 'DIAMOND_RBH', 'DIAMOND_BH', 'RBH' or 'BH'. Any value other than 'no' activates the step, which requires '-faa'. Skipped with a note when the organism already is Homo sapiens. The DIAMOND_* methods use DIAMOND and are the practical choice on a whole proteome; RBH/BH are the same logic on BLAST+ and are much slower. Results land in <results>/orthologs_human/
	        -odH | -ortho_human_proteome # Human reference proteome to detect the orthologs against (.faa or .faa.gz, absolute pathway). If left empty the UniProt human reference proteome (UP000005640, reviewed) is downloaded once and cached. A proteome whose headers carry gene symbols is required, since the ENCODE lookup keys on HGNC symbols
	        -oda | -ortho_detection_args # Args passed verbatim to scripts/ortho_human.py (default '--sensitivity-mode fast'). Options: '--eval 1E-5', '--sensitivity-mode fast|mid-sensitive|sensitive|more-sensitive|very-sensitive|ultra-sensitive', '--min-identity N' (drop pairs below N% identity), '--force' (re-run the search instead of reusing cached pairs), '--keep-work' (keep the BLAST/DIAMOND databases)
	        -enc | -encode_regulatory # Whether to look the DEGs up in ENCODE ('yes' or 'no', by default). For each comparison the strongest DEGs (or their human orthologs when the organism is not human, which then requires '-od') are queried against the ENCODE-rE2G element-gene links to list their candidate regulatory regions, and against ENCODE TF ChIP-seq to list the transcription factors binding those regions. A TF whose own encoding gene (or its ortholog) is itself a DEG in the same comparison is flagged in the TF_is_DEG column. Needs outbound access to www.encodeproject.org. Results land in <results>/DGE/encode/
	        -enca | -encode_args # Args passed verbatim to scripts/encode_regulatory.py (default '--genes-per-sense 25 --biosample K562'). Options: '--biosample TERM[,TERM]' (ENCODE biosample term name(s) whose rE2G predictions to use), '--re2g-accession ENCSRxxxxxx[,...]' (use these annotations instead), '--re2g-file ENCFFxxxxxx', '--genes-per-sense N' (top N DEGs per direction, ranked by FDR), '--fdr F', '--max-elements-per-gene N', '--max-regions N' (hard cap on the ENCODE region searches, which dominate the runtime), '--extra-assays \"DNase-seq,ATAC-seq,Histone ChIP-seq\"' (empty string for TF ChIP-seq only), '--pause S', '--list-biosamples' (print the rE2G biosamples available and exit)
	        -tfa | -tf_activity # Whether to infer the activity of the transcription factors in each comparison ('yes' or 'no', by default). decoupleR's univariate linear model scores each TF of CollecTRI (signed TF-target interactions from OmniPath) from the expression changes of its targets, using the sign of the log2FC and the p-value of each gene (the log2FC for comparisons without a test). A positive score means the TF is more active in the first condition of the comparison. Human, mouse and rat use their own CollecTRI regulons; other organisms need their human orthologs (-od with -faa) and are scored with the human regulons. Needs outbound access to OmniPath the first time; the network is kept in reads_study_info/collectri_cache/ of the project and reused. Not available in small RNA mode. Results in final_results_reanalysis*/DGE/tf_activity/ and in the HTML report

	        #### Processing parameters:
	        -s | -strand # Strandness of the library ('yes, 'no', 'reverse'). If not provided and '-t' used, this would be predicted by salmon. Please use this parameter if prediction not correct, see explanations in for example in bit.ly/strandness0 and bit.ly/strandness
	        -f | -filter # Gene filter applied before normalisation and differential expression: 'filterbyexpr' (default, edgeR's filterByExpr, which keeps the genes with about 10 reads in at least as many samples as the smallest group, so the threshold follows the library sizes and the design), 'standard' (CPM > 1 in at least 3 samples, or in X samples with 'standard,X', e.g. 'standard,5'), 'bin' (any count, to keep the lowest expressed genes), or a number for an absolute raw count threshold applied per group. Please provide a comma separated list with the filters to use at each quantification if multiple annotation are provided
	        -Of | -options_featureCounts_feat # The feature type to use to count in featureCounts (default 'exon')
	        -Os | -options_featureCounts_seq # The seqid type to use to count in featureCounts (default 'gene_name')
	        -A | -aligner # Aligner software to use ('hisat2' or 'star', by default)
	        -Des | -differential_expr_software # Software for the differential expression analyses: 'edgeR' (default), 'DESeq2', 'limma' or 'wilcoxon'. Every engine is fed exactly the same filtered and normalised count matrix, the same experimental design and the same comparisons, and writes the same files (DGE_analysis_comp<N>.txt, volcano plots, and the objects consumed by the report), so functional enrichment, Venn diagrams, network analyses and the report behave identically either way. edgeR uses the quasi-likelihood F-test on '~0 + condition (+ covariables)' (see '-eT'); DESeq2 the negative-binomial Wald test on '~ covariables + condition'; limma voom with robust empirical Bayes on '~0 + condition (+ covariables)'. Where DESeq2 gives no FDR (genes removed by independent filtering) or no p-value either (genes with a Cook's distance outlier sample), the table has 1 instead of NA, so that the downstream significance filters treat them as non-significant, and the DESeq2_excluded column says which case applies (independent_filtering, cooks_outlier, zero_counts or no). Every table has a lfcSE column, the standard error of the log2 fold change: DESeq2's lfcSE, limma's standard error from the moderated variance, the standard error of the difference of the mean log2-CPM for 'wilcoxon', and for edgeR the |log2FC| divided by the normal quantile of the p-value of the test against no change (edgeR gives no standard error), so the tables of different runs can be pooled with R_meta_analysis.R. 'wilcoxon' is the Wilcoxon rank-sum test on TMM-normalised CPM with BH correction, which keeps the false discovery rate under control in large population-scale cohorts (roughly 8 or more samples per condition) where the negative-binomial models can be anticonservative; it ignores covariables and '-lfc', and has almost no power with few replicates
	        -eT | -edger_test # Test used by edgeR: 'ql' (default, quasi-likelihood F-test, the method edgeR recommends, also used whenever there are covariables or '-lfc' is above 0) or 'exact' (the classic exactTest, which reanalyzerGSE used without covariables up to v4.1.0; keep it to reproduce older results)
	        -eDp | -edger_dispersion # Dispersion estimate used by the edgeR exactTest (-eT exact): 'estimatedisp' (default, estimateDisp with robust=TRUE, used since v2.6.0) or 'classic' (estimateCommonDisp then estimateTagwiseDisp with their defaults, as up to v2.5.5, to reproduce results from before April 2024). The quasi-likelihood test does not use it
	        -lfc | -lfc_threshold # Minimum absolute log2 fold change to test against (0 by default, i.e. any change). Above 0 the null hypothesis becomes |log2FC| <= threshold, tested with edgeR glmTreat, DESeq2 results(lfcThreshold) or limma treat, so the FDR refers to changes larger than the threshold; this is the valid way to require a minimum fold change, unlike filtering the DEGs by logFC after testing. Not applied with 'wilcoxon'
	        -lfS | -lfc_shrink # Whether to add a shrunkLFC column with DESeq2's lfcShrink (type 'ashr' if installed, 'normal' otherwise) to the DESeq2 tables ('yes' or 'no', by default). Shrunk fold changes do not inflate for low counts, so they are the better effect size for ranking and plotting; the logFC column and the p-values are not changed. Only used with '-Des DESeq2'
	        -bcv | -fixed_bcv # Biological coefficient of variation used to test the comparisons in which a condition has a single sample ('none' by default: those comparisons get log2 fold changes only, with empty PValue and FDR). Either one value for all of them, e.g. 0.1 for genetically identical model organisms or 0.4 for human samples as edgeR's user guide suggests, or one per comparison as '<condition1>_vs_<condition2>=<BCV>' (either order), comma-separated, with an optional bare value as the default for the comparisons not listed, e.g. '0.3,ctrl_vs_KO=0.1'. Those comparisons are tested with edgeR's exactTest at that fixed dispersion (BCV squared), whatever '-Des' says, so the p-values rest on the assumed variability rather than on one estimated from the data. Comparisons with replicates on both sides are not affected, and the BCV estimated from the replicated conditions is reported with the methods of each comparison and in the QC PDF
	        -Dfm | -design_formula # Custom model for the differential expression in R formula syntax, run on top of the pairwise comparisons that are always done. The factors are the designs given in '-D' (or detected from GEO), named D1, D2, ... in order, and the covariables of '-C', named Cov1, Cov2, ... e.g. '~ 0 + D1:D2' (one coefficient per genotype x treatment cell) or '~ D1 * D2'. Requires -Dcon. Not available with the Wilcoxon test
	        -Dcon | -design_contrasts # Named contrasts to test on the model of -Dfm, in limma makeContrasts syntax on the coefficient names printed at the start of the differential expression (make.names of the model matrix columns), separated by ';', e.g. 'KO_vs_WT_in_MCAO=D1KO.D2MCAO-D1WT.D2MCAO;interaction=(D1KO.D2MCAO-D1KO.D2ctrl)-(D1WT.D2MCAO-D1WT.D2ctrl)'. Each contrast becomes one more DGE_analysis_compN table, with the same functional enrichment and report sections as the pairwise comparisons
	        -fp | -fastp_mode # Whether to perform quality filtering on the raw reads by fastp ('yes' or 'no', by default)
	        -fpa | -fastp_adapter # Whether to perform adapter trimming on the raw reads by fastp ('yes' or 'no', by default, to perform automatic trimming, or a path to a fasta file to perform trimming of its sequences)
	        -fpt | -fastp_trimming # Whether to trim the raw reads by fastp ('none' by default, if two numbers separated by comma, the indicated number of bases will be trimmed from the front and tail, respectively)
	        -fpe | -fastp_extra_args # Extra arguments to pass directly to fastp (e.g. '-g' for polyG trimming, '-x' for polyX trimming, '--cut_right', etc.). These are appended to the automatically built fastp command line. Empty by default
	        -std | -time_course_std # Standard deviation threshold to filter in time course analyses (numeric, 1 by default)
	        -fuzz | -time_course_fuzz # Fuziness value for the soft clustering approach (by default an estimate is automatically computed but manual testing is encouraged)

	        #### Filtering out samples/comparisons:
	        -G | -GSM_filter # GSM ids (one or several, separated by comma and no space) within the GSE entry to restrict the analysis to. An alternative to requesting a stop with -S to reorganize the downloaded files manually
	        -S | -stop # Manual stop so the automatically downloaded files can be manually modified ('yes' or 'no', by default)
	        -pR | -pattern_to_remove # A pattern to exclude matching samples from downstream R processing only, i.e. QC figures and DGE analyses (by default 'none'). Unlike -regex/-regexExclude which filter raw reads before alignment, this option keeps all samples through alignment and counting but excludes matching ones at the R analysis stage; they are still used for the batch correction (ComBat-seq or limma) and the adjusted counts. Useful for removing outlier samples without re-running the full pipeline (e.g. resume from -Dm step4)
	        -Dec | -differential_expr_comparisons # Restrict differential expression analyses to specific comparisons and control log2FC direction ('no' by default). Provide a comma-separated list using 'vs' as separator, e.g. 'AvsB,CvsD'. The order matters: the first element is the numerator, so positive log2FC = higher expression in the first element
	        -los | -leave_out_samples # Samples to leave out in alternative differential expression runs, for comparison only ('no' by default). Either a comma-separated list of sample names as in the count table (e.g. 'S1_Rep1,S2_Rep3'), or of GSM IDs for GEO datasets (e.g. 'GSM6285638'), or 'auto', which takes the samples flagged 'outlier' or 'check' by the sample outlier check of the normalised counts. The main run is never changed: the differential expression is repeated without each non-empty combination of those samples (2^n - 1 runs, at most 63, i.e. up to 6 samples) with the same engine, filter, covariates and comparisons, and DGE/leave_out/ gets, per run and comparison, the DEGs up/down, the DEGs lost and gained against the main run (with the gene tables), the logFC correlation with it, the DEGs that stay significant in every run, each run's full DE tables, and the MDS-PCoA, PCA and dendrograms of the remaining samples (from the normalised and, when the main run adjusted the counts, the re-adjusted counts), all linked from the report. Comparisons where a condition would keep fewer than 2 samples are skipped, unless -bcv/-fixed_bcv gives a value for them. Samples removed with -pattern_to_remove are not in the main run and cannot be left out

	        #### Functional enrichment/networking analyses
	        -cPm | -clusterProfiler_method # Method for adjusting p.value in clusterProfiler iterations (one of 'holm','hochberg','hommel','bonferroni','BH','BY,'none', or 'fdr', by default)
	        -cPu | -clusterProfiler_universe # Universe to use in clusterProfiler iterations ('all' or 'detected', by default)
	        -mGS | -clusterProfiler_minGSSize # minGSSize parameter to use in clusterProfiler iterations (a number, '10' by default)
	        -MGS | -clusterProfiler_maxGSSize # maxGSSize parameter to use in clusterProfiler iterations (a number, '500' by default)
	        -cPp | -clusterProfiler_pmcplot # Whether to draw the clusterProfiler pmcplot of each GO result, the number of Europe PMC articles per year that mention its top 10 terms ('no' by default, or 'yes'). It needs the Europe PMC web service, which often refuses these requests
	        -cPd | -clusterProfiler_GO_description # Whether to write the GO_description tables of each gene list in the clusterProfiler folders: the groupGO counts of its genes at GO levels 2 to 6 and the GO terms of its genes with their level, for BP, MF and CC ('no' by default, or 'yes'). They are descriptive, with no test, and add several minutes per gene list
	        -cPg | -clusterProfiler_gsea # Whether to run the clusterProfiler GSEA of GO, KEGG and Reactome on every gene tested, ranked by log2FC, in every run ('yes' by default, or 'no'). It does not depend on the number of DEGs. The slower WikiPathways, KEGG module and disease (DO, NCG, DisGeNET) analyses, the DOSE permutation GSEA and the extra GSEA plots stay behind -cPf
	        -Ele | -expression_level_enrichment # Functional enrichment of the genes grouped by their expression level in each condition: 'no' (by default), 'yes', or 'auto' (only when no comparison has DEGs at FDR < 0.05). Meant for runs without DEGs, to interpret the transcriptional profile of each condition. The genes that passed the expression filter are split into fifths by their mean log2(TPM + 1) over the samples of each condition, and the Very_High, High, Low and Very_Low fifths are tested, plus, with two or more conditions, the genes of each of those fifths that are at least two fifths away in every other condition (e.g. Very_High in one condition and Medium or lower in all the others). Over-representation of GO, KEGG and Reactome for the organisms with an annotation package, or of the GO and KEGG terms of the annotation (see -non_reference_funct_enrichm) for the others, against the filtered genes (or all the annotated genes with -cPu all), with -cPm, -mGS and -MGS. Sets of fewer than 10 genes are not tested, and a term is significant with an adjusted p-value below 0.05 and 3 or more genes of the set. The sets come from no statistical test between conditions, so the results are descriptive. Results in final_results_reanalysis*/expression_level_enrichment/ and in the HTML report
	        -rA | -report_images # Where the plot previews of the functional enrichment report are kept: 'folder' (by default, PNG files in DGE/functional_enrichment_report_images next to the report, so the HTML stays light and loads fast; keep the folder with the report) or 'embedded' (one self-contained HTML, which can reach 100 MB with many comparisons)
	        -Pm | -panther_method # Method for adjusting p.value in panther analyses via rbioapi (one of 'NONE','BONFERRONI', or 'FDR', by default)
	        -rev | -revigo_threshold_similarity # Similarity threshold for Revigo summaries of GO terms (0-1, suggested values are 0.9, 0.7, 0.5, 0.4 for large, medium, small, and tiny levels of similarity, respectively, being default 0.7). Revigo runs on the significant terms of each GO table from clusterProfiler and autoGO (adjusted p < 0.05, at most the 500 with the lowest p-value) and is skipped when fewer than 3 terms are significant

	        #### BAM filtering (post-alignment):
	        -mQ | -bam_mapq_threshold # Min MAPQ for samtools view -q when building the BAM (0 by default, meaning no filter). The featureCounts cutoff is no longer tied to this: it is the '-Q' inside '-Ofc/-featureCounts_extra_args'
	        -Fex | -bam_exclude_flags # samtools -F flags to exclude, e.g. '4' (unmapped), '256' (secondary), '2308' (combined)
	        -Freq | -bam_require_flags # samtools -f flags to require. Suggestion: use '2' for Paired-End (proper pair), leave empty or '4' for Single-End.
	        -Fpair | -bam_filter_pairs # In paired-end runs, whether the BAM filters above ('-mQ', '-Fex', '-Freq', '-Fcust') keep a fragment only when both mates pass ('yes', by default) or test every alignment on its own ('no', the behaviour up to v4.1.0, which leaves orphan mates still flagged as properly paired). No effect without filters or in single-end runs
	        -Fdup | -bam_dedup # Duplicate removal: 'no' (default), 'samtools' (markdup -r), 'picard' (REMOVE_DUPLICATES), 'picard_optical' (REMOVE_SEQUENCING_DUPLICATES)
	        -Fcust | -bam_custom_filter # Custom shell command to pipe SAM text through post-alignment (e.g. \"grep -E '^@|\\<NM:i:0\\>'\" for perfect matches). Must preserve header lines (^@).
	        -bN | -bam_normalization # Normalization method using deeptool's bamCoverage. Choices: RPKM, CPM, BPM, RPGC, None. ('BPM' by default)
	        -bs | -bigwig_binsize # Bin size in bp for the bigwig coverage tracks built by deeptool's bamCoverage (10 by default). Larger bins are much faster to compute and much smaller on disk: 50 is ample for genome-browser inspection, and 10 is only worth its cost when near-base resolution is needed
	        -bw | -bigwig # Whether to build the bigwig coverage tracks with deeptool's bamCoverage ('yes', by default, or 'no'). On references split into tens of thousands of sequences or more (draft assemblies with many scaffolds) bamCoverage can take hours per sample, so 'no' skips the tracks there. The IGV app is still written, without coverage tracks
	        -Su | -save_unaligned # Save unaligned reads from hisat2/STAR ('no' by default, or 'yes'). When enabled, reads that did not align to the reference genome are written to compressed fastq files alongside the BAM files
	        -Ah | -hisat2_extra_args # Extra arguments appended verbatim to the hisat2 command line (e.g. '--very-sensitive --no-softclip --no-mixed --no-discordant'). Only used when '-A hisat2'. With '--very-sensitive', add '--no-softclip': otherwise hisat2 accepts alignments that keep only a short anchor and soft-clip the rest, so reads from another organism can align by chance
	        -Sa | -spliced_alignment # Whether hisat2 and STAR may align reads across introns: 'auto' (default) switches spliced alignment off ('--no-spliced-alignment' for hisat2, '--alignIntronMax 1' for STAR) when fewer than 1% of the transcripts in the annotation have more than one exon, as in bacteria or trypanosomatids, where the spurious introns join reads or mates of neighbouring genes and paralogs; 'yes' always allows it and 'no' always switches it off
	        -As | -star_extra_args # Extra arguments appended verbatim to the STAR command line (e.g. '--outSAMmultNmax 1 --alignIntronMax 100000'). Only used when '-A star'
	        -Ak | -kallisto_extra_args # Extra arguments appended verbatim to the kallisto command line ('--pseudobam' in the config template, which writes a per-sample 'pseudoalignments.bam' of the transcriptome pseudoalignments next to the abundance tables; nothing downstream consumes it, it is there to inspect). Other options: '--bias', '--fusion', '--genomebam --gtf FILE' (BAM projected to genome coordinates, needs a GTF). Leave empty to write no BAM. Only used when '-A kallisto'

	        #### Count-level options (quantification):
	        -Ofc | -featureCounts_extra_args # Extra arguments to pass to featureCounts (default '-M -C -B -Q 10'). These are appended to the automatically built featureCounts command line after strand, feature type, seqid and threads. The MAPQ cutoff lives here too: '-Q 10' discards multi-mapping reads because STAR scores them 3 or below, so drop it (or lower it) to let '-M' actually count them, and note that removing '-Q' entirely applies no MAPQ filter at all. '-O' (no longer a default) counts a fragment overlapping several genes in full for each of them; add it with '--fraction' if overlapping genes must keep their reads
	        -Fgene | -counts_custom_gene_filter # Shell command to filter gene rows from count tables before R processing (e.g. \"grep -v als\" to remove genes starting with 'als'). Applied to featureCounts .tab and Kallisto abundance.tsv files. Header is always preserved.

	        #### Performance:
	        -regex | -input_filter_regex # Regex to keep only matching input files in local mode, removing the rest (e.g. \"Sample_A|Sample_B\")
	        -regexExclude | -input_filter_regex_exclude # Regex to exclude matching input files in local mode, keeping the rest (e.g. \"Sample_Bad|Sample_Outlier\")
	        -Rpair | -repair_pairs # Paired-end reads: 'auto' (default) compares the read names of the _1 and _2 files of every sample, record by record, and re-pairs with BBTools repair.sh the samples whose mates are out of order or missing (e.g. after rRNA filtering run on each mate separately). This is done on the local input, before any processing, and again on the final reads right before the alignment (after fastp, host removal, Kraken2 and sortmerna, for any kind of input), unless they are unchanged since the last check; 'yes' re-pairs every sample at both points without the check; 'no' skips both. The re-paired reads replace the ones used and stored in the output folder (the input files are not modified), and the singletons are removed; counts and logs go to repair_pairs/
	        -Ar | -alignment_removal # Fasta file to map against and remove aligned reads (e.g. host genome)
	        -p | -cores # Number of cores
	        -cR | -cores_reads_to_subsample # Cores to use in subsampling by seqtk (10 by default)
	        -pi | -cores_index # Number of cores for genome indexing in aligning step (by default, same than -p)
	        -M | -memory_max # Max RAM memory to be used by aligner or JAVA in bytes (by default 257698037760, or 240GB, used)
	        -P | -number_parallel # Number of files to be processed in parallel (10 by default)
	        -cG | -compression_level # Compression level, '1' (fastest) to '9' (smallest), of the gzipped fastq files (GEO/SRA downloads, fastp output, local pairs re-paired by -repair_pairs) and of the final BAM files (samtools sort or markdup, Picard). '6' by default, the standard gzip and samtools level. Up to v4.3.0 the default was '9' and BAMs were always written at 9, which makes files only a few percent smaller and the compression several times slower
	        -Ac | -aligner_index_cache # STAR only: 'yes' (default) loads the genome index once into shared memory for all the concurrent alignments and removes it at the end; 'no' lets every alignment load its own copy, which needs that much more RAM per parallel job but leaves nothing in shared memory if the run is killed

	        #### MultiQC AI annotation (optional; skipped unless -llm_endpoint is provided):
	        -Lep | -llm_endpoint # OpenAI-compatible chat/completions URL. Providing it ACTIVATES AI annotation of the MultiQC report via the wrapper (multiqc_ai.py); miARma exports the LLM_* env vars and calls the wrapper instead of standard MultiQC (with automatic fallback to standard MultiQC on failure). Empty by default
	        -Lm | -llm_model # LLM model name served at the endpoint (e.g. Qwen3.6-27B-FP8)
	        -Lk | -llm_api_key # API key for the endpoint (defaults to 'dummy' when AI is active and left empty)
	        -Lcw | -llm_context_window # Model context window in tokens (e.g. 128000)
	        -Mqa | -multiqc_ai_args # Args passed verbatim to scripts/multiqc_ai.py; selects AI mode/tuning (default '--per-section --builtin'). Options: '--per-section' (custom inline summaries), '--builtin' (MultiQC's own global summary + per-section buttons), both (default), '--ai-summary short|full', '--ai-provider custom|openai|anthropic|seqera', '--llm-timeout N', '--sys-prompt-file PATH'
	        -aii | -ai_insights # Which AI annotations to generate, as a comma-separated list of: 'metadata' (AI simplification of sample & condition names from GEO metadata), 'multiqc' (AI annotation of the MultiQC report), 'qualimap' (AI annotation of Qualimap reports), 'design' (study-design insight), 'counts' (per-sample expression-landscape insight from the log2(TPM+0.1) table), 'qc_pdf' (AI annotation of the QC PDF), 'dge' (per-comparison DEG summary), 'enrichment' (per-comparison enrichment narrative), 'literature' (per-comparison synthesis of the bibliographic context gathered by '-lit', and only if that gathering produced results); or 'all' (default, == all nine); or 'no' to disable every AI annotation. 'yes' is accepted as an alias of 'all'. All reuse -llm_endpoint/-llm_model and have no effect unless -llm_endpoint is provided. Each AI option has a 5-minute per-response cap: on timeout its boxes show 'ai_insights timeout. Please try again', and implausibly long (degraded) answers are dropped
	        -K | -Kraken2_fast # DEPRECATED: daemon mode now replaces /dev/shm approach. This option is kept for backward compatibility but has no effect" && exit 1;;
		-options) options_file=${arguments[index]} ;;
		-i | -input) input=${arguments[index]} ;;
		-n | -name) name=${arguments[index]} ;;
		-o | -output_folder) output_folder=${arguments[index]} ;;
		-p | -cores) cores=${arguments[index]} ;;
                -regex | -input_filter_regex) input_filter_regex=${arguments[index]} ;;
                -regexExclude | -input_filter_regex_exclude) input_filter_regex_exclude=${arguments[index]} ;;
                -Rpair | -repair_pairs) repair_pairs=${arguments[index]} ;;
                -Ar | -alignment_removal) alignment_removal=${arguments[index]} ;;
		-pi | -cores_index) cores_index=${arguments[index]} ;;
		-M | -memory_max) memory_max=${arguments[index]} ;;
		-s | -strand) strand=${arguments[index]} ;;
		-r | -reference_genome) reference_genome=${arguments[index]} ;;
		-ri | -reference_genome_index) reference_genome_index=${arguments[index]} ;;
		-rG | -reference_genome_groups) reference_genome_groups=${arguments[index]} ;;
		-g | -genes) genes=${arguments[index]} ;;
		-G | -GSM_filter) GSM_filter=${arguments[index]} ;;
		-rev | -revigo_threshold_similarity) revigo_threshold_similarity=${arguments[index]} ;;
		-a | -annotation) annotation=${arguments[index]} ;;
		-f | -filter) filter=${arguments[index]} ;;
		-d | -design_custom) design_custom=${arguments[index]} ;;
		-D | -design_custom_local) design_custom_local=${arguments[index]} ;;
		-Df | -databases_function) databases_function=${arguments[index]} ;;
		-nrf | -non_reference_funct_enrichm) non_reference_funct_enrichm=${arguments[index]} ;;
		-b | -batch) batch=${arguments[index]} ;;
		-bv | -batch_vector) batch_vector=${arguments[index]} ;;
		-bc | -batch_biological_covariable) batch_biological_covariates=${arguments[index]} ;;
		-bf | -batch_format) batch_format=${arguments[index]} ;;
		-B | -bed_mode) bed_mode=${arguments[index]} ;;
		-C | -covariables) covariables=${arguments[index]} ;;
		-Cf | -covariables_format) covariables_format=${arguments[index]} ;;
		-S | -stop) stop=${arguments[index]} ;;
		-P | -number_parallel) number_parallel=${arguments[index]} ;;
		-R | -number_reads_to_subsample) number_reads_to_subsample=${arguments[index]} ;;
		-t | -transcripts) transcripts=${arguments[index]} ;;
		-T | -target) target=${arguments[index]} ;;
		-A | -aligner) aligner=${arguments[index]} ;;
		-Ac | -aligner_index_cache) aligner_index_cache=${arguments[index]} ;;
		-K | -Kraken2_fast) kraken2_fast=${arguments[index]}; echo "WARNING: -K/Kraken2_fast is deprecated; k2 daemon mode is used instead. This option has no effect." ;;
		-Dk | -kraken2_databases) kraken2_databases=${arguments[index]} ;;
		-Kc | -kraken2_confidence) kraken2_confidence=${arguments[index]} ;;
		-Ds | -sortmerna_databases) sortmerna_databases=${arguments[index]} ;;
		-rRq | -rrna_qc_databases) rrna_qc_databases=${arguments[index]} ;;
		-rRs | -rrna_qc_min_score) rrna_qc_min_score=${arguments[index]} ;;
		-Des | -differential_expr_software) differential_expr_soft=${arguments[index]} ;;
		-eT | -edger_test) edger_test=${arguments[index]} ;;
		-eDp | -edger_dispersion) edger_dispersion=${arguments[index]} ;;
		-lfc | -lfc_threshold) lfc_threshold=${arguments[index]} ;;
		-bcv | -fixed_bcv) fixed_bcv=${arguments[index]} ;;
		-lfS | -lfc_shrink) lfc_shrink=${arguments[index]} ;;
		-dry | -dry_run) dry_run=${arguments[index]} ;;
		-sR | -small_rna) small_rna=${arguments[index]} ;;
		-sRa | -small_rna_adapter) small_rna_adapter=${arguments[index]} ;;
		-sRl | -small_rna_length) small_rna_length=${arguments[index]} ;;
		-Ab | -bowtie1_extra_args) bowtie1_extra_args=${arguments[index]} ;;
		-sRn | -mirna_novel) mirna_novel=${arguments[index]} ;;
		-sRm | -mirna_mature_fa) mirna_mature_fa=${arguments[index]} ;;
		-sRh | -mirna_hairpin_fa) mirna_hairpin_fa=${arguments[index]} ;;
		-sRt | -mirna_target_tables) mirna_target_tables=${arguments[index]} ;;
		-Dfm | -design_formula) design_formula=${arguments[index]} ;;
		-Dcon | -design_contrasts) design_contrasts=${arguments[index]} ;;
		-cPg | -clusterProfiler_gsea) clusterProfiler_gsea=${arguments[index]} ;;
		-cPp | -clusterProfiler_pmcplot) clusterProfiler_pmcplot=${arguments[index]} ;;
		-cPd | -clusterProfiler_GO_description) clusterProfiler_GO_description=${arguments[index]} ;;
		-rA | -report_images) report_images=${arguments[index]} ;;
		-Ele | -expression_level_enrichment) expression_level_enrichment=${arguments[index]} ;;
		-Dm | -debug_module) debug_module=${arguments[index]} ;;
		-Es | -end_step) end_step=${arguments[index]} ;;
		-Dec | -differential_expr_comparisons) differential_expr_comparisons=${arguments[index]} ;;
		-Dc | -deconvolution) deconvolution=${arguments[index]} ;;
		-scM | -sc_count_matrix) sc_count_matrix=${arguments[index]} ;;
		-scP | -sc_phenotype) sc_phenotype=${arguments[index]} ;;
		-bulkM | -bulk_expression_matrix) bulk_expression_matrix=${arguments[index]} ;;
		-cPf | -clusterProfiler_full) clusterProfiler_full=${arguments[index]} ;;
		-cPc | -clusterProfiler_cores) clusterProfiler_cores=${arguments[index]} ;;
		-fe | -functional_enrichment_analyses) functional_enrichment_analyses=${arguments[index]} ;;
		-fd | -full_differential_analyses) full_differential_analyses=${arguments[index]} ;;
		-vv | -perform_volcano_venn) perform_volcano_venn=${arguments[index]} ;;
		-aP | -aPEAR_execution) aPEAR_execution=${arguments[index]} ;;
		-Of | -options_featureCounts_feat) optionsFeatureCounts_feat=${arguments[index]} ;;
		-O | -organism)
			val=${arguments[index]}
			temp_idx=$((index + 1))
			while [ $temp_idx -lt ${#arguments[@]} ] && [[ "${arguments[temp_idx]}" != -* ]]; do
				val="${val}_${arguments[temp_idx]}"
				temp_idx=$((temp_idx + 1))
			done
			organism=$val
			_arg_next=$temp_idx
			;;
		-Os | -options_featureCounts_seq) optionsFeatureCounts_seq=${arguments[index]} ;;
		-iG | -input_GEO_reads) input_geo_reads=${arguments[index]} ;;
		-cG | -compression_level) compression_level=${arguments[index]} ;;
		-Ti | -tidy_tmp_files) tidy_tmp_files=${arguments[index]} ;;
		-Tr | -tidy_report_files) tidy_report_files=${arguments[index]} ;;
		-Txls | -convert_tables_excel) convert_tables_excel=${arguments[index]} ;;
		-Tx | -taxon_id) taxonid=${arguments[index]} ;;
		-Tc | -time_course) time_course=${arguments[index]} ;;
		-std | -time_course_std) time_course_std=${arguments[index]} ;;
		-fuzz | -time_course_fuzz) time_course_fuzz=${arguments[index]} ;;
		-TMP | -TMPDIR) TMPDIR_arg=${arguments[index]} ;;
		-nfsL | -nfs_lock_workaround) nfs_lock_workaround=${arguments[index]} ;;
		-q | -qc_raw_reads) qc_raw_reads=${arguments[index]} ;;
		-cPm | -clusterProfiler_method) clusterProfiler_method=${arguments[index]} ;;
		-cPu | -clusterProfiler_universe) clusterProfiler_universe=${arguments[index]} ;;
		-mGS | -clusterProfiler_minGSSize) clusterProfiler_minGSSize=${arguments[index]} ;;
		-MGS | -clusterProfiler_maxGSSize) clusterProfiler_maxGSSize=${arguments[index]} ;;
		-Pm | -panther_method) panther_method=${arguments[index]} ;;
		-Na | -network_analyses) network_analyses=${arguments[index]} ;;
		-bnb | -bonobo) bonobo=${arguments[index]} ;;
		-Wm | -wgcna_mode) wgcna_mode=${arguments[index]} ;;
		-Wg | -wgcna_max_genes) wgcna_max_genes=${arguments[index]} ;;
		-fp | -fastp_mode) fastp_mode=${arguments[index]} ;;
		-fpa | -fastp_adapter) fastp_adapter=${arguments[index]} ;;
		-fpt | -fastp_trimming) fastp_trimming=${arguments[index]} ;;
		-fpe | -fastp_extra_args) fastp_extra_args=${arguments[index]} ;;
		-cR | -cores_reads_to_subsample) cores_reads_to_subsample=${arguments[index]} ;;
		-pR | -pattern_to_remove) pattern_to_remove=${arguments[index]} ;;
		-los | -leave_out_samples) leave_out_samples=${arguments[index]} ;;
		-apl | -auto_panther_log) auto_panther_log=${arguments[index]} ;;
		-mQ | -bam_mapq_threshold) bam_mapq_threshold=${arguments[index]} ;;
		-Fex | -bam_exclude_flags) bam_exclude_flags=${arguments[index]} ;;
		-Freq | -bam_require_flags) bam_require_flags=${arguments[index]} ;;
		-Fdup | -bam_dedup) bam_dedup=${arguments[index]} ;;
		-Fpair | -bam_filter_pairs) bam_filter_pairs=${arguments[index]} ;;
		-Fcust | -bam_custom_filter) bam_custom_filter=${arguments[index]} ;;
		-bN | -bam_normalization) bam_normalization=${arguments[index]} ;;
		-bs | -bigwig_binsize) bigwig_binsize=${arguments[index]} ;;
		-bw | -bigwig) bigwig=${arguments[index]} ;;
		-Su | -save_unaligned) save_unaligned=${arguments[index]} ;;
		-Ah | -hisat2_extra_args) hisat2_extra_args=${arguments[index]} ;;
		-Sa | -spliced_alignment) spliced_alignment=${arguments[index]} ;;
		-As | -star_extra_args) star_extra_args=${arguments[index]} ;;
		-Ak | -kallisto_extra_args) kallisto_extra_args=${arguments[index]} ;;
		-Ofc | -featureCounts_extra_args) featureCounts_extra_args=${arguments[index]} ;;
		-Fgene | -counts_custom_gene_filter) counts_custom_gene_filter=${arguments[index]} ;;
		-eDe | -exploreDE) exploreDE=${arguments[index]} ;;
		-exploreDE_se) exploreDE_se=${arguments[index]} ;;
		-sO | -splicing_option) splicing_option=${arguments[index]} ;;
		-lit | -literature) literature=${arguments[index]} ;;
		-lita | -literature_args) literature_args=${arguments[index]} ;;
		-faa | -proteome_faa) proteome_faa=${arguments[index]} ;;
		-od | -ortho_detection) ortho_detection=${arguments[index]} ;;
		-odH | -ortho_human_proteome) ortho_human_proteome=${arguments[index]} ;;
		-oda | -ortho_detection_args) ortho_detection_args=${arguments[index]} ;;
		-enc | -encode_regulatory) encode_regulatory=${arguments[index]} ;;
		-enca | -encode_args) encode_args=${arguments[index]} ;;
		-tfa | -tf_activity) tf_activity=${arguments[index]} ;;
		-Lep | -llm_endpoint) llm_endpoint=${arguments[index]} ;;
		-Lm | -llm_model) llm_model=${arguments[index]} ;;
		-Lk | -llm_api_key) llm_api_key=${arguments[index]} ;;
		-Lcw | -llm_context_window) llm_context_window=${arguments[index]} ;;
		-Mqa | -multiqc_ai_args) multiqc_ai_args=${arguments[index]} ;;
		-aii | -ai_insights) ai_insights=${arguments[index]} ;;
		*) echo "Error: unknown option '$argument'. Run 'reanalyzerGSE.sh -h' to list the options."; exit 1 ;;
	esac
	_arg_pos=$_arg_next
done

copy_options_file_redacted() {
	local dest="$2/${3:-$(basename "$1")}"
	mkdir -p "$2" 2>/dev/null || return 0
	[ "$(readlink -f "$1")" == "$(readlink -f "$dest")" ] && return 0
	sed -E 's/^([[:space:]]*(llm_endpoint|llm_api_key)[[:space:]]*:[[:space:]]*)("[^"]+"|\x27[^\x27]+\x27|[^"#\x27[:space:]][^#]*)(.*)$/\1"" # redacted, set it again to rerun with AI/' "$1" > "$dest" 2>/dev/null || true
}

##### From the YAML configuration file...
if [ ! -z "$options_file" ]; then
	if ! command -v yq &> /dev/null; then
		echo "Error: yq is required to parse YAML config files but was not found in PATH. Please install yq."; exit 1
	fi
	if [ ! -f "$options_file" ]; then
		echo "Error: Config file '$options_file' not found."; exit 1
	fi
	echo -e "\nLoading configuration from YAML file: $options_file\n"
	allowed_yaml_keys=$(sed -n 's/^[[:space:]]*-[^)]*)[[:space:]]*\([a-zA-Z_][a-zA-Z0-9_]*\)=\${arguments\[index\]}.*/\1/p' "$CURRENT_DIR_SCRIPTS/parse_options.sh" | sort -u)
	allowed_yaml_keys=$(printf '%s\ndebug_step\norganism\n' "$allowed_yaml_keys")
	while IFS='=' read -r key val; do
		# Skip empty keys or null values
		[ -z "$key" ] && continue
		[ "$val" = "null" ] && continue
		if ! printf '%s\n' "$allowed_yaml_keys" | grep -qxF -- "$key"; then
			echo "WARNING: ignoring '$key' in $options_file: not a reanalyzerGSE option. Check 'reanalyzerGSE.sh -h' for valid keys."
			continue
		fi
		# Only set if not already defined by CLI arguments (CLI takes priority)
		if [ -z "${!key}" ]; then
			export "$key=$val"
		fi
	done < <(yq -r 'to_entries[] | select(.value != null) | "\(.key)=\(.value)"' "$options_file")
fi

##### Deal with defaults or with the user not providing some...
if { [ -z "$input" ] && [ -z "$input_geo_reads" ]; } || [ -z "$output_folder" ] || [ -z "$cores" ]; then
	echo "Please check usage with 'reanalyzer_GSE_RNA_seq.sh -h'. At least one required argument (input, output_folder, or cores) has not been provided..."; exit 1
fi

if [ -z "$annotation" ] && [ "$aligner" != "kallisto" ]; then
	echo "Please check usage with 'reanalyzer_GSE_RNA_seq.sh -h'. Annotation (-a) is required unless using kallisto aligner."; exit 1
fi

if [ -z "$reference_genome" ] && [ -z "$reference_genome_groups" ] && [ "$aligner" != "kallisto" ]; then
	echo "Please check usage with 'reanalyzer_GSE_RNA_seq.sh -h'. Reference genome (-r) is required unless using kallisto aligner or providing per-group genomes with -rG."; exit 1
fi

if [ -z "$transcripts" ] && [ "$aligner" == "kallisto" ]; then
	echo "Please check usage with 'reanalyzer_GSE_RNA_seq.sh -h'. Transcripts FASTA (-t) is required when using kallisto aligner."; exit 1
fi

declare -a genome_group_labels=()
declare -a genome_group_regexes=()
declare -a genome_group_fastas=()
if [ ! -z "$reference_genome_groups" ]; then
	if [ "$aligner" == "kallisto" ]; then
		echo "Error: -rG/-reference_genome_groups aligns samples to different reference genomes and is not compatible with the kallisto aligner (which quantifies against the transcriptome given in -t)."; exit 1
	fi
	if [ ! -z "$reference_genome_index" ]; then
		echo "Error: -rG/-reference_genome_groups is not compatible with -ri/-reference_genome_index. Each genome group builds (or reuses) its own index, so a single pre-built index cannot be shared. Please drop -ri."; exit 1
	fi
	if [ $(echo "$annotation" | awk -F',' '{print NF}') -gt 1 ]; then
		echo "Error: -rG/-reference_genome_groups requires a SINGLE annotation in -a, because all the genome groups have to be quantified into one shared feature space to be mergeable. You provided: $annotation"; exit 1
	fi
	IFS=';' read -r -a _gg_entries <<< "$reference_genome_groups"
	if [ ${#_gg_entries[@]} -lt 1 ]; then
		echo "Error: -rG/-reference_genome_groups is empty or malformed. Expected 'label:regex:fasta' triplets separated by ';'."; exit 1
	fi
	for _gg in "${_gg_entries[@]}"; do
		_gg=$(echo "$_gg" | sed 's,^[[:space:]]*,,;s,[[:space:]]*$,,')
		[ -z "$_gg" ] && continue
		if [ $(awk -F':' '{print NF}' <<< "$_gg") -ne 3 ]; then
			echo "Error: malformed genome group '$_gg' in -rG. Expected exactly three colon-separated fields: 'label:regex:fasta'."; exit 1
		fi
		_gg_label=$(cut -d':' -f1 <<< "$_gg")
		_gg_regex=$(cut -d':' -f2 <<< "$_gg")
		_gg_fasta=$(cut -d':' -f3 <<< "$_gg")
		if [ -z "$_gg_label" ] || [ -z "$_gg_regex" ] || [ -z "$_gg_fasta" ]; then
			echo "Error: genome group '$_gg' in -rG has an empty label, regex or fasta field."; exit 1
		fi
		if [[ ! "$_gg_label" =~ ^[A-Za-z0-9_.-]+$ ]]; then
			echo "Error: genome group label '$_gg_label' in -rG contains unsupported characters. Please use only letters, numbers, '_', '.' and '-'."; exit 1
		fi
		for _seen in "${genome_group_labels[@]}"; do
			if [ "$_seen" == "$_gg_label" ]; then
				echo "Error: duplicated genome group label '$_gg_label' in -rG. Labels must be unique."; exit 1
			fi
		done
		if [ ! -f "$_gg_fasta" ]; then
			echo "Error: the reference genome '$_gg_fasta' of genome group '$_gg_label' (-rG) does not exist or is not a file."; exit 1
		fi
		genome_group_labels+=("$_gg_label")
		genome_group_regexes+=("$_gg_regex")
		genome_group_fastas+=("$_gg_fasta")
	done
	if [ ${#genome_group_labels[@]} -lt 1 ]; then
		echo "Error: no valid genome group could be parsed from -rG: '$reference_genome_groups'"; exit 1
	fi
	if [ $(echo "$reference_genome" | awk -F',' '{print NF}') -gt 1 ]; then
		echo "Error: -rG/-reference_genome_groups already gives one genome per group, so -r must be a single genome (it is only the default for genome-scoped steps outside alignment). You provided: $reference_genome"; exit 1
	fi
	if [ -z "$reference_genome" ]; then
		reference_genome="${genome_group_fastas[0]}"
		echo -e "\nNo -r provided: using the genome of group '${genome_group_labels[0]}' ($reference_genome) as the default reference for genome-scoped steps outside alignment (e.g. the IGV app). Every sample is still aligned to the genome of its own group.\n"
	fi
	export reference_genome_groups
	echo -e "\nreference_genome_groups=$reference_genome_groups\n"
	echo "Genome groups requested (${#genome_group_labels[@]}); all of them will be quantified with the single annotation in -a and merged into one count matrix:"
	for _i in "${!genome_group_labels[@]}"; do
		echo "  ${genome_group_labels[$_i]}: samples matching '${genome_group_regexes[$_i]}' -> ${genome_group_fastas[$_i]}"
	done
fi

for _dir_var in input output_folder TMPDIR_arg reference_genome_index kraken2_databases; do
	[ -n "${!_dir_var}" ] && printf -v "$_dir_var" '%s' "$(printf '%s' "${!_dir_var}" | sed -E 's#/{2,}#/#g; s#([^,])/+(,|$)#\1\2#g')"
done
echo -e "\n\nArguments:"
echo -e "\ninput=$input\n"
echo -e "\noutput_folder=$output_folder\n"
echo -e "\ncores=$cores\n"
export RGSE_QS_THREADS=$(( cores < 8 ? cores : 8 ))
export RGSE_CORES=$cores
if [ -z "$name" ]; then
	if [[ $input == G* ]]; then
		arrIN=(${input//,/ }); name=$(for a in "${arrIN[@]}"; do echo "$a"; done | sort | tr '\n' '_' | sed 's,_$,,g')
	elif [[ $input == /* ]]; then
		name=$(basename $input)
	elif [[ $input =~ ^(PRJ(EB|NA|DB)|[EDS]RP|SAM[DEN]|[EDS]R[SXR])[0-9] ]]; then
		name=$(echo "$input" | tr ',' '_')
	else
		echo "Please double check you have provided a GEO ID (GSEXXXXXX), an ENA/SRA accession (e.g. PRJNA..., SRP..., SRR...) or a full pathway to input folder (/path/folder_name/) as the argument '-i'"; exit 1
	fi
else
	if [[ $input == G* ]]; then
		arrIN=(${input//,/ }); name=$(for a in "${arrIN[@]}"; do echo "$a"; done | sort | tr '\n' '_' | sed 's,_$,,g')
		echo -e "\nOverwriting name because you are downloading from GEO...\nname=$name"
	fi
fi
echo -e "\nname=$name\n"
if [ -z "$number_parallel" ]; then
	number_parallel=10
fi
echo -e "\nnumber_parallel=$number_parallel\n"
echo "Please make sure that number_parallel above is a number lower than the total number of samples/sequences that are going to be analyzed in the run..."
if [ -z "$reference_genome_groups" ] && [ ! -z "$reference_genome" ]; then
	IFS=', ' read -r -a _rg_arr <<< "$reference_genome"
	for _rg in "${_rg_arr[@]}"; do
		if [ ! -f "$_rg" ]; then
			echo "Error: the reference genome '$_rg' (-r) does not exist or is not a file. Provide a single genome, or a comma-separated list of genomes to obtain one independent analysis per genome."; exit 1
		fi
	done
	if [ ${#_rg_arr[@]} -gt 1 ]; then
		IFS=', ' read -r -a _an_arr <<< "$annotation"
		if [ ! -z "$reference_genome_index" ]; then
			echo "Error: -ri/-reference_genome_index cannot be combined with several genomes in -r, because one pre-built index cannot serve more than one genome. Please drop -ri."; exit 1
		fi
		if [ ${#_an_arr[@]} -gt 1 ] && [ ${#_an_arr[@]} -ne ${#_rg_arr[@]} ]; then
			echo "Error: -r has ${#_rg_arr[@]} genomes and -a has ${#_an_arr[@]} annotations. Provide either a single annotation (used to quantify every genome) or exactly one annotation per genome (paired in the order given)."; exit 1
		fi
		_seen_bases=""
		for _rg in "${_rg_arr[@]}"; do
			_rg_base=$(basename "${_rg%.gz}")
			case " $_seen_bases " in
				*" $_rg_base "*)
					echo "Error: two genomes given in -r share the file name '$_rg_base'. The aligner index and the decompressed copy are both named after it, so the two analyses would silently share one index. Please rename one of the genomes."; exit 1 ;;
			esac
			_seen_bases="$_seen_bases $_rg_base"
		done
		echo -e "\n${#_rg_arr[@]} reference genomes provided in -r: one independent analysis (alignment, quantification, DGE and report) will be produced per genome."
		for _i in "${!_rg_arr[@]}"; do
			if [ ${#_an_arr[@]} -eq 1 ]; then _pair_annot="${_an_arr[0]}"; else _pair_annot="${_an_arr[$_i]}"; fi
			echo "  analysis $_i: ${_rg_arr[$_i]} quantified with ${_pair_annot}"
		done
		echo ""
	fi
fi
echo -e "\nreference_genome=$reference_genome\n"
echo -e "\nannotation=$annotation\n"
if [ -z "$dry_run" ]; then
	dry_run="no"
fi
case "$dry_run" in
	yes|no) : ;;
	*) echo "Error: -dry/-dry_run must be 'yes' or 'no'. You provided: $dry_run"; exit 1 ;;
esac
if [ -z "$small_rna" ]; then
	small_rna="no"
fi
case "$small_rna" in
	yes|no) : ;;
	*) echo "Error: -sR/-small_rna must be 'yes' or 'no'. You provided: $small_rna"; exit 1 ;;
esac
if [ -z "$small_rna_adapter" ]; then
	small_rna_adapter="auto"
fi
if [ -z "$small_rna_length" ]; then
	small_rna_length="15,35"
fi
if [ -z "$bowtie1_extra_args" ]; then
	bowtie1_extra_args=""
fi
if [ -z "$mirna_novel" ]; then
	mirna_novel="no"
fi
if [ -z "$mirna_target_tables" ]; then
	mirna_target_tables="validated"
fi
if [ "$small_rna" == "yes" ]; then
	if [ -n "$aligner" ] && [ "$aligner" != "bowtie1" ]; then
		echo "NOTE: small_rna is 'yes', so the reads are aligned with bowtie1 and '-A $aligner' is ignored"
	fi
	aligner="bowtie1"
	export RGSE_GENE_ID_CANONICALISE=no
	if ! [[ "$small_rna_length" =~ ^[0-9]+,[0-9]+$ ]]; then
		echo "Error: -sRl/-small_rna_length must be two numbers separated by comma, e.g. '15,35'. You provided: $small_rna_length"; exit 1
	fi
	if [ "${small_rna_length%%,*}" -ge "${small_rna_length##*,}" ]; then
		echo "Error: -sRl/-small_rna_length must be 'minimum,maximum' with the minimum below the maximum. You provided: $small_rna_length"; exit 1
	fi
	if [ "$small_rna_adapter" != "auto" ] && [ "$small_rna_adapter" != "none" ] && ! [[ "$small_rna_adapter" =~ ^[ACGTNacgtn]+$ ]]; then
		echo "Error: -sRa/-small_rna_adapter must be 'auto', 'none' or a nucleotide sequence. You provided: $small_rna_adapter"; exit 1
	fi
	case "$mirna_target_tables" in
		validated|predicted|all) : ;;
		*) echo "Error: -sRt/-mirna_target_tables must be 'validated', 'predicted' or 'all'. You provided: $mirna_target_tables"; exit 1 ;;
	esac
	case "$mirna_novel" in
		yes|no) : ;;
		*) echo "Error: -sRn/-mirna_novel must be 'yes' or 'no'. You provided: $mirna_novel"; exit 1 ;;
	esac
	if [ "$mirna_novel" == "yes" ]; then
		if [ -z "$mirna_mature_fa" ] || [ -z "$mirna_hairpin_fa" ]; then
			echo "Error: -sRn/-mirna_novel 'yes' needs the miRBase mature and hairpin FASTA files in -sRm/-mirna_mature_fa and -sRh/-mirna_hairpin_fa (https://www.mirbase.org/download/)"; exit 1
		fi
		for _f in "$mirna_mature_fa" "$mirna_hairpin_fa"; do
			if [ ! -f "$_f" ]; then echo "Error: the miRBase FASTA '$_f' does not exist or is not a file."; exit 1; fi
		done
	fi
	if [ -z "$strand" ]; then
		strand="yes"
		echo -e "\nNOTE: small_rna mode without '-s': the libraries are taken as stranded in the sense orientation (strand 'yes'), as every small RNA kit produces. Set '-s' if yours differ.\n"
	fi
	if [ -z "$optionsFeatureCounts_feat" ]; then optionsFeatureCounts_feat="miRNA"; fi
	if [ -z "$optionsFeatureCounts_seq" ]; then optionsFeatureCounts_seq="Name"; fi
	if [ -z "$featureCounts_extra_args" ]; then featureCounts_extra_args="-O -M -Q 0"; fi
	spliced_alignment="no"
	if [ ! -z "$splicing_option" ] && [ "$splicing_option" != "no" ]; then
		echo "Error: the splicing analyses (-sO/-splicing_option '$splicing_option') need spliced alignments of mRNA reads and cannot be combined with small_rna 'yes'."; exit 1
	fi
	if [ ! -z "$reference_genome_groups" ]; then
		echo "Error: small_rna 'yes' aligns every sample to the single genome in -r and cannot be combined with -rG/-reference_genome_groups."; exit 1
	fi
	if [ $(echo "$reference_genome" | awk -F',' '{print NF}') -gt 1 ] || [ $(echo "$annotation" | awk -F',' '{print NF}') -gt 1 ]; then
		echo "Error: small_rna 'yes' takes a single genome in -r and a single miRBase GFF3 in -a."; exit 1
	fi
	for _v in kraken2_databases sortmerna_databases rrna_qc_databases alignment_removal; do
		if [ -n "${!_v}" ]; then
			echo "NOTE: small_rna is 'yes', so '$_v' is ignored: reads of 15-35 nt are too short for Kraken2, SortMeRNA and the hisat2 host removal to be meaningful."
			printf -v "$_v" '%s' ""
		fi
	done
	echo -e "\nsmall_rna=yes (adapter=$small_rna_adapter, length=$small_rna_length, featureCounts -t $optionsFeatureCounts_feat -g $optionsFeatureCounts_seq $featureCounts_extra_args, novel miRNAs=$mirna_novel, targets=$mirna_target_tables)\n"
fi
if [ -z "$transcripts" ] && [ -z "$strand" ]; then
	echo "Please check usage with 'reanalyzer_GSE_RNA_seq.sh -h'. At least one of '-t' or '-s' are required..."; exit 1
elif [ ! -z "$strand" ]; then
	echo -e "\nstrand=$strand\n"
elif [ ! -z "$transcripts" ]; then
	echo -e "\ntranscripts=$transcripts\n"
fi
if [ -z "$strand" ]; then
	echo -e "\nsalmon is going to be used to predict strandness using the transcript sequences in '-t'. If not correct, please provide it with '-s'\n"
fi
if [ -z "$genes" ]; then
	genes="none"
else
	echo -e "\ngenes=$genes\n"
fi
if [ ! -z "$GSM_filter" ]; then
	echo -e "\nGSM_filter=$GSM_filter\n"
fi
if [ ! -z "$number_reads_to_subsample" ]; then
	echo -e "\number_reads_to_subsample=$number_reads_to_subsample\n"
fi
if [ -z "$filter" ]; then
	filter=filterbyexpr
fi
echo -e "\nfilter=$filter\n"
if [ -z "$batch" ]; then
	batch="no"
fi
echo -e "\nbatch=$batch\n"
if [ -z "$covariables" ]; then
	covariables="none"
fi
if [ -z "$batch_format" ]; then
	batch_format="fact"
fi
echo -e "\ncovariables_format=$covariables_format\n"
echo -e "\ncovariables=$covariables\n"
if [ -z "$covariables_format" ]; then
	covariables_format="num"
fi
echo -e "\ncovariables_format=$covariables_format\n"
if [ -z "$deconvolution" ]; then
	deconvolution="no"
fi
# Backward compat: treat 'yes' as 'CDSeq'
if [ "$deconvolution" == "yes" ]; then
	deconvolution="CDSeq"
fi
if [ -z "$sc_count_matrix" ]; then
	sc_count_matrix="none"
fi
if [ -z "$sc_phenotype" ]; then
	sc_phenotype="none"
fi
if [ -z "$bulk_expression_matrix" ]; then
	bulk_expression_matrix="none"
fi
if [ -z "$design_custom" ]; then
	design_custom="no"
fi
RGSE_DESIGN_SELECT=""
if [[ "$design_custom" =~ ^[0-9]+(,[0-9]+)*$ ]] && [ "$(echo "$design_custom" | tr ',' '\n' | sort -u | wc -l)" -eq "$(echo "$design_custom" | tr ',' '\n' | wc -l)" ]; then
	if echo "$design_custom" | tr ',' '\n' | grep -qx '0*'; then
		echo "Error: -d/-design_custom numbers the designs from 1 (design_possible_full_1, ...). You provided: $design_custom"; exit 1
	fi
	RGSE_DESIGN_SELECT=$(echo "$design_custom" | tr ',' '\n' | sed 's/^0*//' | sort -n | paste -sd, -)
elif [ "$design_custom" != "no" ] && [ "$design_custom" != "yes" ] && [[ "$design_custom" == *" "* ]]; then
	echo "Error: -d/-design_custom takes 'no', 'yes', design numbers such as '3' or '1,3', or one condition per sample separated by commas and '/' between designs, without spaces. You provided: $design_custom"; exit 1
fi
export RGSE_DESIGN_SELECT
echo -e "\ndesign_custom=$design_custom\n"
if [ -z "$stop" ]; then
	stop="no"
fi
echo -e "\nstop=$stop\n"
if [ -z "$memory_max" ]; then
	memory_max=257698037760
fi
echo -e "\nmemory_max=$memory_max\n"
if [ -z "$miarma_path" ]; then
	miarma_path=$(dirname $CURRENT_DIR_SCRIPTS)/external_software/miARma-seq
fi
if [ -d "$output_folder/$name" ] && [ "$dry_run" != "yes" ]; then
	echo -e "Please note that $output_folder/$name already exists... reanalyzerGSE is going to attempt a new run or resume running, but you may want to remove the folder, change the destination folder with '-o' or '-n', use downloaded raw data from an external software... etc. Sleeping for a while to give you time to exit if you want, and then continuing..."
	secs=$((1 * 15))
	while [ $secs -gt 0 ]; do
		echo -ne "$secs\033[0K\r"
		sleep 1
		: $((secs--))
	done
fi
if [ -n "$options_file" ] && [ -n "$output_folder" ] && [ -n "$name" ] && [ "$dry_run" != "yes" ]; then
	copy_options_file_redacted "$options_file" "$output_folder/$name"
fi
if [ -z "$databases_function" ]; then
	databases_function="GO_Biological_Process_2025,GO_Molecular_Function_2025,GO_Cellular_Component_2025"
fi
if [ -z "$aligner" ]; then
	aligner="star"
fi
if [ -z "$aligner_index_cache" ]; then
	aligner_index_cache="yes"
fi
case "$aligner_index_cache" in
	yes|no) : ;;
	*) echo "Error: -Ac/-aligner_index_cache must be 'yes' or 'no'. You provided: $aligner_index_cache"; exit 1 ;;
esac
if [ -z "$cores_index" ]; then
	cores_index=$cores
fi
if [ -z "$clusterProfiler_full" ]; then
	clusterProfiler_full="no"
fi
if [ -z "$clusterProfiler_cores" ]; then
	clusterProfiler_cores=3
fi
if ! [[ "$clusterProfiler_cores" =~ ^[0-9]+$ ]] || [ "$clusterProfiler_cores" -lt 1 ]; then
	echo "Error: -cPc/-clusterProfiler_cores must be a positive integer. You provided: $clusterProfiler_cores"; exit 1
fi
if [ -z "$functional_enrichment_analyses" ]; then
	functional_enrichment_analyses="yes"
fi
if [ -z "$full_differential_analyses" ]; then
	full_differential_analyses="yes"
fi
if [ -z "$perform_volcano_venn" ]; then
	perform_volcano_venn="yes"
fi
if [ -z "$aPEAR_execution" ]; then
	aPEAR_execution="no"
fi
if [ -z "$time_course" ]; then
	time_course="no"
fi
if [ -z "$convert_tables_excel" ]; then
	convert_tables_excel="no"
fi
if [ -z "$time_course_fuzz" ]; then
	time_course_fuzz=0
fi
if [ -z "$time_course_std" ]; then
	time_course_std=1
fi
if [ -z "$clusterProfiler_method" ]; then
	clusterProfiler_method="fdr"
fi
if [ -z "$panther_method" ]; then
	panther_method="FDR"
fi
if [ -z "$differential_expr_soft" ]; then
	differential_expr_soft="edgeR"
fi
case "$differential_expr_soft" in
	edgeR|DESeq2|limma|wilcoxon) : ;;
	*) echo "Error: -Des/-differential_expr_software must be one of 'edgeR', 'DESeq2', 'limma' or 'wilcoxon'. You provided: $differential_expr_soft"; exit 1 ;;
esac
if [ -z "$edger_test" ]; then
	edger_test="ql"
fi
if [ "$edger_test" != "ql" ] && [ "$edger_test" != "exact" ]; then
	echo "Error: -eT/-edger_test must be 'ql' or 'exact'. You provided: $edger_test"; exit 1
fi
if [ -z "$edger_dispersion" ]; then
	edger_dispersion="estimatedisp"
fi
if [ "$edger_dispersion" != "estimatedisp" ] && [ "$edger_dispersion" != "classic" ]; then
	echo "Error: -eDp/-edger_dispersion must be 'estimatedisp' or 'classic'. You provided: $edger_dispersion"; exit 1
fi
if [ "$edger_dispersion" == "classic" ] && { [ "$edger_test" != "exact" ] || [ "$differential_expr_soft" != "edgeR" ]; }; then
	echo "Warning: -eDp/-edger_dispersion 'classic' only applies to the edgeR exactTest (-Des edgeR -eT exact), so this run does not use it"
fi
if [ -z "$lfc_threshold" ]; then
	lfc_threshold=0
fi
if ! [[ "$lfc_threshold" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
	echo "Error: -lfc/-lfc_threshold must be a non-negative number (a log2 fold change). You provided: $lfc_threshold"; exit 1
fi
if [ -z "$lfc_shrink" ]; then
	lfc_shrink="no"
fi
if [ -z "$fixed_bcv" ]; then
	fixed_bcv="none"
fi
if [ "$fixed_bcv" != "none" ]; then
	_bcv_defaults=0
	IFS=',' read -r -a _bcv_entries <<< "$fixed_bcv"
	for _bcv_entry in "${_bcv_entries[@]}"; do
		_bcv_entry=$(echo "$_bcv_entry" | xargs)
		[ -z "$_bcv_entry" ] && continue
		_bcv_value=${_bcv_entry##*=}
		if [[ "$_bcv_entry" == *=* ]] && ! [[ "${_bcv_entry%=*}" =~ ^.+_vs_.+$ ]]; then
			echo "Error: -bcv/-fixed_bcv entry '$_bcv_entry' should read <condition1>_vs_<condition2>=<BCV>, e.g. ctrl_vs_KO=0.1. You provided: $fixed_bcv"; exit 1
		fi
		if ! [[ "$_bcv_value" =~ ^[0-9]*[.]?[0-9]+$ ]] || ! awk -v b="$_bcv_value" 'BEGIN { exit !(b > 0) }'; then
			echo "Error: -bcv/-fixed_bcv must be 'none', a positive number (e.g. 0.1 or 0.4) or comma-separated <condition1>_vs_<condition2>=<BCV> entries. You provided: $fixed_bcv"; exit 1
		fi
		[[ "$_bcv_entry" != *=* ]] && _bcv_defaults=$((_bcv_defaults + 1))
	done
	if [ "$_bcv_defaults" -gt 1 ]; then
		echo "Error: -bcv/-fixed_bcv takes at most one value without a comparison name. You provided: $fixed_bcv"; exit 1
	fi
fi
export RGSE_EDGER_TEST="$edger_test" RGSE_EDGER_DISPERSION="$edger_dispersion" RGSE_LFC_THRESHOLD="$lfc_threshold" RGSE_LFC_SHRINK="$lfc_shrink" RGSE_FIXED_BCV="$fixed_bcv"
if [ -z "$clusterProfiler_gsea" ]; then
	clusterProfiler_gsea="yes"
fi
case "$clusterProfiler_gsea" in
	yes|no) : ;;
	*) echo "Error: -cPg/-clusterProfiler_gsea must be 'yes' or 'no'. You provided: $clusterProfiler_gsea"; exit 1 ;;
esac
clusterProfiler_pmcplot=${clusterProfiler_pmcplot:-no}
case "$clusterProfiler_pmcplot" in
	yes|no) : ;;
	*) echo "Error: -cPp/-clusterProfiler_pmcplot must be 'yes' or 'no'. You provided: $clusterProfiler_pmcplot"; exit 1 ;;
esac
clusterProfiler_GO_description=${clusterProfiler_GO_description:-no}
case "$clusterProfiler_GO_description" in
	yes|no) : ;;
	*) echo "Error: -cPd/-clusterProfiler_GO_description must be 'yes' or 'no'. You provided: $clusterProfiler_GO_description"; exit 1 ;;
esac
if [ -z "$report_images" ]; then
	report_images="folder"
fi
case "$report_images" in
	folder|embedded) : ;;
	*) echo "Error: -rA/-report_images must be 'folder' or 'embedded'. You provided: $report_images"; exit 1 ;;
esac
if [ -z "$expression_level_enrichment" ]; then
	expression_level_enrichment="no"
fi
case "$expression_level_enrichment" in
	yes|no|auto) : ;;
	*) echo "Error: -Ele/-expression_level_enrichment must be 'yes', 'no' or 'auto'. You provided: $expression_level_enrichment"; exit 1 ;;
esac
if [ -z "$design_formula" ]; then
	design_formula=""
fi
if [ -z "$design_contrasts" ]; then
	design_contrasts=""
fi
if [ -n "$design_formula" ] || [ -n "$design_contrasts" ]; then
	if [ -z "$design_formula" ] || [ -z "$design_contrasts" ]; then
		echo "Error: -Dfm/-design_formula and -Dcon/-design_contrasts have to be given together: the formula defines the model and the contrasts say which coefficients to compare."; exit 1
	fi
	if [[ "$design_formula" != "~"* ]]; then
		echo "Error: -Dfm/-design_formula must be an R formula starting with '~', e.g. '~ 0 + D1:D2'. You provided: $design_formula"; exit 1
	fi
	if ! echo "$design_contrasts" | tr ';' '\n' | grep -q '='; then
		echo "Error: every contrast in -Dcon/-design_contrasts must be 'name=expression', separated by ';'. You provided: $design_contrasts"; exit 1
	fi
	if [ "$differential_expr_soft" == "wilcoxon" ]; then
		echo "Error: -Dfm/-design_formula needs a model-based engine (edgeR, DESeq2 or limma); the Wilcoxon test cannot fit a custom model."; exit 1
	fi
	echo -e "\ndesign_formula=$design_formula\ndesign_contrasts=$design_contrasts\n"
fi
export RGSE_DESIGN_FORMULA="$design_formula" RGSE_DESIGN_CONTRASTS="$design_contrasts"
echo -e "\ndifferential_expr_soft=$differential_expr_soft (edger_test=$edger_test, edger_dispersion=$edger_dispersion, lfc_threshold=$lfc_threshold, lfc_shrink=$lfc_shrink, fixed_bcv=$fixed_bcv)\n"
if [ -z "$differential_expr_comparisons" ]; then
	differential_expr_comparisons="no"
fi
if [ -z "$target" ]; then
	target="no"
fi
if [ -z "$tidy_tmp_files" ]; then
	tidy_tmp_files="no"
fi
if [ -z "$tidy_report_files" ]; then
	tidy_report_files="yes"
fi
export tidy_report_files
if [ -z "$network_analyses" ]; then
	network_analyses="no"
fi
if [ -z "$bonobo" ]; then
	bonobo="no"
fi
export RGSE_BONOBO="$bonobo"
if [ -z "$wgcna_mode" ]; then
	wgcna_mode="all"
fi
if [ -z "$wgcna_max_genes" ]; then
	wgcna_max_genes=5000
fi
if ! [[ "$wgcna_max_genes" =~ ^[0-9]+$ ]]; then
	echo "Error: -Wg/-wgcna_max_genes must be a whole number (0 for all genes). You provided: $wgcna_max_genes"; exit 1
fi
export RGSE_WGCNA_MAX_GENES="$wgcna_max_genes"
if [ -z "$clusterProfiler_universe" ]; then
	clusterProfiler_universe="detected"
fi
if [ -z "$clusterProfiler_minGSSize" ]; then
	clusterProfiler_minGSSize=10
fi
if [ -z "$clusterProfiler_maxGSSize" ]; then
	clusterProfiler_maxGSSize=500
fi
if [ -z "$bed_mode" ]; then
	bed_mode="no"
fi
if [ -z "$pattern_to_remove" ]; then
	pattern_to_remove="none"
fi
if [ -z "$leave_out_samples" ]; then
	leave_out_samples="no"
fi
if [ -z "$end_step" ]; then
	end_step="none"
fi
### Info on the kraken2 decontamination step and databases:
if [ -z "$kraken2_confidence" ]; then
	kraken2_confidence="0"
fi
if [ -z "$compression_level" ]; then
	compression_level=6
fi
case "$compression_level" in
	[1-9]) : ;;
	*) echo "Error: -cG/-compression_level must be a number from 1 to 9. You provided: $compression_level"; exit 1 ;;
esac
if [ -z "$revigo_threshold_similarity" ]; then
	revigo_threshold_similarity=0.7
fi
if [ -z "$fastp_mode" ]; then
	fastp_mode="no"
fi
if [ -z "$fastp_adapter" ]; then
	fastp_adapter="no"
fi
if [ -z "$fastp_trimming" ]; then
	fastp_trimming="none"
fi
if [ -z "$fastp_extra_args" ]; then
	fastp_extra_args=""
fi
if [ -z "$auto_panther_log" ]; then
	auto_panther_log="no"
fi
if [ -z "$cores_reads_to_subsample" ]; then
	cores_reads_to_subsample=10
fi
if [ -z "$bam_mapq_threshold" ]; then
	bam_mapq_threshold=0
fi
if [ -z "$bam_exclude_flags" ]; then
	bam_exclude_flags=""
fi
if [ -z "$bam_require_flags" ]; then
	bam_require_flags=""
fi
if [ -z "$bam_dedup" ]; then
	bam_dedup="no"
fi
if [ -z "$bam_filter_pairs" ]; then
	bam_filter_pairs="yes"
fi
if [ -z "$spliced_alignment" ]; then
	spliced_alignment="auto"
fi
case "$spliced_alignment" in
	auto|yes|no) : ;;
	*) echo "Error: -Sa/-spliced_alignment must be 'auto', 'yes' or 'no'. You provided: $spliced_alignment"; exit 1 ;;
esac
if [ -z "$bam_custom_filter" ]; then
	bam_custom_filter=""
fi
if [ -z "$bam_normalization" ]; then
	bam_normalization="BPM"
fi
if [ -z "$bigwig_binsize" ]; then
	bigwig_binsize=10
fi
if ! [[ "$bigwig_binsize" =~ ^[0-9]+$ ]] || [ "$bigwig_binsize" -lt 1 ]; then
	echo "Error: -bs/-bigwig_binsize must be a positive integer number of bp. You provided: $bigwig_binsize"; exit 1
fi
if [ -z "$bigwig" ]; then
	bigwig="yes"
fi
if [[ "$bigwig" != "yes" && "$bigwig" != "no" ]]; then
	echo "Error: -bw/-bigwig must be 'yes' or 'no'. You provided: $bigwig"; exit 1
fi
if [ -z "$save_unaligned" ]; then
	save_unaligned="no"
fi
if [ -z "$featureCounts_extra_args" ]; then
	featureCounts_extra_args="-M -C -B -Q 10"
fi
if [ -z "$counts_custom_gene_filter" ]; then
	counts_custom_gene_filter=""
fi
if [ -z "$exploreDE" ]; then
	exploreDE=${exploreDE_se:-no}
fi
if [ -z "$splicing_option" ]; then
	splicing_option="no"
fi
if [ -z "$literature" ]; then
	literature="no"
fi
if [ -z "$literature_args" ]; then
	literature_args="--genes-per-sense 5 --papers-per-gene 5"
fi
if [ -z "$proteome_faa" ]; then
	proteome_faa=""
fi
if [ -z "$ortho_detection" ]; then
	ortho_detection="no"
fi
if [ -z "$ortho_human_proteome" ]; then
	ortho_human_proteome=""
fi
if [ -z "$ortho_detection_args" ]; then
	ortho_detection_args="--sensitivity-mode fast"
fi
if [ -z "$encode_regulatory" ]; then
	encode_regulatory="no"
fi
if [ -z "$encode_args" ]; then
	encode_args="--genes-per-sense 25 --biosample K562"
fi
if [ "$ortho_detection" != "no" ]; then
	case "$ortho_detection" in
		DIAMOND_RBH|DIAMOND_BH|RBH|BH) : ;;
		*) echo "Error: -od/-ortho_detection must be 'no' or one of 'DIAMOND_RBH', 'DIAMOND_BH', 'RBH', 'BH'. You provided: $ortho_detection"; exit 1 ;;
	esac
	if [ -z "$proteome_faa" ]; then
		echo "Error: -od/-ortho_detection '$ortho_detection' needs a protein FASTA of the analysed organism in -faa/-proteome_faa."; exit 1
	fi
	if [ ! -f "$proteome_faa" ]; then
		echo "Error: the protein FASTA given in -faa/-proteome_faa does not exist: $proteome_faa"; exit 1
	fi
	if [ ! -z "$ortho_human_proteome" ] && [ ! -f "$ortho_human_proteome" ]; then
		echo "Error: the human proteome given in -odH/-ortho_human_proteome does not exist: $ortho_human_proteome"; exit 1
	fi
	echo -e "\northo_detection=$ortho_detection (proteome: $proteome_faa, args: $ortho_detection_args)\n"
fi
if [ "$encode_regulatory" != "no" ]; then echo -e "\nencode_regulatory=$encode_regulatory (args: $encode_args)\n"; fi
if [ -z "$tf_activity" ]; then
	tf_activity="no"
fi
case "$tf_activity" in
	yes|no) : ;;
	*) echo "Error: -tfa/-tf_activity must be 'yes' or 'no'. You provided: $tf_activity"; exit 1 ;;
esac
if [ -z "$rrna_qc_databases" ]; then
	rrna_qc_databases=""
fi
if [ -z "$rrna_qc_min_score" ]; then
	rrna_qc_min_score="-20"
fi
if [ ! -z "$aligner_extra_args" ]; then
	echo "Error: 'aligner_extra_args' (-Ae) no longer exists, because a single option could not hold presets valid for only one aligner. Please use 'hisat2_extra_args' (-Ah), 'star_extra_args' (-As) or 'kallisto_extra_args' (-Ak) instead, depending on the aligner set in '-A'."; exit 1
fi
if [ ! -z "$hisat2_extra_args" ]; then echo -e "\nhisat2_extra_args=$hisat2_extra_args\n"; fi
if [ ! -z "$star_extra_args" ]; then echo -e "\nstar_extra_args=$star_extra_args\n"; fi
if [ ! -z "$kallisto_extra_args" ]; then echo -e "\nkallisto_extra_args=$kallisto_extra_args\n"; fi

# MultiQC AI annotation: activated only when an LLM endpoint is provided (no
# defaults => standard MultiQC). When active, export the env vars the wrapper
# (scripts/multiqc_ai.py, on PATH) reads; these propagate to the miARma perl
# child and its system() MultiQC call, which branches on $LLM_ENDPOINT. api_key
# and args get sensible fallbacks so the minimal opt-in (just -llm_endpoint) works.
# AI selection: $ai_insights chooses WHICH AI annotations to generate, as a
# comma-separated list of multiqc/design/counts/dge/enrichment, or 'all' (default
# = all five), or 'no' to disable everything ('yes' == 'all' for back-compat).
# Parse it into per-type flags BEFORE the endpoint block, since MultiQC AI gates
# on them.
if [ -z "$ai_insights" ]; then
	ai_insights="all"
fi
ai_sel=$(echo "$ai_insights" | tr 'A-Z' 'a-z' | tr -d ' ')
ai_do_metadata=0; ai_do_multiqc=0; ai_do_qualimap=0; ai_do_qc_pdf=0; ai_do_design=0; ai_do_counts=0; ai_do_dge=0; ai_do_enrichment=0; ai_do_literature=0
case ",$ai_sel," in
	*,no,*|*,none,*) : ;;
	*)
		if [[ ",$ai_sel," == *,all,* || ",$ai_sel," == *,yes,* ]]; then
			ai_do_metadata=1; ai_do_multiqc=1; ai_do_qualimap=1; ai_do_qc_pdf=1; ai_do_design=1; ai_do_counts=1; ai_do_dge=1; ai_do_enrichment=1; ai_do_literature=1
		else
			[[ ",$ai_sel," == *,metadata,* || ",$ai_sel," == *,meta,* ]] && ai_do_metadata=1
			[[ ",$ai_sel," == *,multiqc,* || ",$ai_sel," == *,qc,* ]] && ai_do_multiqc=1
			[[ ",$ai_sel," == *,qualimap,* ]] && ai_do_qualimap=1
			[[ ",$ai_sel," == *,qc_pdf,* || ",$ai_sel," == *,pdf,* ]] && ai_do_qc_pdf=1
			[[ ",$ai_sel," == *,design,* ]] && ai_do_design=1
			[[ ",$ai_sel," == *,counts,* || ",$ai_sel," == *,count,* ]] && ai_do_counts=1
			[[ ",$ai_sel," == *,dge,* || ",$ai_sel," == *,deg,* ]] && ai_do_dge=1
			[[ ",$ai_sel," == *,enrichment,* || ",$ai_sel," == *,enrich,* ]] && ai_do_enrichment=1
			[[ ",$ai_sel," == *,literature,* || ",$ai_sel," == *,lit,* ]] && ai_do_literature=1
		fi ;;
esac

if [ -n "$llm_endpoint" ]; then
	export LLM_ENDPOINT="$llm_endpoint"
	[ -n "$llm_model" ]          && export LLM_MODEL="$llm_model"
	export LLM_API_KEY="${llm_api_key:-dummy}"
	[ -n "$llm_context_window" ] && export LLM_CONTEXT_WINDOW="$llm_context_window"
	export ai_do_metadata ai_do_qualimap ai_do_qc_pdf ai_do_design ai_do_counts ai_do_dge ai_do_enrichment ai_do_multiqc ai_do_literature
	export RGSE_DO_METADATA=$ai_do_metadata
	export RGSE_DO_QUALIMAP=$ai_do_qualimap
	export RGSE_DO_QC_PDF=$ai_do_qc_pdf
	if [ "$ai_do_multiqc" = 1 ]; then
		export RGSE_DO_MULTIQC=1
		export MULTIQC_AI_ARGS="${multiqc_ai_args:---per-section --builtin}"
	fi

	ai_active_list=()
	[ "$ai_do_metadata" = 1 ]   && ai_active_list+=("metadata")
	[ "$ai_do_multiqc" = 1 ]    && ai_active_list+=("multiqc")
	[ "$ai_do_qualimap" = 1 ]   && ai_active_list+=("qualimap")
	[ "$ai_do_qc_pdf" = 1 ]     && ai_active_list+=("qc_pdf")
	[ "$ai_do_design" = 1 ]     && ai_active_list+=("design")
	[ "$ai_do_counts" = 1 ]     && ai_active_list+=("counts")
	[ "$ai_do_dge" = 1 ]        && ai_active_list+=("dge")
	[ "$ai_do_enrichment" = 1 ] && ai_active_list+=("enrichment")
	[ "$ai_do_literature" = 1 ] && ai_active_list+=("literature")

	if [ ${#ai_active_list[@]} -gt 0 ]; then
		active_str=$(IFS=, ; echo "${ai_active_list[*]}")
		echo -e "\nAI annotations & insights ENABLED (model=${llm_model:-<unset>}; active options: $active_str; endpoint kept out of logs and scrubbed from reports)\n"
	fi
fi

if [ -z "$input_filter_regex" ]; then
	input_filter_regex=""
fi
if [ -z "$input_filter_regex_exclude" ]; then
	input_filter_regex_exclude=""
fi
if [ -z "$repair_pairs" ]; then
	repair_pairs="auto"
fi
case "$repair_pairs" in
	auto|yes|no) : ;;
	*) echo "Error: -Rpair/-repair_pairs must be 'auto', 'yes' or 'no'. You provided: $repair_pairs"; exit 1 ;;
esac
if [ -z "$alignment_removal" ]; then
	alignment_removal=""
fi
echo -e "\nsplicing_option=$splicing_option\n"
if [ "$literature" != "no" ]; then echo -e "\nliterature=$literature (args: $literature_args)\n"; fi

seqs_location=$output_folder/$name/raw_reads

# Rename a few:
organism_argument=$organism
number_reads=$number_reads_to_subsample
perform_differential_analyses=$full_differential_analyses
if [ ! -z "$debug_module" ]; then
	if [ ! -z "$debug_step" ] && [ "$debug_step" != "$debug_module" ]; then
		echo -e "\nWARNING: 'debug_step: $debug_step' in the YAML and '-Dm $debug_module' on the command line disagree. Using the command-line value ($debug_module).\n"
	fi
	debug_step=$debug_module
fi
if [ -z "$debug_step" ]; then
	debug_step="all"
fi
debug_module=$debug_step
minstd=$time_course_std
mestimate=$time_course_fuzz
rev_thr=$revigo_threshold_similarity
indexthreads=$cores_index

if [ ! -z "$kraken2_databases" ]; then
	echo -e "\nPLEASE note some local databases for the decontamination step (kraken2-based) are needed"
	echo -e "These databases may be large, so please be aware that the RAM usage may reach hundreds of GBs. Rerun without the -Dk parameter to skip decontamination if not acceptable"
	echo -e "reanalyzerGSE is now going to check or give you instructions so the databases are downloaded and placed in the corresponding folders"
	IFS=',' read -r -a k2_db_array <<< "$kraken2_databases"
	for k2_db in "${k2_db_array[@]}"; do
		if [ "$(find -L $k2_db -name hash.k2d 2>/dev/null | wc -l)" -gt 0 ]; then
			echo -e "\nGood, Kraken2 database found in $k2_db\n"
		else
			echo -e "\nERROR: Kraken2 database not found in $k2_db (missing hash.k2d)"
			echo -e "\nTo download ready-to-use databases: https://benlangmead.github.io/aws-indexes/k2"
			echo -e "\nTo build your own database with k2, example commands:"
			echo -e "  mkdir -p $k2_db && cd $k2_db && cores=64"
			echo -e "  k2 download-taxonomy --threads \$cores --db $k2_db &"
			echo -e "  k2 download-library archaea --threads \$cores --db $k2_db &"
			echo -e "  k2 download-library viral --threads \$cores --db $k2_db &"
			echo -e "  k2 download-library plasmid --threads \$cores --db $k2_db &"
			echo -e "  k2 download-library bacteria --threads \$cores --db $k2_db & # ~150GB download"
			echo -e "  k2 download-library fungi --threads \$cores --db $k2_db &"
			echo -e "  k2 download-library UniVec_Core --threads \$cores --db $k2_db &"
			echo -e "  # k2 download-library nt --threads \$cores --db $k2_db & # Huge (~450GB), requires ~1TB to build"
			echo -e "  # k2 add-to-library custom.fa --threads \$cores --db $k2_db # For custom sequences"
			echo -e "  k2 build --threads \$cores --db $k2_db # ~5h, ~75GB RAM for standard; ~24h, ~500GB for nt"
			echo -e "  k2 inspect --db $k2_db --threads \$cores > ${k2_db}_k2_inspect.txt"
			echo -e "  k2 clean --db $k2_db # Remove downloaded seqs, keep only DB files (saves space)"
			echo -e "\nAlternatively, download the recommended core_nt or gtdb databases from the link above."
			echo -e "Exiting..."
			exit 1
		fi
	done
	echo -e "Confidence scores to be used: $kraken2_confidence"
	echo -e "Note: reanalyzerGSE now uses k2 daemon mode for fast classification. The old -K/Kraken2_fast option is deprecated."
fi
if [ ! -z "$sortmerna_databases" ]; then
	echo -e "\nPLEASE note some local databases for the step of rRNA removal (sortmerna-based) are needed"
	echo -e "reanalyzerGSE is now going to check or give you instructions so the databases are downloaded and placed in the corresponding folders"
	if [[ -f $sortmerna_databases ]]; then
		echo -e "\nGood, apparently the required database for decontamination based on rRNA removal have been found in "$sortmerna_databases"\n"
	else
		echo -e "\nThe databases for sortmerna have to be downloaded. The software will exit until the following steps are performed. Please note 'wget' may not complete the download and then uncompressing would give errors. You would need to remove any incomplete file and restart download"
		echo -e "The databases have to be downloaded by the user executing: mkdir -p $(dirname $sortmerna_databases) && cd $(dirname $sortmerna_databases) && wget https://github.com/sortmerna/sortmerna/releases/download/v8.0.0/smr_v6.0.2_sensitive_db.fasta.gz && gunzip smr_v6.0.2_sensitive_db.fasta.gz"
		echo -e "That is the sensitive database. The same release also offers smr_v6.0.2_default_db and smr_v6.0.2_fast_db if you prefer one of those"
		exit 1
	fi
fi

### Handle TMPDIR, problematic in some systems or with some runs
if [ -z "$TMPDIR_arg" ]; then
	export TMPDIR=$output_folder/$name/miARma_out0/tmpdir; [ "$dry_run" == "yes" ] || mkdir -p $TMPDIR
	echo -e "\nTMPDIR changed to $TMPDIR\n"
elif [ "$TMPDIR_arg" == "system" ]; then
	echo -e "\nTMPDIR used is $TMPDIR\n"
else
	export TMPDIR=$TMPDIR_arg; [ "$dry_run" == "yes" ] || mkdir -p $TMPDIR
	echo -e "\nTMPDIR changed to $TMPDIR\n"
fi
if [ -z "$nfs_lock_workaround" ]; then
	nfs_lock_workaround="no"
fi
if [ "$nfs_lock_workaround" != "no" ] && [ "$nfs_lock_workaround" != "yes" ]; then
	echo "Error: -nfsL/-nfs_lock_workaround must be 'yes' or 'no'. You provided: $nfs_lock_workaround"; exit 1
fi
export RGSE_NFS_LOCK_WORKAROUND="$nfs_lock_workaround"
