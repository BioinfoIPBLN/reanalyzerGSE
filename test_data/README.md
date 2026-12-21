## Quick start / Minimal examples

## Analysis of local data:

This is a case example of a mouse transcriptomic dataset, analyzed in a machine with 12 cores and 32GB RAM available. The 4 samples are processed in parallel and the genes Rpl4 and Krt14 are highlighted in various plots.
It may depend on the machine, but the analyses should take ~30 min (reference genome indexing will take ~20 min).

Using the Apptainer image:

```
# wget -q https://github.com/BioinfoIPBLN/reanalyzerGSE/releases/latest/download/reanalyzerGSE.sif -O reanalyzerGSE.sif # Download the Apptainer image or use the one you created (see Installation instructions in main README)
wget -q https://github.com/BioinfoIPBLN/reanalyzerGSE/releases/latest/download/test_data.tar -O test_data.tar && tar xf test_data.tar && rm test_data.tar # Download the test reads (seqs/) and the YAML files of the release

wget -q https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/GRCm39.primary_assembly.genome.fa.gz # Download reference genome
wget -q https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.primary_assembly.basic.annotation.gtf.gz # Download reference genome annotation
gzip -d *.gz # To uncompress the references

# Make sure to double check all directories and options in the template yaml file are ok, you may also need to use --bind or advanced apptainer options depending on your system
apptainer exec --bind $PWD:/data reanalyzerGSE.sif reanalyzerGSE.sh -options options_test.yaml 2>&1 | tee -a out_test.log
```

## Reanalysis of a GEO dataset:

This is a case example of the mouse transcriptomic dataset GSE118451, analyzed in a machine with 12 cores and 32GB RAM available. The 6 samples are processed in parallel and the genes Rpl4 and Krt14 are highlighted in various plots.

Using the Apptainer image:

```
# wget -q https://github.com/BioinfoIPBLN/reanalyzerGSE/releases/latest/download/reanalyzerGSE.sif -O reanalyzerGSE.sif # Download the Apptainer image or use the one you created (see Installation instructions in main README)
wget -q https://github.com/BioinfoIPBLN/reanalyzerGSE/releases/latest/download/test_data.tar -O test_data.tar && tar xf test_data.tar options_test_GEO.yaml && rm test_data.tar # Get the YAML file of the release

wget -q https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/GRCm39.primary_assembly.genome.fa.gz # Download reference genome
wget -q https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.primary_assembly.basic.annotation.gtf.gz # Download reference genome annotation
gzip -d *.gz # To uncompress the references

# Make sure to double check all directories and options in the template yaml file are ok, you may also need to use --bind or advanced apptainer options depending on your system
apptainer exec --bind $PWD:/data reanalyzerGSE.sif reanalyzerGSE.sh -options options_test_GEO.yaml 2>&1 | tee -a out_test_GEO.log
```
