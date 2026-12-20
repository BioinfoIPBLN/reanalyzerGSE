#!/bin/bash
file=$1
dest=$2
number_parallel=$3 
cores=$4
compression_level=${5:-6}

total_lines=$(cat $1 | wc -l)
echo -e "\nProcessing and downloading with fastq-dl $total_lines files\n"

# Make sure cores get distributed:
if [ $number_parallel -le $cores ]; then
	cores_parallel=$((cores / number_parallel))
else
	number_parallel=$cores
	cores_parallel=$((cores / number_parallel))
fi

#echo -e "\nUsing parallel blocks of $number_parallel files with $cores_parallel cores each and $compression_level compression level\n"
echo -e "\nUsing parallel blocks of $number_parallel files with $cores_parallel cores\n"


# Processing:
cd $dest

parallel --verbose --joblog $dest/../download_sra_fq_log_parallel.txt -j $number_parallel fastq-dl --accession {} --cpus $cores_parallel --silent --force --max-attempts 10 --gzip-level $compression_level ::: $(cat $file)
if [ $? -ne 0 ]; then
	echo -e "\nWARNING: some accessions failed to download (a non-zero Exitval in $dest/../download_sra_fq_log_parallel.txt marks each); the pipeline retries the missing ones.\n" >&2
fi

# Extract library_layout by column name
layout=$(awk -F'\t' 'NR==1 { for(i=1;i<=NF;i++) if($i=="library_layout") col=i } NR>1 && col { print $col }' fastq-run-info.tsv 2>/dev/null | head -1)
if [ -n "$layout" ]; then
	echo "$layout" > $(dirname $file)/library_layout_info.txt
elif [ ! -s "$(dirname $file)/library_layout_info.txt" ]; then
	echo -e "\nWARNING: the library layout could not be read from fastq-run-info.tsv and no library_layout_info.txt exists yet.\n" >&2
fi

rm -f fastq-run* sracha-stats.jsonl .sracha-done-*



