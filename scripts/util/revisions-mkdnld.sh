#!/usr/bin/env bash

# Makes a download file for the SRA accessions in doc/info/a8-carriers-sra.txt
while IFS=$'\t' read -r line sample role source rtype reads assyst panid notes; do

    if [[ "$source" == "sra" ]]; then
        info="$(
            curl -fsS \
            --retry 5 \
            "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${reads}&result=read_run&fields=fastq_ftp,fastq_md5&format=tsv" | \
            tail -n 1 | cut -f 2
        )"
        echo "$info"

    fi

done < doc/info/a8-carriers-sra.txt > doc/info/a8-carriers-urls.txt
