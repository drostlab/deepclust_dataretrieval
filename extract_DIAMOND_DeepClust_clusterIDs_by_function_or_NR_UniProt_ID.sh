#!/usr/bin/env bash

if [ "$#" -ne 8 ]; then
    echo "Usage: $0 -p <pattern> -k <key {cluster_rep ,nr_id, nr_header, uniprot_id, uniprot_header uniprot_keyword}> -o <output_file_prefix> -i <function_index_file>"
    exit 1
fi

while getopts p:k:o:i: flag
do
    case "${flag}" in
        p) pattern=${OPTARG};;
        k) key=${OPTARG};;
        o) out_file=${OPTARG};;
        i) function_index=${OPTARG};;
    esac
done

# Validation: check if the key is in the allowed list
case "$key" in
    cluster_rep|nr_id|nr_header|uniprot_id|uniprot_header|uniprot_keyword)
        echo "✅ Accepted key: $key"
        ;;
    *)
        echo "❌ Error: Invalid key value '$key'"
        echo "Allowed values (case-sensative): cluster_rep ,nr_id, nr_header, uniprot_id, uniprot_header, uniprot_keyword"
        exit 1
        ;;
esac

echo "Pattern: '$pattern'";
echo "Key: '$key'";
echo "Output file prfix: $out_file";
echo "Function_Index: $function_index";

duckdb -c "COPY (SELECT * FROM read_csv_auto('$function_index', delim='\t') WHERE $key ILIKE '%$pattern%') TO '$out_file.tsv' (DELIMITER '\t');";
awk -F "\t" 'NR > 1 {print $1}' $out_file.tsv > $out_file.id.txt

clusters_found=$(wc -l < $out_file.id.txt)
echo "Found $clusters_found DIAMOND-DeepClust clusters with $key pattern '$pattern' --> Clusters IDs written to: '$out_file.id.txt'; summary table written to: $out_file.tsv";
 
