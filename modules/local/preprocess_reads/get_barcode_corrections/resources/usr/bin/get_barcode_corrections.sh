#!/bin/bash

## this is ONLY necessary for STARsolo Unmapped reads fastq output
## whitelists are taken from the 3rd argument (comma-separated, from the samplesheet) if given; otherwise each one is
## looked up by file name in $WHITELISTS_DIR (the whitelists bundled in the container image) first, since the absolute
## path recorded in Log.out is usually not visible inside this container; the recorded path is only a fallback.
## one whitelist: 1-mismatch correction with bowtie2; several (one per barcode part, e.g. inDrop): match_barcode_parts.pl
## if there is no whitelist (soloCBwhitelist None), correction is skipped

STARSOLO_DIR=$1
CPUS=${2:-1}
WL_OVERRIDE=${3:-}
WHITELISTS_DIR=${WHITELISTS_DIR:-/opt/whitelists}
UNCORR=Unmapped_filt_uncorr.R1.fastq

if [[ $STARSOLO_DIR == "" ]]
then
	>&2 echo "Usage: [WHITELISTS_DIR=<dir with whitelists>] ./get_barcode_corrections.sh <starsolo_dir> [cpus] [whitelist1,whitelist2,..]"
	exit 1
fi

skip_correction () {
	echo "get_barcode_corrections.sh: $1; barcodes will NOT be corrected.."
	: > barcodes_vs_whitelist.tsv
	: > barcode_bowtie2.log
	[[ -e barcodes_to_correct.fa ]] || : > barcodes_to_correct.fa
	[[ -e cb_whitelist.fa ]] || : > cb_whitelist.fa
	exit 0
}

echo -e "get_barcode_corrections.sh: generating a FASTA file from unique cellular barcodes that need to be corrected against the whitelist.."
awk 'NR%4==1' $UNCORR | perl -ne '@t=split/_/; print "$t[-2]\n"' | sort | uniq | awk '{print ">"$1; print $1}' > barcodes_to_correct.fa
[[ -s barcodes_to_correct.fa ]] || skip_correction "no reads with barcodes found"

if [[ -n $WL_OVERRIDE ]]
then
	IFS=',' read -ra WLS <<< "$WL_OVERRIDE"
	echo "get_barcode_corrections.sh: using whitelist(s) ${WLS[*]} from the samplesheet .."
else
	WL_FIELDS=`grep -E "^\s*soloCBwhitelist\s" $STARSOLO_DIR/Log.out | grep RE-DEFINED | head -n1 | sed 's/~RE-DEFINED.*//' | awk '{$1=""; print}'`
	read -ra WLS <<< "$WL_FIELDS"
	[[ ${#WLS[@]} -ge 1 && ${WLS[0]} != "None" ]] || skip_correction "no whitelist (soloCBwhitelist) was used by STARsolo"
	echo "get_barcode_corrections.sh: found whitelist(s) ${WLS[*]} in Log.out .."
	for i in "${!WLS[@]}"
	do
		if [[ -s $WHITELISTS_DIR/$(basename ${WLS[$i]}) ]]
		then
			WLS[$i]=$WHITELISTS_DIR/$(basename ${WLS[$i]})
		fi
	done
fi
for WL in "${WLS[@]}"
do
	if [[ ! -s $WL ]]
	then
		>&2 echo "get_barcode_corrections.sh: ERROR - whitelist $(basename $WL) was found neither in $WHITELISTS_DIR nor at $WL! Give it in the samplesheet whitelist column."
		exit 1
	fi
done

if [[ ${#WLS[@]} -gt 1 ]]
then
	echo -e "get_barcode_corrections.sh: matching ${#WLS[@]}-part barcodes to one whitelist per part .."
	match_barcode_parts.pl barcodes_to_correct.fa "${WLS[@]}" > barcodes_vs_whitelist.tsv 2> barcode_bowtie2.log
	cat barcode_bowtie2.log
	: > cb_whitelist.fa
	exit 0
fi

WL=${WLS[0]}
CBLEN=$(awk 'NR==2 {print length($1); exit}' barcodes_to_correct.fa)
echo "get_barcode_corrections.sh: cell barcode length is $CBLEN bp; making a fasta file from whitelist $WL .."
gzip -dcf $WL | awk '{print ">"$1; print $1}' > cb_whitelist.fa
bowtie2-build --threads $CPUS cb_whitelist.fa cb_whitelist &> /dev/null

echo -e "get_barcode_corrections.sh: mapping barcodes to the whitelist .."
bowtie2 -af -p$CPUS --no-hd --very-sensitive -U barcodes_to_correct.fa -x cb_whitelist > barcodes_vs_whitelist.sam 2> barcode_bowtie2.log
CBLEN=$CBLEN perl -ne '@t=split/\t/; print "$t[0]\t$t[2]\t$1\n" if ($t[5] eq "$ENV{CBLEN}M" && ($t[1] == 0 || $t[1] == 256) && m/\tNM:i:([0,1])\t/)' barcodes_vs_whitelist.sam > barcodes_vs_whitelist.tsv
rm barcodes_vs_whitelist.sam cb_whitelist*.bt2
