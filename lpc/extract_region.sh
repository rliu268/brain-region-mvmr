#!/bin/bash
# usage: bash extract_region.sh QTD000181 hippocampus [max_windows]
module load htslib/1.21
D=$1; R=$2; N=${3:-100000}
PTHR=${PTHR:-1e-4}
U=https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/$D/$D.all.tsv.gz
mkdir -p out
{
  printf 'inst\tgene\tpos38\tref\talt\tmaf\tp\tbeta\tse\tan\trsid\n'
  head -n "$N" data/iv_hg38.bed | while read c s e snp; do
    ch=${c#chr}; lo=$((e-200000)); [ "$lo" -lt 1 ] && lo=1; hi=$((e+200000))
    tabix "$U" "$ch:$lo-$hi" | awk -F'\t' -v snp="$snp" -v thr="$PTHR" '
      $9=="NA" || $10=="NA" || $11=="NA" { next }
      { g=$1; buf[g]=buf[g] snp "\t" $1 "\t" $3 "\t" $4 "\t" $5 "\t" $8 "\t" $9 "\t" $10 "\t" $11 "\t" $14 "\t" $19 "\n"
        if (!(g in mp) || $9+0 < mp[g]) mp[g]=$9+0 }
      END { for (g in mp) if (mp[g] < thr+0) printf "%s", buf[g] }'
  done
} | gzip > "out/${R}.window_stats.tsv.gz"
echo "done: out/${R}.window_stats.tsv.gz"
