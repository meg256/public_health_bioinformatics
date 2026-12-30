version 1.0

task tbseq_coverage {
  meta {
    description: "Genome, amplicon and gene coverage metrics"
  }
  input {
    File bam
    File bai
    String samplename
    File? amplicon_bed # e.g. TB-seq schemes/TB.insert.bed
    File? gene_bed # BED of genes/regions of interest (e.g. resistance genes); 4th column = name
    Float subsample_fraction = 1.0
    Int min_mapping_quality = 60
    Int min_base_quality = 13
    Int min_depth = 10
    Int cpu = 2
    Int memory = 8
    Int disk_size = 100
    String docker = "staphb/ivar:1.4.2"
  }
  command <<<
    set -euo pipefail

    if awk -v f=~{subsample_fraction} 'BEGIN {exit !(f < 1.0)}'; then
      samtools view -b -s ~{subsample_fraction} -o input.bam ~{bam}
      samtools index input.bam
    else
      ln -s ~{bam} input.bam
      ln -s ~{bai} input.bam.bai
    fi

    # genome coverage summary (single-contig reference)
    samtools coverage -d 0 -q ~{min_mapping_quality} -Q ~{min_base_quality} input.bam > ~{samplename}.coverage.tsv
    awk -F'\t' 'NR == 2 {
        print $4 > "NUM_READS"; print $5 > "COVERED_BASES"; print $6 > "PCT_COVERAGE";
        print $7 > "MEAN_DEPTH"; print $8 > "MEAN_BASEQ"; print $9 > "MEAN_MAPQ" }' ~{samplename}.coverage.tsv

    # per-position depth -> median depth and breadth at depth thresholds
    samtools depth -a -q ~{min_base_quality} -Q ~{min_mapping_quality} input.bam | cut -f 3 > depth.txt
    sort -n depth.txt | awk '{a[NR] = $1} END {
        if (NR == 0) {print 0; exit}
        if (NR % 2) print a[(NR + 1) / 2]; else print (a[NR / 2] + a[NR / 2 + 1]) / 2 }' > MEDIAN_DEPTH
    awk -v d=~{min_depth} '{n++; if ($1 >= d) k++; if ($1 >= 20) k20++; if ($1 >= 1) k1++}
        END {
          printf "%.2f\n", (n ? 100 * k / n : 0) > "PCT_GENOME_MIN_DEPTH"
          printf "%.2f\n", (n ? 100 * k20 / n : 0) > "PCT_GENOME_20X"
          printf "%.2f\n", (n ? 100 * k1 / n : 0) > "PCT_GENOME_1X" }' depth.txt

    # per-amplicon mean depth (samtools bedcov sums depth per region)
    echo -e "amplicon\tstart\tend\tlength\tmean_depth" > ~{samplename}.amplicon_depth.tsv
    echo "0" > AMPLICONS_TOTAL; echo "0" > AMPLICONS_PASSING
    if [ -n "~{amplicon_bed}" ]; then
      ref_chrom=$(samtools view -H input.bam | awk -F'\t' '$1=="@SQ" {sub("SN:", "", $2); print $2; exit}')
      awk -v c="$ref_chrom" 'BEGIN {OFS = "\t"} /^#/ || NF < 3 {next} {$1 = c; print}' ~{amplicon_bed} > amplicons.bed
      samtools bedcov -Q ~{min_mapping_quality} amplicons.bed input.bam \
        | awk 'BEGIN {OFS = "\t"} {len = $3 - $2; name = (NF >= 5 ? $4 : $1 ":" $2 "-" $3);
               printf "%s\t%s\t%s\t%d\t%.2f\n", name, $2, $3, len, (len > 0 ? $NF / len : 0)}' \
        >> ~{samplename}.amplicon_depth.tsv
      awk 'NR > 1' ~{samplename}.amplicon_depth.tsv | wc -l > AMPLICONS_TOTAL
      awk -v d=~{min_depth} 'NR > 1 && $5 >= d' ~{samplename}.amplicon_depth.tsv | wc -l > AMPLICONS_PASSING
    fi

    # per-gene mean depth and breadth at min_depth
    echo -e "sample\tgene\tstart\tend\tlength\tmean_depth\tpct_bases_min_depth" > ~{samplename}.gene_depth.tsv
    if [ -n "~{gene_bed}" ]; then
      ref_chrom=$(samtools view -H input.bam | awk -F'\t' '$1=="@SQ" {sub("SN:", "", $2); print $2; exit}')
      awk -v c="$ref_chrom" 'BEGIN {OFS = "\t"} /^#/ || NF < 3 {next} {$1 = c; print}' ~{gene_bed} > genes.bed
      while IFS=$'\t' read -r chrom start end name rest; do
        samtools depth -a -r "${chrom}:$((start + 1))-${end}" -q ~{min_base_quality} -Q ~{min_mapping_quality} input.bam \
          | awk -v s=~{samplename} -v g="${name:-${chrom}:${start}-${end}}" -v st="$start" -v en="$end" -v d=~{min_depth} \
              'BEGIN {OFS = "\t"} {n++; sum += $3; if ($3 >= d) k++}
               END {len = en - st; printf "%s\t%s\t%s\t%s\t%d\t%.2f\t%.2f\n", s, g, st, en, len, (len ? sum / len : 0), (len ? 100 * k / len : 0)}'
      done < genes.bed >> ~{samplename}.gene_depth.tsv
    fi
  >>>
  output {
    File coverage_tsv = "~{samplename}.coverage.tsv"
    File amplicon_depth_tsv = "~{samplename}.amplicon_depth.tsv"
    File gene_depth_tsv = "~{samplename}.gene_depth.tsv"
    Int coverage_num_reads = read_int("NUM_READS")
    Int covered_bases = read_int("COVERED_BASES")
    Float pct_genome_covered = read_float("PCT_COVERAGE")
    Float mean_depth = read_float("MEAN_DEPTH")
    Float median_depth = read_float("MEDIAN_DEPTH")
    Float mean_base_quality = read_float("MEAN_BASEQ")
    Float mean_mapping_quality = read_float("MEAN_MAPQ")
    Float pct_genome_min_depth = read_float("PCT_GENOME_MIN_DEPTH")
    Float pct_genome_20x = read_float("PCT_GENOME_20X")
    Int amplicons_total = read_int("AMPLICONS_TOTAL")
    Int amplicons_passing_min_depth = read_int("AMPLICONS_PASSING")
  }
  runtime {
    docker: docker
    memory: memory + " GB"
    cpu: cpu
    disks: "local-disk " + disk_size + " SSD"
    disk: disk_size + " GB"
    preemptible: 0
    maxRetries: 1
  }
}
