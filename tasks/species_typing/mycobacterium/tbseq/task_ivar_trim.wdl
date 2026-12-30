version 1.0

task ivar_trim {
  meta {
    description: "Primer clipping and quality trimming with iVar trim"
  }
  input {
    File aligned_bam
    String samplename
    File primer_bed
    # iVar defaults reproduce the TB-seq settings: -q 20 -s 4 and minimum length = 50% of mean read length
    Int min_quality = 20
    Int sliding_window = 4
    Int? min_length
    Int primer_offset = 0
    Boolean keep_reads_without_primers = true # iVar -e, as in TB-seq
    Int cpu = 4
    Int memory = 8
    Int disk_size = 100
    String docker = "staphb/ivar:1.4.2"
  }
  command <<<
    set -euo pipefail
    ivar version | sed -n 1p | sed 's/iVar version //' | tee IVAR_VERSION

    # PrimalScheme BEDs name the chromosome "Reference"; rename it to the BAM's reference name.
    # Only valid for a single-sequence reference such as H37Rv.
    ref_chrom=$(samtools view -H ~{aligned_bam} | awk -F'\t' '$1=="@SQ" {sub("SN:", "", $2); print $2; exit}')
    awk -v c="$ref_chrom" 'BEGIN {OFS="\t"} /^#/ || NF < 3 {next} {$1 = c; print}' ~{primer_bed} > primers.bed
    echo "primers in BED: $(wc -l < primers.bed)"

    ivar trim \
      -i ~{aligned_bam} \
      -b primers.bed \
      -p ~{samplename}.itrim \
      -q ~{min_quality} \
      -s ~{sliding_window} \
      -x ~{primer_offset} \
      ~{"-m " + min_length} \
      ~{true="-e" false="" keep_reads_without_primers} \
      > ~{samplename}.ivar_trim.log 2>&1

    samtools sort -@ ~{cpu} -o ~{samplename}.itrim.sorted.bam ~{samplename}.itrim.bam
    samtools index ~{samplename}.itrim.sorted.bam
    rm ~{samplename}.itrim.bam

    # summary metrics from the iVar log
    grep -oE 'Trimmed primers from [0-9.]+%' ~{samplename}.ivar_trim.log | grep -oE '[0-9.]+' | sed -n 1p > PCT_PRIMER_TRIMMED || true
    [ -s PCT_PRIMER_TRIMMED ] || echo "0" > PCT_PRIMER_TRIMMED
    grep -oE '[0-9.]+% \([0-9]+\) of reads were quality trimmed below the minimum length' ~{samplename}.ivar_trim.log | grep -oE '^[0-9.]+' | sed -n 1p > PCT_LENGTH_FILTERED || true
    [ -s PCT_LENGTH_FILTERED ] || echo "0" > PCT_LENGTH_FILTERED
    samtools view -c -F 0x904 ~{samplename}.itrim.sorted.bam | tee TRIMMED_MAPPED_READS
  >>>
  output {
    File trimmed_bam = "~{samplename}.itrim.sorted.bam"
    File trimmed_bai = "~{samplename}.itrim.sorted.bam.bai"
    File ivar_trim_log = "~{samplename}.ivar_trim.log"
    Float pct_reads_primer_trimmed = read_float("PCT_PRIMER_TRIMMED")
    Float pct_reads_length_filtered = read_float("PCT_LENGTH_FILTERED")
    Int trimmed_mapped_reads = read_int("TRIMMED_MAPPED_READS")
    String ivar_version = read_string("IVAR_VERSION")
    String ivar_trim_docker = docker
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
