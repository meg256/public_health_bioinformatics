version 1.0

task tbseq_align {
  meta {
    description: "BWA-MEM alignment, sorted and indexed"
  }
  input {
    File read1
    File read2
    String samplename
    File reference_genome
    Int cpu = 4
    Int memory = 16
    Int disk_size = 100
    String docker = "staphb/ivar:1.4.2"
  }
  command <<<
    set -euo pipefail
    { bwa 2>&1 || true; } | grep -i '^Version' | sed 's/Version: //' | tee BWA_VERSION
    samtools --version | sed -n 1p | sed 's/samtools //' | tee SAMTOOLS_VERSION

    cp ~{reference_genome} reference.fasta
    bwa index reference.fasta

    bwa mem -t ~{cpu} reference.fasta ~{read1} ~{read2} \
      | samtools sort -@ ~{cpu} -o ~{samplename}.aligned.sorted.bam -
    samtools index ~{samplename}.aligned.sorted.bam

    # raw read and mapping metrics (primary alignments only)
    samtools stats -@ ~{cpu} -F 0x900 ~{samplename}.aligned.sorted.bam > ~{samplename}.aligned.stats.txt
    grep '^SN' ~{samplename}.aligned.stats.txt | cut -f 2- > sn.txt
    get_sn() { awk -F'\t' -v k="$1" '$1==k {print $2; found=1} END {if (!found) print 0}' sn.txt; }
    get_sn "raw total sequences:" | tee TOTAL_READS
    get_sn "reads mapped:" | tee MAPPED_READS
    get_sn "average length:" | tee MEAN_READ_LENGTH
    get_sn "average quality:" | tee MEAN_BASE_QUALITY
    awk -v m="$(cat MAPPED_READS)" -v t="$(cat TOTAL_READS)" \
      'BEGIN { if (t > 0) printf "%.2f\n", 100 * m / t; else print "0.00" }' | tee PCT_READS_MAPPED
  >>>
  output {
    File aligned_bam = "~{samplename}.aligned.sorted.bam"
    File aligned_bai = "~{samplename}.aligned.sorted.bam.bai"
    File alignment_stats = "~{samplename}.aligned.stats.txt"
    Int total_reads = read_int("TOTAL_READS")
    Int mapped_reads = read_int("MAPPED_READS")
    Float pct_reads_mapped = read_float("PCT_READS_MAPPED")
    Float mean_read_length = read_float("MEAN_READ_LENGTH")
    Float mean_base_quality = read_float("MEAN_BASE_QUALITY")
    String bwa_version = read_string("BWA_VERSION")
    String samtools_version = read_string("SAMTOOLS_VERSION")
    String tbseq_align_docker = docker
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
