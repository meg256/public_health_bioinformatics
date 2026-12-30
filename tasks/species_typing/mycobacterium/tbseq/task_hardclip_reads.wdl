version 1.0

task hardclip_reads {
  meta {
    description: "Turn a primer-trimmed BAM back into FASTQs with the clipped bases removed"
  }
  input {
    File trimmed_bam
    String samplename
    Int min_length = 30
    Int cpu = 4
    Int memory = 8
    Int disk_size = 100
    String docker = "staphb/ivar:1.4.2"
  }
  command <<<
    set -euo pipefail

    samtools sort -n -@ ~{cpu} -o namesorted.bam ~{trimmed_bam}

    # drop secondary/supplementary, strip soft-clipped bases from SEQ/QUAL, mark them as hard clips
    samtools view -h -F 0x900 namesorted.bam \
      | awk -v minlen=~{min_length} 'BEGIN {OFS = "\t"}
          /^@/ {print; next}
          {
            cigar = $6; seq = $10; qual = $11
            if (cigar != "*" && seq != "*") {
              lead = 0; trail = 0
              if (match(cigar, /^[0-9]+S/)) { lead = substr(cigar, 1, RLENGTH - 1) + 0 }
              if (match(cigar, /[0-9]+S$/)) { trail = substr(cigar, RSTART, RLENGTH - 1) + 0 }
              keep = length(seq) - lead - trail
              if (keep < minlen) { next }
              seq = substr(seq, lead + 1, keep)
              if (qual != "*") { qual = substr(qual, lead + 1, keep) }
              gsub(/S/, "H", cigar)
              $6 = cigar; $10 = seq; $11 = qual
            } else if (seq != "*" && length(seq) < minlen) { next }
            print
          }' \
      | samtools fastq -@ ~{cpu} -n \
          -1 ~{samplename}_R1.clipped.fastq.gz \
          -2 ~{samplename}_R2.clipped.fastq.gz \
          -s ~{samplename}_singletons.clipped.fastq.gz \
          -0 /dev/null -

    count_reads() { zcat "$1" | awk 'END {print NR / 4}'; }
    count_reads ~{samplename}_R1.clipped.fastq.gz | tee CLIPPED_PAIRS
    count_reads ~{samplename}_singletons.clipped.fastq.gz | tee CLIPPED_SINGLETONS
  >>>
  output {
    File read1_clipped = "~{samplename}_R1.clipped.fastq.gz"
    File read2_clipped = "~{samplename}_R2.clipped.fastq.gz"
    File singletons_clipped = "~{samplename}_singletons.clipped.fastq.gz"
    Int clipped_read_pairs = read_int("CLIPPED_PAIRS")
    Int clipped_singletons = read_int("CLIPPED_SINGLETONS")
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
