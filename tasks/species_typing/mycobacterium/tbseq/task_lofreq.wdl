version 1.0

task lofreq {
  meta {
    description: "Low-frequency variant calling with LoFreq"
  }
  input {
    File bam
    File bai
    String samplename
    File reference_genome
    File? regions_bed # optional; restrict calling (e.g. WHO tier 1/2 resistance regions)
    Int min_mapping_quality = 60
    Int min_base_quality = 30
    Float filter_min_af = 0.20 # MAGMA keeps minor variants with AF >= 0.20
    Float minor_max_af = 0.90 # variants below this AF are counted as minor (heteroresistance candidates)
    Int cpu = 4
    Int memory = 16
    Int disk_size = 100
    String docker = "quay.io/biocontainers/lofreq:2.1.5--py311hce89694_15"
  }
  command <<<
    set -euo pipefail
    lofreq version | grep '^version' | sed 's/version: //' | tee LOFREQ_VERSION

    cp ~{reference_genome} reference.fasta
    samtools faidx reference.fasta

    lofreq indelqual --dindel -f reference.fasta -o ~{samplename}.dindel.bam ~{bam}
    lofreq index ~{samplename}.dindel.bam

    lofreq call-parallel \
      --pp-threads ~{cpu} \
      -f reference.fasta \
      -m ~{min_mapping_quality} \
      -Q ~{min_base_quality} \
      --call-indels \
      ~{"-l " + regions_bed} \
      -o ~{samplename}.lofreq.vcf \
      ~{samplename}.dindel.bam

    lofreq filter -a ~{filter_min_af} -i ~{samplename}.lofreq.vcf -o ~{samplename}.lofreq.filtered.vcf

    grep -vc '^#' ~{samplename}.lofreq.filtered.vcf | tee NUM_VARIANTS || echo 0 > NUM_VARIANTS
    grep -v '^#' ~{samplename}.lofreq.filtered.vcf \
      | awk -F'\t' -v m=~{minor_max_af} '{ if (match($8, /AF=[0-9.eE-]+/)) { af = substr($8, RSTART + 3, RLENGTH - 3) + 0; if (af < m) n++ } } END {print n + 0}' \
      | tee NUM_MINOR_VARIANTS
  >>>
  output {
    File lofreq_vcf = "~{samplename}.lofreq.vcf"
    File lofreq_filtered_vcf = "~{samplename}.lofreq.filtered.vcf"
    Int lofreq_num_variants = read_int("NUM_VARIANTS")
    Int lofreq_num_minor_variants = read_int("NUM_MINOR_VARIANTS")
    String lofreq_version = read_string("LOFREQ_VERSION")
    String lofreq_docker = docker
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
