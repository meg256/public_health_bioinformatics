version 1.0

task delly {
  meta {
    description: "Structural variant calling with Delly"
  }
  input {
    File bam
    File bai
    String samplename
    File reference_genome
    Int min_mapping_quality = 30
    Int cpu = 2
    Int memory = 8
    Int disk_size = 50
    String docker = "quay.io/biocontainers/delly:1.2.6--hdcf5f25_4"
  }
  command <<<
    set -euo pipefail
    delly --version 2>&1 | grep -oE 'v[0-9.]+' | sed -n 1p | tee DELLY_VERSION

    cp ~{reference_genome} reference.fasta
    delly call -g reference.fasta -u ~{min_mapping_quality} -o ~{samplename}.delly.bcf ~{bam}
  >>>
  output {
    File delly_bcf = "~{samplename}.delly.bcf"
    String delly_version = read_string("DELLY_VERSION")
    String delly_docker = docker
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
