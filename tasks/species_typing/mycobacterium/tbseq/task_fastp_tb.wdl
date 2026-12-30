version 1.0

task fastp_tb {
  meta {
    description: "Adapter and quality trimming with fastp"
  }
  input {
    File read1
    File read2
    String samplename
    Int min_length = 50
    Int window_size = 4
    Int window_mean_quality = 20
    String? additional_parameters
    Int cpu = 4
    Int memory = 8
    Int disk_size = 100
    String docker = "us-docker.pkg.dev/general-theiagen/staphb/fastp:1.3.6"
  }
  command <<<
    set -euo pipefail
    fastp --version 2>&1 | sed 's/fastp //' | tee FASTP_VERSION

    fastp \
      -i ~{read1} -I ~{read2} \
      -o ~{samplename}_R1.fastp.fastq.gz -O ~{samplename}_R2.fastp.fastq.gz \
      --detect_adapter_for_pe \
      --cut_right --cut_window_size ~{window_size} --cut_mean_quality ~{window_mean_quality} \
      --length_required ~{min_length} \
      --thread ~{cpu} \
      --json ~{samplename}.fastp.json --html ~{samplename}.fastp.html \
      ~{additional_parameters}

    # pull summary values from the JSON without needing python
    get_summary() {
      sed -n "/\"$1\"/,/}/p" ~{samplename}.fastp.json | grep "\"$2\"" | sed -n 1p | sed -E 's/.*: *"?([^",]*)"?,?/\1/'
    }
    get_summary before_filtering total_reads | tee RAW_READS
    get_summary before_filtering q30_rate | tee RAW_Q30
    get_summary after_filtering total_reads | tee CLEAN_READS
    get_summary after_filtering total_bases | tee CLEAN_BASES
    get_summary after_filtering q30_rate | tee CLEAN_Q30
    get_summary after_filtering read1_mean_length | tee CLEAN_R1_MEAN_LENGTH
    get_summary after_filtering gc_content | tee CLEAN_GC
  >>>
  output {
    File read1_clean = "~{samplename}_R1.fastp.fastq.gz"
    File read2_clean = "~{samplename}_R2.fastp.fastq.gz"
    File fastp_json = "~{samplename}.fastp.json"
    File fastp_html = "~{samplename}.fastp.html"
    Int fastp_raw_reads = read_int("RAW_READS")
    Float fastp_raw_q30_rate = read_float("RAW_Q30")
    Int fastp_clean_reads = read_int("CLEAN_READS")
    Float fastp_clean_bases = read_float("CLEAN_BASES")
    Float fastp_clean_q30_rate = read_float("CLEAN_Q30")
    Float fastp_clean_r1_mean_length = read_float("CLEAN_R1_MEAN_LENGTH")
    Float fastp_clean_gc_content = read_float("CLEAN_GC")
    String fastp_version = read_string("FASTP_VERSION")
    String fastp_docker = docker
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
