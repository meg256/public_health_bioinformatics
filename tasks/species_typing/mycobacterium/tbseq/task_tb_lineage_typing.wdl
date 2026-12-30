version 1.0

task fastlin {
  meta {
    description: "Lineage typing and mixed-infection detection with fastlin"
  }
  input {
    File read1
    File? read2
    String samplename
    File barcodes # MTBC_barcodes_v3.tsv from github.com/rderelle/barcodes-fastlin
    Int kmer_size = 25
    Int min_count = 4
    Int min_barcodes = 3
    Int? max_coverage
    Int cpu = 1
    Int memory = 4
    Int disk_size = 50
    String docker = "quay.io/biocontainers/fastlin:0.4.1--h4349ce8_0"
  }
  command <<<
    set -euo pipefail
    fastlin --version | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' | sed -n 1p | tee FASTLIN_VERSION

    # fastlin reads a directory and pairs files named <sample>_1.fastq.gz / <sample>_2.fastq.gz
    mkdir reads
    if [ -n "~{read2}" ]; then
      ln -s "$(readlink -f ~{read1})" reads/~{samplename}_1.fastq.gz
      ln -s "$(readlink -f ~{read2})" reads/~{samplename}_2.fastq.gz
    else
      ln -s "$(readlink -f ~{read1})" reads/~{samplename}.fastq.gz
    fi

    fastlin -d reads -b ~{barcodes} -o ~{samplename}.fastlin.tsv \
      -k ~{kmer_size} -c ~{min_count} -n ~{min_barcodes} ~{"-x " + max_coverage} -t ~{cpu}

    awk -F'\t' 'NR == 2 {
        print ($4 == "" ? "NA" : $4) > "MIXTURE";
        print ($5 == "" ? "None" : $5) > "LINEAGES";
        print ($3 == "" ? "0" : $3) > "KCOV" }' ~{samplename}.fastlin.tsv
    [ -s LINEAGES ] || { echo "None" > LINEAGES; echo "NA" > MIXTURE; echo "0" > KCOV; }
  >>>
  output {
    File fastlin_tsv = "~{samplename}.fastlin.tsv"
    String fastlin_lineages = read_string("LINEAGES")
    String fastlin_mixture = read_string("MIXTURE")
    String fastlin_kmer_coverage = read_string("KCOV")
    String fastlin_version = read_string("FASTLIN_VERSION")
    String fastlin_docker = docker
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

task pathotypr {
  meta {
    description: "Marker genotyping from reads with pathotypr"
  }
  input {
    File read1
    File read2
    String samplename
    File markers # e.g. pathotypr_lineage_markers_*.tsv
    File marker_reference # the single-record FASTA the marker positions refer to
    Int min_depth = 10
    Int min_alt_percent = 95
    Boolean nested_classification = true
    Int cpu = 2
    Int memory = 8
    Int disk_size = 50
    String docker = "quay.io/biocontainers/pathotypr:1.0.2--hef77e2b_0"
  }
  command <<<
    set -euo pipefail
    pathotypr --version 2>&1 | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' | sed -n 1p | tee PATHOTYPR_VERSION

    pathotypr split-fastq \
      -m ~{markers} -r ~{marker_reference} \
      -i ~{read1} -i ~{read2} --paired \
      --min-depth ~{min_depth} --min-alt-percent ~{min_alt_percent} \
      ~{true="--nested-classification" false="" nested_classification} \
      -t ~{cpu} -o ~{samplename}.pathotypr

    ls ~{samplename}.pathotypr* > OUTPUT_FILES
    summary=$(ls ~{samplename}.pathotypr*summary*.tsv 2>/dev/null | sed -n 1p || true)
    if [ -n "$summary" ]; then cp "$summary" ~{samplename}.pathotypr_summary.tsv; else : > ~{samplename}.pathotypr_summary.tsv; fi
  >>>
  output {
    File pathotypr_summary = "~{samplename}.pathotypr_summary.tsv"
    Array[File] pathotypr_outputs = glob("~{samplename}.pathotypr*")
    String pathotypr_version = read_string("PATHOTYPR_VERSION")
    String pathotypr_docker = docker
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

task spotyping {
  meta {
    description: "In-silico spoligotyping with SpoTyping"
  }
  input {
    File read1
    File? read2
    String samplename
    # --noQuery skips the SITVIT web lookup, which fails without internet access
    String additional_parameters = "--noQuery"
    Int cpu = 1
    Int memory = 4
    Int disk_size = 50
    String docker = "quay.io/biocontainers/spotyping:2.1--hdfd78af_4"
  }
  command <<<
    set -euo pipefail
    SpoTyping.py ~{read1} ~{read2} --output ~{samplename}.spotyping.txt ~{additional_parameters}

    # output line: <input>\t<binary spoligotype>\t<octal spoligotype>
    awk -F'\t' 'NF >= 3 {b = $2; o = $3} END {print (b == "" ? "NA" : b) > "BINARY"; print (o == "" ? "NA" : o) > "OCTAL"}' ~{samplename}.spotyping.txt
  >>>
  output {
    File spotyping_txt = "~{samplename}.spotyping.txt"
    String spotyping_binary = read_string("BINARY")
    String spotyping_octal = read_string("OCTAL")
    String spotyping_docker = docker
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

task rdanalyzer {
  meta {
    description: "Region-of-difference typing with RD-Analyzer"
  }
  input {
    File read1
    File? read2
    String samplename
    Int cpu = 1
    Int memory = 4
    Int disk_size = 50
    String docker = "quay.io/biocontainers/rd-analyzer:1.01--hdfd78af_0"
  }
  command <<<
    set -euo pipefail
    RD-Analyzer.py -o ~{samplename} ~{read1} ~{read2}

    result=$(ls ~{samplename}*.result 2>/dev/null | sed -n 1p || true)
    if [ -n "$result" ]; then
      cp "$result" ~{samplename}.rdanalyzer.result.txt
    else
      echo "no result file produced" > ~{samplename}.rdanalyzer.result.txt
    fi
    # result file ends with "# Predicted lineage: ..."
    grep -E '^# Predicted lineage:' ~{samplename}.rdanalyzer.result.txt | sed 's/^# Predicted lineage: *//' | sed -n 1p > PREDICTION || true
    [ -s PREDICTION ] || echo "NA" > PREDICTION
    ls ~{samplename}*.depth 2>/dev/null | sed -n 1p | xargs -r -I{} cp {} ~{samplename}.rdanalyzer.depth.txt
    [ -f ~{samplename}.rdanalyzer.depth.txt ] || : > ~{samplename}.rdanalyzer.depth.txt
  >>>
  output {
    File rdanalyzer_result = "~{samplename}.rdanalyzer.result.txt"
    File rdanalyzer_depth = "~{samplename}.rdanalyzer.depth.txt"
    String rdanalyzer_prediction = read_string("PREDICTION")
    String rdanalyzer_docker = docker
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
