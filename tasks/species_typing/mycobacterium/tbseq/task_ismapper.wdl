version 1.0

task ismapper {
  meta {
    description: "IS6110 insertion site detection with ISMapper"
  }
  input {
    File read1
    File read2
    String samplename
    File is_query_fasta # MAGMA resources/regions/IS_Queries_Mtb.multi.fasta (IS6110)
    File reference_genbank # H37Rv GenBank, e.g. MAGMA resources/genome/NC-000962-3-H37Rv.gb
    Int cpu = 4
    Int memory = 16
    Int disk_size = 100
    String docker = "quay.io/biocontainers/ismapper:2.0.2--pyhdfd78af_1"
  }
  command <<<
    set -euo pipefail
    ismap --version 2>&1 | grep -oE '[0-9]+(\.[0-9]+)+' | sed -n 1p | tee ISMAPPER_VERSION || echo "unknown" > ISMAPPER_VERSION

    ln -s "$(readlink -f ~{read1})" ~{samplename}_1.fastq.gz
    ln -s "$(readlink -f ~{read2})" ~{samplename}_2.fastq.gz

    ismap --t ~{cpu} --output_dir ismapper_out \
      --queries ~{is_query_fasta} --reference ~{reference_genbank} \
      --reads ~{samplename}_1.fastq.gz ~{samplename}_2.fastq.gz

    find ismapper_out -name '*_table.txt' | sort > tables.txt
    echo -e "is_element\tinsertions" > ~{samplename}.ismapper_summary.tsv
    : > ~{samplename}.ismapper_insertions.tsv
    total=0
    while read -r t; do
      is_name=$(basename "$(dirname "$t")")
      n=$(awk -F'\t' 'NR > 1 && NF > 1 && $1 !~ /^No hits/' "$t" | wc -l)
      total=$((total + n))
      echo -e "${is_name}\t${n}" >> ~{samplename}.ismapper_summary.tsv
      awk -F'\t' -v is="$is_name" 'BEGIN {OFS = "\t"} NR == 1 && !hdr {print "is_element", $0; hdr = 1; next} NR > 1 && NF > 1 {print is, $0}' "$t" >> ~{samplename}.ismapper_insertions.tsv
    done < tables.txt
    echo "$total" > TOTAL_INSERTIONS
  >>>
  output {
    File ismapper_summary = "~{samplename}.ismapper_summary.tsv"
    File ismapper_insertions = "~{samplename}.ismapper_insertions.tsv"
    Int ismapper_total_insertions = read_int("TOTAL_INSERTIONS")
    String ismapper_version = read_string("ISMAPPER_VERSION")
    String ismapper_docker = docker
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
