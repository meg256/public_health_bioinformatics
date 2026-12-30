version 1.0

task drprg {
  meta {
    description: "Drug resistance prediction with Dr. PRG"
  }
  input {
    File read1
    File? read2
    String samplename
    File drprg_index # prebuilt index tarball, e.g. mtb-20230308.tar.gz from github.com/mbhall88/drprg-index
    Float min_allele_frequency = 0.1 # minor-resistance calls; drprg default with --illumina
    Boolean ignore_synonymous = true
    Int cpu = 2
    Int memory = 8
    Int disk_size = 50
    String docker = "quay.io/biocontainers/drprg:0.1.1--h5076881_1"
  }
  command <<<
    set -euo pipefail
    drprg --version | sed 's/drprg //' | tee DRPRG_VERSION

    mkdir index && tar -xzf ~{drprg_index} -C index
    index_dir=$(find index -mindepth 1 -maxdepth 1 -type d | sed -n 1p)

    # drprg takes a single reads file; mates are not used as pairs
    cat ~{read1} ~{read2} > reads.fq.gz

    drprg predict -x "$index_dir" -i reads.fq.gz -o drprg_out -s ~{samplename} \
      --illumina -f ~{min_allele_frequency} ~{true="-S" false="" ignore_synonymous} -t ~{cpu}

    cp drprg_out/~{samplename}.drprg.json ~{samplename}.drprg.json
    python3 - ~{samplename}.drprg.json <<'EOF'
import json, sys
d = json.load(open(sys.argv[1]))
rows, res, failed = [], [], []
for drug, v in sorted(d.get("susceptibility", {}).items()):
    ev = ";".join(f"{e.get('gene', '')}_{e.get('variant', '')}" for e in v.get("evidence", []))
    rows.append(f"{drug}\t{v.get('predict', '')}\t{ev}")
    if v.get("predict") in ("R", "r"):
        res.append(f"{drug}({v['predict']}: {ev})")
    if v.get("predict") == "F":
        failed.append(drug)
open(sys.argv[1].replace(".json", ".tsv"), "w").write("drug\tprediction\tevidence\n" + "\n".join(rows) + "\n")
open("RESISTANCE", "w").write(("; ".join(res) if res else "None") + "\n")
open("FAILED", "w").write((", ".join(failed) if failed else "None") + "\n")
open("ABSENT_GENES", "w").write(", ".join(d.get("genes", {}).get("absent", [])) or "None")
EOF
  >>>
  output {
    File drprg_json = "~{samplename}.drprg.json"
    File drprg_tsv = "~{samplename}.drprg.tsv"
    String drprg_resistance = read_string("RESISTANCE")
    String drprg_failed_drugs = read_string("FAILED")
    String drprg_absent_genes = read_string("ABSENT_GENES")
    String drprg_version = read_string("DRPRG_VERSION")
    String drprg_docker = docker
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
