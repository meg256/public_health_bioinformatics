version 1.0

task mykrobe_tb {
  meta {
    description: "Mykrobe predict for M. tuberculosis"
  }
  input {
    File read1
    File? read2
    String samplename
    String? panel # default panel of the Mykrobe install (202309 in Mykrobe 0.13.0)
    String? additional_parameters
    Int cpu = 2
    Int memory = 16
    Int disk_size = 50
    String docker = "staphb/mykrobe:0.13.0"
  }
  command <<<
    set -euo pipefail
    mykrobe --version | sed 's/mykrobe v//' | tee MYKROBE_VERSION

    mkdir -p tmp
    mykrobe predict \
      --sample ~{samplename} \
      --species tb \
      ~{"--panel " + panel} \
      --output ~{samplename}.mykrobe \
      --format json_and_csv \
      --threads ~{cpu} \
      --tmp ./tmp/ \
      ~{additional_parameters} \
      --seq ~{read1} ~{read2}

    python3 - "~{samplename}.mykrobe.csv" <<'EOF'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1])))
def first(key):
    vals = [r.get(key, "") for r in rows if r.get(key, "")]
    return vals[0] if vals else "NA"
# "R" = resistant, "r" = minor-population (low-frequency) resistance
resistant = sorted({r["drug"] + ("" if r.get("susceptibility") == "R" else " (minor)") for r in rows if r.get("susceptibility") in ("R", "r")})
# genotype calls for resistant drugs, e.g. "Rifampicin:rpoB_S450L-..."
calls = []
for r in rows:
    if r.get("susceptibility") in ("R", "r"):
        key = [k for k in r if k.startswith("variants")]
        v = r[key[0]] if key else ""
        calls.append(f"{r['drug']}:{v}")
open("SPECIES", "w").write(first("species") + "\n")
open("LINEAGE", "w").write(first("lineage") + "\n")
open("PHYLO_GROUP", "w").write(first("phylo_group") + "\n")
open("RESISTANT_DRUGS", "w").write((", ".join(resistant) if resistant else "None") + "\n")
open("RESISTANCE_CALLS", "w").write(("; ".join(calls) if calls else "None") + "\n")
open("NUM_RESISTANT_DRUGS", "w").write(f"{len(resistant)}\n")
EOF
  >>>
  output {
    File mykrobe_csv = "~{samplename}.mykrobe.csv"
    File mykrobe_json = "~{samplename}.mykrobe.json"
    String mykrobe_species = read_string("SPECIES")
    String mykrobe_lineage = read_string("LINEAGE")
    String mykrobe_phylo_group = read_string("PHYLO_GROUP")
    String mykrobe_resistant_drugs = read_string("RESISTANT_DRUGS")
    String mykrobe_resistance_calls = read_string("RESISTANCE_CALLS")
    Int mykrobe_num_resistant_drugs = read_int("NUM_RESISTANT_DRUGS")
    String mykrobe_version = read_string("MYKROBE_VERSION")
    String mykrobe_docker = docker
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
