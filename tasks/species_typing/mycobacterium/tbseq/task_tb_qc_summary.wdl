version 1.0

task tb_qc_summary {
  input {
    Float median_depth
    Float pct_genome_min_depth
    Float pct_reads_mapped
    Float? consensus_pct_n
    String? species_call
    String? mixed_infection
    Float min_median_depth = 10
    Float min_pct_genome_covered = 90
    Float min_pct_reads_mapped = 50
    Float max_consensus_pct_n = 20
    Int memory = 2
    String docker = "us-docker.pkg.dev/general-theiagen/theiagen/terra-tools:2023-06-21"
  }
  command <<<
    set -euo pipefail
    python3 <<'EOF'
fails, warns = [], []

def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None

md, br, mp = num("~{median_depth}"), num("~{pct_genome_min_depth}"), num("~{pct_reads_mapped}")
if md is not None and md < ~{min_median_depth}:
    fails.append(f"median depth {md:g} < ~{min_median_depth}")
if br is not None and br < ~{min_pct_genome_covered}:
    fails.append(f"genome covered at min depth {br:g}% < ~{min_pct_genome_covered}%")
if mp is not None and mp < ~{min_pct_reads_mapped}:
    warns.append(f"reads mapped {mp:g}% < ~{min_pct_reads_mapped}%")
pn = num("~{consensus_pct_n}")
if pn is not None and pn > ~{max_consensus_pct_n}:
    warns.append(f"consensus N {pn:g}% > ~{max_consensus_pct_n}%")
species = """~{species_call}""".strip()
if species and species not in ("NA", "None") and "tuberculosis" not in species.lower() and "mtbc" not in species.lower():
    warns.append(f"species call: {species}")
if """~{mixed_infection}""".strip().lower() == "yes":
    warns.append("possible mixed infection (fastlin)")

status = "FAIL" if fails else ("WARN" if warns else "PASS")
open("QC_STATUS", "w").write(status + "\n")
open("QC_REASONS", "w").write(("; ".join(fails + warns) if (fails or warns) else "none") + "\n")
EOF
  >>>
  output {
    String tb_qc_status = read_string("QC_STATUS")
    String tb_qc_reasons = read_string("QC_REASONS")
  }
  runtime {
    docker: docker
    memory: memory + " GB"
    cpu: 1
    disks: "local-disk 10 SSD"
    disk: "10 GB"
    preemptible: 0
    maxRetries: 1
  }
}
