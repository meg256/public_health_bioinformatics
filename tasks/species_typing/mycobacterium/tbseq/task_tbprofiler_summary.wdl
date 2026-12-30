version 1.0

task tbprofiler_summary {
  meta {
    description: "Pull extra fields out of a TBProfiler results JSON"
  }
  input {
    File tbprofiler_json
    String samplename
    Float minor_af_threshold = 0.9
    Int memory = 2
    String docker = "us-docker.pkg.dev/general-theiagen/theiagen/terra-tools:2023-06-21"
  }
  command <<<
    set -euo pipefail
    python3 - "~{tbprofiler_json}" "~{samplename}" <<'EOF'
import json, sys
d = json.load(open(sys.argv[1]))
name = sys.argv[2]
def w(f, v):
    open(f, "w").write((str(v) if v not in (None, "") else "NA") + "\n")
# species (TBProfiler 6 stores a species block with a prediction list)
sp = d.get("species")
if isinstance(sp, dict):
    preds = sp.get("prediction") or sp.get("species") or []
    sp = "; ".join(p.get("species", str(p)) if isinstance(p, dict) else str(p) for p in preds) if isinstance(preds, list) else str(preds)
w("SPECIES", sp)
# spoligotype (only present with --spoligotype)
spo = d.get("spoligotype")
if isinstance(spo, dict):
    binary = spo.get("binary")
    if isinstance(binary, str):
        binary = binary.replace("\u25a0", "1").replace("\u25a1", "0")  # TBProfiler writes filled/empty squares
    w("SPOLIGOTYPE_OCTAL", spo.get("octal")); w("SPOLIGOTYPE_BINARY", binary); w("SPOLIGOTYPE_SIT", spo.get("SIT", spo.get("sit")))
    fam = spo.get("family") or spo.get("lineages")
    w("SPOLIGOTYPE_FAMILY", fam if isinstance(fam, str) else (",".join(map(str, fam)) if fam else None))
else:
    for f in ("SPOLIGOTYPE_OCTAL", "SPOLIGOTYPE_BINARY", "SPOLIGOTYPE_SIT", "SPOLIGOTYPE_FAMILY"):
        w(f, None)
# per-drug resistance and minor DR variants
drugs, minor = {}, []
for v in d.get("dr_variants", []):
    gene = v.get("gene_name", v.get("gene", ""))
    change = v.get("change", "")
    freq = v.get("freq", 1)
    for x in v.get("drugs", []):
        drugs.setdefault(x.get("drug", ""), []).append(f"{gene} {change}")
    try:
        if float(freq) < ~{minor_af_threshold}:
            minor.append(f"{gene} {change} (AF {float(freq):.2f})")
    except (TypeError, ValueError):
        pass
w("RESISTANCE_BY_DRUG", "; ".join(f"{k}: {', '.join(sorted(set(v)))}" for k, v in sorted(drugs.items())) or "None")
w("MINOR_DR_VARIANTS", "; ".join(minor) or "None")
w("DR_TYPE", d.get("drtype"))
EOF
  >>>
  output {
    String tbprofiler_species = read_string("SPECIES")
    String tbprofiler_spoligotype_octal = read_string("SPOLIGOTYPE_OCTAL")
    String tbprofiler_spoligotype_binary = read_string("SPOLIGOTYPE_BINARY")
    String tbprofiler_spoligotype_sit = read_string("SPOLIGOTYPE_SIT")
    String tbprofiler_spoligotype_family = read_string("SPOLIGOTYPE_FAMILY")
    String tbprofiler_resistance_by_drug = read_string("RESISTANCE_BY_DRUG")
    String tbprofiler_minor_dr_variants = read_string("MINOR_DR_VARIANTS")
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
