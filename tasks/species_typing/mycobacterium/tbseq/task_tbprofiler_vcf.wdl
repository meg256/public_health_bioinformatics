version 1.0

task tbprofiler_vcf {
  meta {
    description: "Annotate an external VCF with TBProfiler for drug resistance"
  }
  input {
    File vcf # .vcf, .vcf.gz or .bcf, chromosome named as in reference (e.g. NC_000962.3)
    String samplename
    String suffix # e.g. "lofreq" or "delly"
    String reference_chrom_name = "NC_000962.3"
    # MAGMA: report everything present in the input VCF, filtering already applied upstream
    String tbprofiler_parameters = "--depth 0,0 --af 0,0 --strand 0 --sv_depth 0,0 --sv_af 0,0 --sv_len 100000,50000"
    Int cpu = 2
    Int memory = 8
    Int disk_size = 50
    String docker = "us-docker.pkg.dev/general-theiagen/staphb/tbprofiler:6.6.3"
  }
  String prefix = samplename + "_" + suffix
  command <<<
    set -euo pipefail

    # TBProfiler's reference contig is named "Chromosome"
    bcftools view ~{vcf} | sed 's/~{reference_chrom_name}/Chromosome/g' | bcftools view -Oz -o input.vcf.gz
    bcftools index input.vcf.gz

    n_records=$(bcftools view -H input.vcf.gz | wc -l)
    if [ "$n_records" -eq 0 ]; then
      echo "No variants in input VCF"
      echo "None" > RESISTANCE_SUMMARY; echo "0" > NUM_DR_VARIANTS; echo "NA" > DR_TYPE
      mkdir -p results; echo "{}" > results/~{prefix}.results.json
      exit 0
    fi

    tb-profiler profile --vcf input.vcf.gz --prefix ~{prefix} --threads ~{cpu} --txt ~{tbprofiler_parameters}

    python3 - results/~{prefix}.results.json <<'EOF'
import json, sys
d = json.load(open(sys.argv[1]))
calls = []
for v in d.get("dr_variants", []):
    drugs = sorted({x.get("drug", "") for x in v.get("drugs", [])})
    freq = v.get("freq", "")
    try:
        freq = f"{float(freq):.2f}"
    except (TypeError, ValueError):
        pass
    calls.append(f"{v.get('gene_name', v.get('gene', ''))} {v.get('change', '')} (AF {freq}; {','.join(drugs)})")
open("RESISTANCE_SUMMARY", "w").write(("; ".join(calls) if calls else "None") + "\n")
open("NUM_DR_VARIANTS", "w").write(f"{len(calls)}\n")
open("DR_TYPE", "w").write(str(d.get("drtype", "NA")) + "\n")
EOF
  >>>
  output {
    File tbprofiler_vcf_json = "results/~{prefix}.results.json"
    String tbprofiler_vcf_resistance = read_string("RESISTANCE_SUMMARY")
    Int tbprofiler_vcf_num_dr_variants = read_int("NUM_DR_VARIANTS")
    String tbprofiler_vcf_dr_type = read_string("DR_TYPE")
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
