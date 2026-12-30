version 1.0

task ivar_consensus_variants {
  meta {
    description: "Pileup, then iVar consensus and iVar variants"
  }
  input {
    File trimmed_bam
    File trimmed_bai
    String samplename
    File reference_genome
    File? reference_gff # optional; enables amino-acid annotation in iVar variants
    Float consensus_min_frequency = 0.2 # TB-seq: -t 0.2
    Int consensus_min_depth = 20 # TB-seq: -m 20
    Float variants_min_frequency = 0.2 # TB-seq: -t 0.2
    Int variants_min_depth = 20 # TB-seq: -m 20
    Int variants_min_quality = 20 # TB-seq: -q 20
    Int cpu = 2
    Int memory = 16
    Int disk_size = 100
    String docker = "staphb/ivar:1.4.2"
  }
  command <<<
    set -euo pipefail
    ivar version | sed -n 1p | sed 's/iVar version //' | tee IVAR_VERSION

    cp ~{reference_genome} reference.fasta
    samtools faidx reference.fasta

    # TB-seq: samtools mpileup -aa -A -d 0 -Q 0
    samtools mpileup -aa -A -d 0 -Q 0 -f reference.fasta ~{trimmed_bam} > ~{samplename}.pileup

    ivar consensus \
      -t ~{consensus_min_frequency} \
      -m ~{consensus_min_depth} \
      -p ~{samplename}.consensus \
      -i ~{samplename} \
      < ~{samplename}.pileup > consensus.log 2>&1

    # ivar variants re-reads the reference for every pileup line, so it takes hours on a whole genome.
    # Pre-filter to sites that could possibly be reported; thresholds are loose so nothing is lost.
    awk -v t=~{variants_min_frequency} -v m=~{variants_min_depth} 'BEGIN {FS = OFS = "\t"} {
        d = $4 + 0; if (d < m / 2 || d == 0) next
        b = $5; gsub(/\^./, "", b); gsub(/\$/, "", b)
        n = 0
        while (match(b, /[+-][0-9]+/)) {
          len = substr(b, RSTART + 1, RLENGTH - 1) + 0; n++
          b = substr(b, 1, RSTART - 1) substr(b, RSTART + RLENGTH + len)
        }
        n += gsub(/[ACGTNacgtn*]/, "", b)
        if (n > 0 && n >= t * d / 4) print
      }' ~{samplename}.pileup > candidate_sites.pileup
    echo "candidate variant sites: $(wc -l < candidate_sites.pileup)"

    ivar variants \
      -q ~{variants_min_quality} \
      -t ~{variants_min_frequency} \
      -m ~{variants_min_depth} \
      -r reference.fasta \
      ~{"-g " + reference_gff} \
      -p ~{samplename}.ivar_variants \
      < candidate_sites.pileup > variants.log 2>&1

    # consensus metrics
    grep -v '^>' ~{samplename}.consensus.fa | tr -d '\n' > cons.seq
    awk '{len = length($0); n = gsub(/[Nn]/, ""); acgt = len - n;
          print len > "CONSENSUS_LENGTH"; print n > "CONSENSUS_N";
          printf "%.2f\n", (len ? 100 * n / len : 100) > "CONSENSUS_PCT_N" }' cons.seq
    [ -s CONSENSUS_LENGTH ] || { echo 0 > CONSENSUS_LENGTH; echo 0 > CONSENSUS_N; echo 100 > CONSENSUS_PCT_N; }

    # variant counts (PASS column is 14th field in iVar variants TSV)
    awk -F'\t' 'NR > 1 && $14 == "TRUE"' ~{samplename}.ivar_variants.tsv | wc -l | tee IVAR_PASS_VARIANTS
    awk -F'\t' 'NR > 1 && $14 == "TRUE" && $11 < 0.8' ~{samplename}.ivar_variants.tsv | wc -l | tee IVAR_MINOR_VARIANTS

    gzip ~{samplename}.pileup
  >>>
  output {
    File consensus_fasta = "~{samplename}.consensus.fa"
    File consensus_qual = "~{samplename}.consensus.qual.txt"
    File ivar_variants_tsv = "~{samplename}.ivar_variants.tsv"
    File pileup = "~{samplename}.pileup.gz"
    Int consensus_length = read_int("CONSENSUS_LENGTH")
    Int consensus_n_bases = read_int("CONSENSUS_N")
    Float consensus_pct_n = read_float("CONSENSUS_PCT_N")
    Int ivar_pass_variants = read_int("IVAR_PASS_VARIANTS")
    Int ivar_minor_variants = read_int("IVAR_MINOR_VARIANTS")
    String ivar_version = read_string("IVAR_VERSION")
    String ivar_consensus_docker = docker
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
