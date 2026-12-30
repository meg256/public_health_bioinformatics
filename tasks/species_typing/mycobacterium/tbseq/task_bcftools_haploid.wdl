version 1.0

task bcftools_haploid {
  meta {
    description: "Haploid variant calling with bcftools, filtered on QUAL and DP"
  }
  input {
    File bam
    File bai
    String samplename
    File reference_genome
    Int max_depth = 250 # bcftools mpileup default, as in TB-seq; raise for deep amplicon data
    String filter_expression = "QUAL>10 & DP>10"
    Int cpu = 2
    Int memory = 8
    Int disk_size = 50
    String docker = "us-docker.pkg.dev/general-theiagen/staphb/bcftools:1.20"
  }
  command <<<
    set -euo pipefail
    bcftools --version | sed -n 1p | sed 's/bcftools //' | tee BCFTOOLS_VERSION

    cp ~{reference_genome} reference.fasta
    bcftools mpileup --threads ~{cpu} -d ~{max_depth} -Ou -f reference.fasta ~{bam} \
      | bcftools call --threads ~{cpu} --ploidy 1 -vc -Oz -o ~{samplename}.bcftools.unfiltered.vcf.gz
    bcftools index -t ~{samplename}.bcftools.unfiltered.vcf.gz

    bcftools filter -i '~{filter_expression}' -Oz -o ~{samplename}.bcftools.filtered.vcf.gz ~{samplename}.bcftools.unfiltered.vcf.gz
    bcftools index -t ~{samplename}.bcftools.filtered.vcf.gz

    bcftools view -H -v snps ~{samplename}.bcftools.filtered.vcf.gz | wc -l | tee NUM_SNPS
    bcftools view -H -v indels ~{samplename}.bcftools.filtered.vcf.gz | wc -l | tee NUM_INDELS
  >>>
  output {
    File unfiltered_vcf = "~{samplename}.bcftools.unfiltered.vcf.gz"
    File filtered_vcf = "~{samplename}.bcftools.filtered.vcf.gz"
    File filtered_vcf_index = "~{samplename}.bcftools.filtered.vcf.gz.tbi"
    Int num_snps = read_int("NUM_SNPS")
    Int num_indels = read_int("NUM_INDELS")
    String bcftools_version = read_string("BCFTOOLS_VERSION")
    String bcftools_docker = docker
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
