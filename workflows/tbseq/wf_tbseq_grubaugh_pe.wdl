version 1.0

# Grubaugh lab TB-seq analysis (github.com/cck42/YSPH_TBseq, pipelines/alignment_calling),
# with TBProfiler and tbp-parser added on primer-clipped reads.

import "../../tasks/species_typing/mycobacterium/tbseq/task_tbseq_align.wdl" as align_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_ivar_trim.wdl" as ivar_trim_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_hardclip_reads.wdl" as hardclip_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_tbseq_coverage.wdl" as coverage_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_ivar_consensus_variants.wdl" as ivar_cv_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_bcftools_haploid.wdl" as bcftools_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_mykrobe_tb.wdl" as mykrobe_task
import "../../tasks/species_typing/mycobacterium/task_tbprofiler.wdl" as tbprofiler_task
import "../../tasks/species_typing/mycobacterium/task_tbp_parser.wdl" as tbp_parser_task
import "../../tasks/gene_typing/variant_detection/task_snippy_variants.wdl" as snippy_task
import "../../tasks/task_versioning.wdl" as versioning

workflow tbseq_grubaugh_pe {
  meta {
    description: "Grubaugh lab TB-seq tiled-amplicon analysis, plus TBProfiler and tbp-parser reports"
  }
  input {
    File read1
    File read2
    String samplename
    File reference_genome # H37Rv NC_000962.3 (TB-seq refs/TB.reference.fa)
    File primer_bed # TB-seq schemes/TB.primer.bed
    File? amplicon_bed # TB-seq schemes/TB.insert.bed
    File? gene_bed # optional genes/regions for per-gene depth (e.g. resistance genes)
    File? reference_gff # not used by TB-seq; slow, leave empty unless needed
    Int min_depth = 10
    Float coverage_subsample_fraction = 1.0
    # a sample below this has no usable data (a clean NTC sits near 0.001); skip the reports
    Float min_pct_genome_for_reports = 1.0
    # TBProfiler + tbp-parser (internal TB reports)
    Boolean call_tbprofiler = true
    Boolean call_tbp_parser = true
    Boolean tbp_parser_tngs_data = false # tNGS mode is for targeted panels, not whole-genome tiling
    Float? tbp_parser_min_percent_coverage # tbp-parser default is 1.0, strict with amplicon dropouts
    File? tbp_parser_coverage_bed
    String tbp_parser_sequencing_method = "TB-seq tiled amplicon (Illumina)"
    String? tbp_parser_operator
    # Snippy on raw reads, as in TB-seq; output feeds Snippy_Tree
    Boolean call_snippy = true
  }
  call align_task.tbseq_align {
    input:
      read1 = read1,
      read2 = read2,
      samplename = samplename,
      reference_genome = reference_genome
  }
  call ivar_trim_task.ivar_trim {
    input:
      aligned_bam = tbseq_align.aligned_bam,
      samplename = samplename,
      primer_bed = primer_bed
  }
  call coverage_task.tbseq_coverage {
    input:
      bam = ivar_trim.trimmed_bam,
      bai = ivar_trim.trimmed_bai,
      samplename = samplename,
      amplicon_bed = amplicon_bed,
      gene_bed = gene_bed,
      subsample_fraction = coverage_subsample_fraction,
      min_depth = min_depth
  }
  Boolean has_data = tbseq_coverage.pct_genome_covered >= min_pct_genome_for_reports

  call ivar_cv_task.ivar_consensus_variants {
    input:
      trimmed_bam = ivar_trim.trimmed_bam,
      trimmed_bai = ivar_trim.trimmed_bai,
      samplename = samplename,
      reference_genome = reference_genome,
      reference_gff = reference_gff
  }
  call bcftools_task.bcftools_haploid {
    input:
      bam = ivar_trim.trimmed_bam,
      bai = ivar_trim.trimmed_bai,
      samplename = samplename,
      reference_genome = reference_genome
  }
  # TB-seq runs Mykrobe on the raw (unclipped) reads
  call mykrobe_task.mykrobe_tb {
    input:
      read1 = read1,
      read2 = read2,
      samplename = samplename
  }
  # primer-clipped reads for TBProfiler (not part of TB-seq; matches the TheiaProk primer-clip reports)
  call hardclip_task.hardclip_reads {
    input:
      trimmed_bam = ivar_trim.trimmed_bam,
      samplename = samplename
  }
  if (call_tbprofiler) {
    call tbprofiler_task.tbprofiler {
      input:
        read1 = hardclip_reads.read1_clipped,
        read2 = hardclip_reads.read2_clipped,
        samplename = samplename
    }
    # a negative control should not produce a susceptibility report
    if (call_tbp_parser && has_data) {
      call tbp_parser_task.tbp_parser {
        input:
          samplename = samplename,
          tbprofiler_json = tbprofiler.tbprofiler_output_json,
          tbprofiler_bam = tbprofiler.tbprofiler_output_bam,
          tbprofiler_bai = tbprofiler.tbprofiler_output_bai,
          coverage_bed = tbp_parser_coverage_bed,
          tngs_data = tbp_parser_tngs_data,
          min_depth = min_depth,
          min_percent_coverage = tbp_parser_min_percent_coverage,
          # the PHB tbp_parser task does not quote these, so wrap them for values with spaces
          sequencing_method = "'" + tbp_parser_sequencing_method + "'",
          operator = if defined(tbp_parser_operator) then "'" + select_first([tbp_parser_operator]) + "'" else tbp_parser_operator
      }
    }
  }
  if (call_snippy) {
    call snippy_task.snippy_variants {
      input:
        reference_genome_file = reference_genome,
        read1 = read1,
        read2 = read2,
        samplename = samplename
    }
  }
  call versioning.version_capture {
    input:
  }
  output {
    # version_capture reports the PHB base the fork sits on, not this workflow's tag
    String tbseq_grubaugh_version = "grubaugh-v1.0.1"
    String tbseq_grubaugh_phb_base = version_capture.phb_version
    String tbseq_grubaugh_analysis_date = version_capture.date
    Boolean tbseq_sufficient_data = has_data
    # alignment / read QC (raw reads)
    File tbseq_aligned_bam = tbseq_align.aligned_bam
    File tbseq_aligned_bai = tbseq_align.aligned_bai
    File tbseq_alignment_stats = tbseq_align.alignment_stats
    Int tbseq_total_reads = tbseq_align.total_reads
    Int tbseq_mapped_reads = tbseq_align.mapped_reads
    Float tbseq_pct_reads_mapped = tbseq_align.pct_reads_mapped
    Float tbseq_mean_read_length = tbseq_align.mean_read_length
    Float tbseq_mean_base_quality = tbseq_align.mean_base_quality
    String tbseq_bwa_version = tbseq_align.bwa_version
    String tbseq_samtools_version = tbseq_align.samtools_version
    # primer clipping
    File tbseq_trimmed_bam = ivar_trim.trimmed_bam
    File tbseq_trimmed_bai = ivar_trim.trimmed_bai
    File tbseq_ivar_trim_log = ivar_trim.ivar_trim_log
    Float tbseq_pct_reads_primer_trimmed = ivar_trim.pct_reads_primer_trimmed
    Int tbseq_trimmed_mapped_reads = ivar_trim.trimmed_mapped_reads
    String tbseq_ivar_version = ivar_trim.ivar_version
    File tbseq_read1_clipped = hardclip_reads.read1_clipped
    File tbseq_read2_clipped = hardclip_reads.read2_clipped
    Int tbseq_clipped_read_pairs = hardclip_reads.clipped_read_pairs
    # coverage
    File tbseq_coverage_tsv = tbseq_coverage.coverage_tsv
    File tbseq_amplicon_depth_tsv = tbseq_coverage.amplicon_depth_tsv
    File tbseq_gene_depth_tsv = tbseq_coverage.gene_depth_tsv
    Float tbseq_pct_genome_covered = tbseq_coverage.pct_genome_covered
    Float tbseq_pct_genome_min_depth = tbseq_coverage.pct_genome_min_depth
    Float tbseq_pct_genome_20x = tbseq_coverage.pct_genome_20x
    Float tbseq_mean_depth = tbseq_coverage.mean_depth
    Float tbseq_median_depth = tbseq_coverage.median_depth
    Float tbseq_mean_mapping_quality = tbseq_coverage.mean_mapping_quality
    Int tbseq_amplicons_total = tbseq_coverage.amplicons_total
    Int tbseq_amplicons_passing_min_depth = tbseq_coverage.amplicons_passing_min_depth
    # consensus and variants
    File tbseq_consensus_fasta = ivar_consensus_variants.consensus_fasta
    Float tbseq_consensus_pct_n = ivar_consensus_variants.consensus_pct_n
    File tbseq_ivar_variants_tsv = ivar_consensus_variants.ivar_variants_tsv
    Int tbseq_ivar_pass_variants = ivar_consensus_variants.ivar_pass_variants
    Int tbseq_ivar_minor_variants = ivar_consensus_variants.ivar_minor_variants
    File tbseq_bcftools_filtered_vcf = bcftools_haploid.filtered_vcf
    File tbseq_bcftools_unfiltered_vcf = bcftools_haploid.unfiltered_vcf
    Int tbseq_bcftools_num_snps = bcftools_haploid.num_snps
    Int tbseq_bcftools_num_indels = bcftools_haploid.num_indels
    String tbseq_bcftools_version = bcftools_haploid.bcftools_version
    # Mykrobe (raw reads, as in TB-seq)
    File mykrobe_csv = mykrobe_tb.mykrobe_csv
    File mykrobe_json = mykrobe_tb.mykrobe_json
    String mykrobe_species = mykrobe_tb.mykrobe_species
    String mykrobe_lineage = mykrobe_tb.mykrobe_lineage
    String mykrobe_resistant_drugs = mykrobe_tb.mykrobe_resistant_drugs
    String mykrobe_resistance_calls = mykrobe_tb.mykrobe_resistance_calls
    String mykrobe_version = mykrobe_tb.mykrobe_version
    # TBProfiler + tbp-parser (primer-clipped reads)
    File? tbprofiler_output_json = tbprofiler.tbprofiler_output_json
    File? tbprofiler_output_tsv = tbprofiler.tbprofiler_output_tsv
    File? tbprofiler_output_bam = tbprofiler.tbprofiler_output_bam
    File? tbprofiler_output_bai = tbprofiler.tbprofiler_output_bai
    File? tbprofiler_output_vcf = tbprofiler.tbprofiler_output_vcf
    String? tbprofiler_version = tbprofiler.version
    String? tbprofiler_main_lineage = tbprofiler.tbprofiler_main_lineage
    String? tbprofiler_sub_lineage = tbprofiler.tbprofiler_sub_lineage
    String? tbprofiler_dr_type = tbprofiler.tbprofiler_dr_type
    String? tbprofiler_num_dr_variants = tbprofiler.tbprofiler_num_dr_variants
    String? tbprofiler_resistance_genes = tbprofiler.tbprofiler_resistance_genes
    Float? tbprofiler_median_depth = tbprofiler.tbprofiler_median_depth
    Float? tbprofiler_pct_reads_mapped = tbprofiler.tbprofiler_pct_reads_mapped
    File? tbp_parser_lims_report_csv = tbp_parser.tbp_parser_lims_report_csv
    File? tbp_parser_laboratorian_report_csv = tbp_parser.tbp_parser_laboratorian_report_csv
    File? tbp_parser_looker_report_csv = tbp_parser.tbp_parser_looker_report_csv
    File? tbp_parser_locus_coverage_report_csv = tbp_parser.tbp_parser_locus_coverage_report_csv
    File? tbp_parser_target_coverage_report_csv = tbp_parser.tbp_parser_target_coverage_report_csv
    Float? tbp_parser_genome_percent_coverage = tbp_parser.tbp_parser_genome_percent_coverage
    Float? tbp_parser_average_genome_depth = tbp_parser.tbp_parser_average_genome_depth
    String? tbp_parser_version = tbp_parser.tbp_parser_version
    # Snippy (input for Snippy_Tree)
    File? snippy_variants_outdir_tarball = snippy_variants.snippy_variants_outdir_tarball
    File? snippy_variants_results = snippy_variants.snippy_variants_results
    String? snippy_variants_num_variants = snippy_variants.snippy_variants_num_variants
    String? snippy_variants_percent_ref_coverage = snippy_variants.snippy_variants_percent_ref_coverage
    File? snippy_variants_qc_metrics = snippy_variants.snippy_variants_qc_metrics
    String? snippy_variants_version = snippy_variants.snippy_variants_version
  }
}
