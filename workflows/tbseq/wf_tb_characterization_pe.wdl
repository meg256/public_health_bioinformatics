version 1.0

# Per-sample M. tuberculosis characterization for Illumina PE reads.
# Works on tiled-amplicon data (give primer_bed) or WGS (leave it out).
import "../../tasks/species_typing/mycobacterium/tbseq/task_fastp_tb.wdl" as fastp_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_tbseq_align.wdl" as align_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_ivar_trim.wdl" as ivar_trim_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_hardclip_reads.wdl" as hardclip_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_tbseq_coverage.wdl" as coverage_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_ivar_consensus_variants.wdl" as ivar_cv_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_bcftools_haploid.wdl" as bcftools_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_mykrobe_tb.wdl" as mykrobe_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_drprg.wdl" as drprg_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_tb_lineage_typing.wdl" as typing_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_lofreq.wdl" as lofreq_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_delly.wdl" as delly_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_tbprofiler_vcf.wdl" as tbprofiler_vcf_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_tbprofiler_summary.wdl" as tbprofiler_summary_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_ismapper.wdl" as ismapper_task
import "../../tasks/species_typing/mycobacterium/tbseq/task_tb_qc_summary.wdl" as qc_task
import "../../tasks/species_typing/mycobacterium/task_tbprofiler.wdl" as tbprofiler_task
import "../../tasks/species_typing/mycobacterium/task_tbp_parser.wdl" as tbp_parser_task
import "../../tasks/gene_typing/variant_detection/task_snippy_variants.wdl" as snippy_task
import "../../tasks/task_versioning.wdl" as versioning

workflow tb_characterization_pe {
  meta {
    description: "M. tuberculosis characterization from Illumina PE reads, amplicon or WGS"
  }
  input {
    File read1
    File read2
    String samplename
    File reference_genome # H37Rv NC_000962.3
    File? primer_bed # tiled-amplicon data: TB-seq schemes/TB.primer.bed; leave empty for WGS
    File? amplicon_bed # TB-seq schemes/TB.insert.bed
    File? resistance_regions_bed # e.g. MAGMA WHO tier 1/2 regions; per-gene depth + LoFreq regions
    File? reference_gff # amino-acid annotation in iVar variants; slow, leave empty unless needed
    # resources for individual tools
    File fastlin_barcodes # MTBC_barcodes_v3.tsv (github.com/rderelle/barcodes-fastlin)
    File drprg_index # mtb-20230308.tar.gz (github.com/mbhall88/drprg-index)
    File? pathotypr_markers # Zenodo 10.5281/zenodo.19210043; pathotypr runs only if markers + reference given
    File? pathotypr_reference
    File? ismapper_is_query_fasta # MAGMA IS_Queries_Mtb.multi.fasta
    File? ismapper_reference_genbank # MAGMA NC-000962-3-H37Rv.gb
    # switches
    Boolean call_tbp_parser = true
    Boolean call_bcftools = true
    # LoFreq is off by default. Genome-wide at amplicon depths it reports hundreds of
    # low-frequency calls that no other caller corroborates, so it also needs
    # resistance_regions_bed to run at all. lofreq_status says what it did.
    Boolean call_lofreq = false
    Boolean call_delly = true
    # default on for WGS, off for amplicon data: SpoTyping needs the DR repeat and RD-Analyzer
    # reads amplicon gaps as deletions
    Boolean? call_spotyping
    Boolean? call_rdanalyzer
    Boolean call_ismapper = false # IS6110 mapping is meaningful for WGS; set true for culture WGS
    Boolean call_snippy = true
    # thresholds
    Int min_depth = 10
    Float qc_min_pct_genome_covered = 90
    # Below this a sample has nothing to interpret (a clean NTC sits near 0.001). Alignment,
    # coverage, species ID and QC still run, so the sample is shown to be empty; every tool
    # that assigns a lineage, calls resistance or writes a report is skipped.
    Float min_pct_genome_for_reports = 1.0
    # tbp-parser
    File? tbp_parser_coverage_bed
    Boolean tbp_parser_tngs_data = false # tNGS mode is for targeted panels, not whole-genome tiling
    Float? tbp_parser_min_percent_coverage # tbp-parser default 1.0
    String? tbp_parser_operator
    String? tbp_parser_sequencing_method
  }
  Boolean amplicon = defined(primer_bed)
  Boolean run_spotyping = select_first([call_spotyping, !amplicon])
  Boolean run_rdanalyzer = select_first([call_rdanalyzer, !amplicon])

  call fastp_task.fastp_tb {
    input:
      read1 = read1,
      read2 = read2,
      samplename = samplename
  }
  call align_task.tbseq_align {
    input:
      read1 = fastp_tb.read1_clean,
      read2 = fastp_tb.read2_clean,
      samplename = samplename,
      reference_genome = reference_genome
  }
  if (amplicon) {
    call ivar_trim_task.ivar_trim {
      input:
        aligned_bam = tbseq_align.aligned_bam,
        samplename = samplename,
        primer_bed = select_first([primer_bed])
    }
    call hardclip_task.hardclip_reads {
      input:
        trimmed_bam = ivar_trim.trimmed_bam,
        samplename = samplename
    }
  }
  File analysis_bam = select_first([ivar_trim.trimmed_bam, tbseq_align.aligned_bam])
  File analysis_bai = select_first([ivar_trim.trimmed_bai, tbseq_align.aligned_bai])
  File analysis_read1 = select_first([hardclip_reads.read1_clipped, fastp_tb.read1_clean])
  File analysis_read2 = select_first([hardclip_reads.read2_clipped, fastp_tb.read2_clean])

  call coverage_task.tbseq_coverage {
    input:
      bam = analysis_bam,
      bai = analysis_bai,
      samplename = samplename,
      amplicon_bed = amplicon_bed,
      gene_bed = resistance_regions_bed,
      min_depth = min_depth
  }
  Boolean has_data = tbseq_coverage.pct_genome_covered >= min_pct_genome_for_reports

  # Mykrobe runs on every sample: on an empty one "Unknown" is the answer we want from a control.
  call mykrobe_task.mykrobe_tb {
    input:
      read1 = analysis_read1,
      read2 = analysis_read2,
      samplename = samplename
  }

  # Everything that assigns a lineage, calls resistance or writes a report. LoFreq, Delly and
  # Dr. PRG abort outright on a BAM with no reads; the rest would report on an empty sample.
  if (has_data) {
    call ivar_cv_task.ivar_consensus_variants {
      input:
        trimmed_bam = analysis_bam,
        trimmed_bai = analysis_bai,
        samplename = samplename,
        reference_genome = reference_genome,
        reference_gff = reference_gff
    }
    if (call_bcftools) {
      call bcftools_task.bcftools_haploid {
        input:
          bam = analysis_bam,
          bai = analysis_bai,
          samplename = samplename,
          reference_genome = reference_genome
      }
    }
    # resistance + lineage: TBProfiler (with experimental spoligotyping) and internal reports
    call tbprofiler_task.tbprofiler {
      input:
        read1 = analysis_read1,
        read2 = analysis_read2,
        samplename = samplename,
        additional_parameters = "--spoligotype"
    }
    call tbprofiler_summary_task.tbprofiler_summary {
      input:
        tbprofiler_json = tbprofiler.tbprofiler_output_json,
        samplename = samplename
    }
    if (call_tbp_parser) {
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
          sequencing_method = "'" + select_first([tbp_parser_sequencing_method, if amplicon then "Tiled amplicon (Illumina)" else "WGS (Illumina)"]) + "'",
          operator = if defined(tbp_parser_operator) then "'" + select_first([tbp_parser_operator]) + "'" else tbp_parser_operator
      }
    }
    call drprg_task.drprg {
      input:
        read1 = analysis_read1,
        read2 = analysis_read2,
        samplename = samplename,
        drprg_index = drprg_index
    }
    # lineage / mixed infection
    call typing_task.fastlin {
      input:
        read1 = analysis_read1,
        read2 = analysis_read2,
        samplename = samplename,
        barcodes = fastlin_barcodes
    }
    if (defined(pathotypr_markers) && defined(pathotypr_reference)) {
      call typing_task.pathotypr {
        input:
          read1 = analysis_read1,
          read2 = analysis_read2,
          samplename = samplename,
          markers = select_first([pathotypr_markers]),
          marker_reference = select_first([pathotypr_reference])
      }
    }
    if (run_spotyping) {
      call typing_task.spotyping {
        input:
          read1 = analysis_read1,
          read2 = analysis_read2,
          samplename = samplename
      }
    }
    if (run_rdanalyzer) {
      call typing_task.rdanalyzer {
        input:
          read1 = analysis_read1,
          read2 = analysis_read2,
          samplename = samplename
      }
    }
    # minor variants (heteroresistance) and structural variants, annotated with TBProfiler
    if (call_lofreq && defined(resistance_regions_bed)) {
      call lofreq_task.lofreq {
        input:
          bam = analysis_bam,
          bai = analysis_bai,
          samplename = samplename,
          reference_genome = reference_genome,
          regions_bed = resistance_regions_bed
      }
      call tbprofiler_vcf_task.tbprofiler_vcf as tbprofiler_lofreq {
        input:
          vcf = lofreq.lofreq_filtered_vcf,
          samplename = samplename,
          suffix = "lofreq"
      }
    }
    if (call_delly) {
      call delly_task.delly {
        input:
          bam = analysis_bam,
          bai = analysis_bai,
          samplename = samplename,
          reference_genome = reference_genome
      }
      call tbprofiler_vcf_task.tbprofiler_vcf as tbprofiler_delly {
        input:
          vcf = delly.delly_bcf,
          samplename = samplename,
          suffix = "delly"
      }
    }
    if (call_ismapper && defined(ismapper_is_query_fasta) && defined(ismapper_reference_genbank)) {
      call ismapper_task.ismapper {
        input:
          read1 = fastp_tb.read1_clean,
          read2 = fastp_tb.read2_clean,
          samplename = samplename,
          is_query_fasta = select_first([ismapper_is_query_fasta]),
          reference_genbank = select_first([ismapper_reference_genbank])
      }
    }
    if (call_snippy) {
      call snippy_task.snippy_variants {
        input:
          reference_genome_file = reference_genome,
          read1 = analysis_read1,
          read2 = analysis_read2,
          samplename = samplename
      }
    }
  }

  # say why LoFreq did or did not run, rather than leaving its outputs silently empty
  String lofreq_status = if !call_lofreq then "off"
    else if !has_data then "skipped: insufficient data"
    else if !defined(resistance_regions_bed) then "skipped: resistance_regions_bed is required when call_lofreq is true"
    else "run"

  call qc_task.tb_qc_summary {
    input:
      median_depth = tbseq_coverage.median_depth,
      pct_genome_min_depth = tbseq_coverage.pct_genome_min_depth,
      pct_reads_mapped = tbseq_align.pct_reads_mapped,
      consensus_pct_n = ivar_consensus_variants.consensus_pct_n,
      species_call = mykrobe_tb.mykrobe_species,
      mixed_infection = fastlin.fastlin_mixture,
      min_median_depth = min_depth,
      min_pct_genome_covered = qc_min_pct_genome_covered
  }
  call versioning.version_capture {
    input:
  }
  output {
    # version_capture reports the PHB base the fork sits on, not this workflow's tag
    String tb_characterization_version = "tbchar-v1.1.0"
    String tb_characterization_phb_base = version_capture.phb_version
    String tb_characterization_analysis_date = version_capture.date
    Boolean tb_sufficient_data = has_data
    String tb_lofreq_status = lofreq_status
    # QC
    String tb_qc_status = tb_qc_summary.tb_qc_status
    String tb_qc_reasons = tb_qc_summary.tb_qc_reasons
    File fastp_html = fastp_tb.fastp_html
    File fastp_json = fastp_tb.fastp_json
    Int fastp_raw_reads = fastp_tb.fastp_raw_reads
    Int fastp_clean_reads = fastp_tb.fastp_clean_reads
    Float fastp_raw_q30_rate = fastp_tb.fastp_raw_q30_rate
    Float fastp_clean_q30_rate = fastp_tb.fastp_clean_q30_rate
    Float fastp_clean_gc_content = fastp_tb.fastp_clean_gc_content
    String fastp_version = fastp_tb.fastp_version
    Float tbseq_pct_reads_mapped = tbseq_align.pct_reads_mapped
    Float? tbseq_pct_reads_primer_trimmed = ivar_trim.pct_reads_primer_trimmed
    Int? tbseq_clipped_read_pairs = hardclip_reads.clipped_read_pairs
    File analysis_bam_file = analysis_bam
    File analysis_bai_file = analysis_bai
    File? read1_clipped = hardclip_reads.read1_clipped
    File? read2_clipped = hardclip_reads.read2_clipped
    File tbseq_coverage_tsv = tbseq_coverage.coverage_tsv
    File tbseq_amplicon_depth_tsv = tbseq_coverage.amplicon_depth_tsv
    File tbseq_gene_depth_tsv = tbseq_coverage.gene_depth_tsv
    Float tbseq_pct_genome_covered = tbseq_coverage.pct_genome_covered
    Float tbseq_pct_genome_min_depth = tbseq_coverage.pct_genome_min_depth
    Float tbseq_median_depth = tbseq_coverage.median_depth
    Float tbseq_mean_depth = tbseq_coverage.mean_depth
    Float tbseq_mean_mapping_quality = tbseq_coverage.mean_mapping_quality
    Int tbseq_amplicons_total = tbseq_coverage.amplicons_total
    Int tbseq_amplicons_passing_min_depth = tbseq_coverage.amplicons_passing_min_depth
    # consensus and variants
    File? consensus_fasta = ivar_consensus_variants.consensus_fasta
    Float? consensus_pct_n = ivar_consensus_variants.consensus_pct_n
    File? ivar_variants_tsv = ivar_consensus_variants.ivar_variants_tsv
    Int? ivar_pass_variants = ivar_consensus_variants.ivar_pass_variants
    File? bcftools_filtered_vcf = bcftools_haploid.filtered_vcf
    File? bcftools_unfiltered_vcf = bcftools_haploid.unfiltered_vcf
    Int? bcftools_num_snps = bcftools_haploid.num_snps
    Int? bcftools_num_indels = bcftools_haploid.num_indels
    String? bcftools_version = bcftools_haploid.bcftools_version
    # TBProfiler
    File? tbprofiler_output_json = tbprofiler.tbprofiler_output_json
    File? tbprofiler_output_tsv = tbprofiler.tbprofiler_output_tsv
    File? tbprofiler_output_bam = tbprofiler.tbprofiler_output_bam
    File? tbprofiler_output_bai = tbprofiler.tbprofiler_output_bai
    String? tbprofiler_version = tbprofiler.version
    String? tbprofiler_main_lineage = tbprofiler.tbprofiler_main_lineage
    String? tbprofiler_sub_lineage = tbprofiler.tbprofiler_sub_lineage
    String? tbprofiler_dr_type = tbprofiler.tbprofiler_dr_type
    String? tbprofiler_num_dr_variants = tbprofiler.tbprofiler_num_dr_variants
    String? tbprofiler_resistance_genes = tbprofiler.tbprofiler_resistance_genes
    Float? tbprofiler_median_depth = tbprofiler.tbprofiler_median_depth
    Float? tbprofiler_pct_reads_mapped = tbprofiler.tbprofiler_pct_reads_mapped
    String? tbprofiler_species = tbprofiler_summary.tbprofiler_species
    String? tbprofiler_resistance_by_drug = tbprofiler_summary.tbprofiler_resistance_by_drug
    String? tbprofiler_minor_dr_variants = tbprofiler_summary.tbprofiler_minor_dr_variants
    String? tbprofiler_spoligotype_octal = tbprofiler_summary.tbprofiler_spoligotype_octal
    String? tbprofiler_spoligotype_binary = tbprofiler_summary.tbprofiler_spoligotype_binary
    String? tbprofiler_spoligotype_sit = tbprofiler_summary.tbprofiler_spoligotype_sit
    String? tbprofiler_spoligotype_family = tbprofiler_summary.tbprofiler_spoligotype_family
    # tbp-parser
    File? tbp_parser_lims_report_csv = tbp_parser.tbp_parser_lims_report_csv
    File? tbp_parser_laboratorian_report_csv = tbp_parser.tbp_parser_laboratorian_report_csv
    File? tbp_parser_looker_report_csv = tbp_parser.tbp_parser_looker_report_csv
    File? tbp_parser_locus_coverage_report_csv = tbp_parser.tbp_parser_locus_coverage_report_csv
    File? tbp_parser_target_coverage_report_csv = tbp_parser.tbp_parser_target_coverage_report_csv
    Float? tbp_parser_genome_percent_coverage = tbp_parser.tbp_parser_genome_percent_coverage
    Float? tbp_parser_average_genome_depth = tbp_parser.tbp_parser_average_genome_depth
    String? tbp_parser_version = tbp_parser.tbp_parser_version
    # Mykrobe (runs on every sample)
    File mykrobe_csv = mykrobe_tb.mykrobe_csv
    String mykrobe_species = mykrobe_tb.mykrobe_species
    String mykrobe_lineage = mykrobe_tb.mykrobe_lineage
    String mykrobe_resistant_drugs = mykrobe_tb.mykrobe_resistant_drugs
    String mykrobe_resistance_calls = mykrobe_tb.mykrobe_resistance_calls
    String mykrobe_version = mykrobe_tb.mykrobe_version
    # Dr. PRG
    File? drprg_tsv = drprg.drprg_tsv
    File? drprg_json = drprg.drprg_json
    String? drprg_resistance = drprg.drprg_resistance
    String? drprg_failed_drugs = drprg.drprg_failed_drugs
    String? drprg_absent_genes = drprg.drprg_absent_genes
    String? drprg_version = drprg.drprg_version
    # lineage / mixture / RD / spoligotype
    File? fastlin_tsv = fastlin.fastlin_tsv
    String? fastlin_lineages = fastlin.fastlin_lineages
    String? fastlin_mixture = fastlin.fastlin_mixture
    String? fastlin_version = fastlin.fastlin_version
    File? pathotypr_summary = pathotypr.pathotypr_summary
    String? pathotypr_version = pathotypr.pathotypr_version
    String? spotyping_octal = spotyping.spotyping_octal
    String? spotyping_binary = spotyping.spotyping_binary
    String? rdanalyzer_prediction = rdanalyzer.rdanalyzer_prediction
    File? rdanalyzer_result = rdanalyzer.rdanalyzer_result
    # minor variants and structural variants
    File? lofreq_filtered_vcf = lofreq.lofreq_filtered_vcf
    Int? lofreq_num_minor_variants = lofreq.lofreq_num_minor_variants
    String? lofreq_dr_variants = tbprofiler_lofreq.tbprofiler_vcf_resistance
    Int? lofreq_num_dr_variants = tbprofiler_lofreq.tbprofiler_vcf_num_dr_variants
    File? delly_bcf = delly.delly_bcf
    String? delly_dr_variants = tbprofiler_delly.tbprofiler_vcf_resistance
    Int? delly_num_dr_variants = tbprofiler_delly.tbprofiler_vcf_num_dr_variants
    File? ismapper_summary = ismapper.ismapper_summary
    File? ismapper_insertions = ismapper.ismapper_insertions
    Int? ismapper_total_insertions = ismapper.ismapper_total_insertions
    # Snippy (input for Snippy_Tree)
    File? snippy_variants_outdir_tarball = snippy_variants.snippy_variants_outdir_tarball
    File? snippy_variants_results = snippy_variants.snippy_variants_results
    String? snippy_variants_num_variants = snippy_variants.snippy_variants_num_variants
    String? snippy_variants_percent_ref_coverage = snippy_variants.snippy_variants_percent_ref_coverage
    String? snippy_variants_version = snippy_variants.snippy_variants_version
  }
}
