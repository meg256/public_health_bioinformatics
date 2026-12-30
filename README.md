# Public Health Bioinformatics (PHB) - MASPHL TB fork

A fork of [Theiagen Genomics' Public Health Bioinformatics repository](https://github.com/theiagen/public_health_bioinformatics),
based on PHB v4.2.0, with three workflows added or modified for culture-free tiled-amplicon
sequencing of *Mycobacterium tuberculosis*.

Everything else in this repository is unmodified PHB. Theiagen's documentation for the stock
workflows is at <https://theiagen.github.io/public_health_bioinformatics/latest/>.

## Why this fork exists

We sequence *M. tuberculosis* directly from clinical specimens using the tiled-amplicon panel
developed by the Grubaugh lab at Yale, which skips culture and so turns results around in days
rather than weeks. Stock TheiaProk assumes shotgun WGS and has no concept of amplicon primers, so
primer-derived bases end up in variant calls, and the assembly-based QC metrics do not mean much
for partial-genome amplicon data.

The three workflows here address that, and let us compare our current pipeline against the one the
panel was published with:

1. A primer-clipping version of TheiaProk, so our existing TheiaProk outputs and reports stay valid
   on amplicon data.
2. A faithful re-implementation of the published Grubaugh lab analysis, as a reference point.
3. A broader characterization workflow that runs several resistance and lineage callers side by
   side, for method development and for deciding what we want to report.

## Added and modified workflows

All three register as separate Dockstore workflows from `.dockstore.yml`.

### TheiaProk_Illumina_PE_PHB_PrimerClip

`workflows/theiaprok/wf_theiaprok_illumina_pe.wdl`

Stock TheiaProk_Illumina_PE with an optional coordinate-based primer-clipping step added to read
QC. Supply `primer_bed` and `primer_clip_reference` and reads are aligned with BWA, clipped with
`samtools ampliconclip --hard-clip --both-ends`, and converted back to FASTQ before assembly,
TBProfiler and everything else downstream. Leave those inputs empty and the workflow behaves
exactly like stock TheiaProk. Adds the `ampliconclip_stats` and `samtools_version_primer_clip`
outputs.

### TBseq_Grubaugh_PE

`workflows/tbseq/wf_tbseq_grubaugh_pe.wdl`

A re-implementation of the Grubaugh lab's own analysis for this panel, so we can compare our
results against the published method on the same data.

Steps, following `pipelines/alignment_calling` in their repository:

- BWA-MEM to H37Rv (NC_000962.3), no pre-trimming
- `ivar trim -e` for primer clipping and quality trimming
- `samtools coverage -q 60 -Q 13` for coverage, including mean MAPQ
- `samtools mpileup` into `ivar consensus -t 0.2 -m 20` and `ivar variants -q 20 -t 0.2 -m 20`
- `bcftools mpileup/call --ploidy 1`, filtered on `QUAL>10 & DP>10`
- Mykrobe on raw reads
- Snippy on raw reads, for Snippy_Tree

Added on top of their pipeline: TBProfiler and tbp-parser run on the primer-clipped reads, so this
workflow also produces our LIMS and laboratorian reports.

Differences from their Snakemake worth knowing about: bcftools calls each sample separately rather
than jointly; the BAM is sorted before `ivar trim`; the primer BED contig name is rewritten to match
the reference; and per-amplicon and per-gene depth are re-implemented, because the `stats.smk` rules
their Snakefile includes are not in the released repository.

### TB_Characterization_PE

`workflows/tbseq/wf_tb_characterization_pe.wdl`

A wider characterization workflow that runs multiple callers on the same sample so their calls can
be compared. Supply `primer_bed` for amplicon data, or leave it out for WGS.

- QC and trimming: fastp, then BWA-MEM, then iVar primer clipping if `primer_bed` is given
- Coverage: genome, per-amplicon and per-gene depth and breadth
- Resistance: TBProfiler with tbp-parser reports, Mykrobe, Dr. PRG, plus LoFreq minor variants and
  Delly structural variants each annotated for resistance by TBProfiler
- Lineage and typing: TBProfiler, Mykrobe, fastlin (including mixed-infection detection),
  pathotypr (optional), SpoTyping and RD-Analyzer
- IS6110 insertion sites with ISMapper (optional, off by default)
- Consensus with iVar
- A `tb_qc_status` PASS/WARN/FAIL call with reasons
- Snippy, for Snippy_Tree

SpoTyping and RD-Analyzer default to on for WGS and off for amplicon data, because the DR repeat
region is excluded from the panel and RD-Analyzer reads amplicon dropouts as deletions. Both can be
forced on. Dr. PRG can report a gene as absent, and call resistance from that, when the gene is only
partly covered by amplicons, so check `drprg_absent_genes` before acting on one of its calls.

## Set-level analysis

Both TB workflows output `snippy_variants_outdir_tarball`. Feed that to the stock
**Snippy_Tree_PHB** workflow already in this repository for the alignment, tree and SNP distance
matrix. Mask PE/PPE and repeat regions with `snippy_core_bed` so those regions do not inflate SNP
distances.

## Reference files

These are not stored in the repository. Upload them to the workspace bucket and pass them as inputs.

| Input | File | Source |
| --- | --- | --- |
| `reference_genome`, `primer_clip_reference` | H37Rv NC_000962.3 FASTA | [YSPH_TBseq](https://github.com/cck42/YSPH_TBseq) `refs/TB.reference.fa` |
| `primer_bed` | 5,128 primers | YSPH_TBseq `schemes/TB.primer.bed` |
| `amplicon_bed` | 2,564 amplicon inserts | YSPH_TBseq `schemes/TB.insert.bed` |
| `resistance_regions_bed` | WHO tier 1 and 2 gene BED | [tbp-parser](https://github.com/theiagen/tbp-parser) `tbdb.bed`, contig renamed to NC_000962.3 |
| `snippy_core_bed` | PE/PPE, repeat and phage mask | [MAGMA](https://github.com/TORCH-Consortium/MAGMA) `UVP_List_of_Excluded_loci.list`, converted to BED |
| `fastlin_barcodes` | MTBC_barcodes_v3.tsv | [barcodes-fastlin](https://github.com/rderelle/barcodes-fastlin) |
| `drprg_index` | mtb-20230308.tar.gz | [drprg-index](https://github.com/mbhall88/drprg-index) |
| `ismapper_is_query_fasta`, `ismapper_reference_genbank` | IS6110 query, H37Rv GenBank | MAGMA `resources/` |
| `pathotypr_markers`, `pathotypr_reference` | marker panel and its reference | [Zenodo](https://doi.org/10.5281/zenodo.19210043) |

`reference_gff` is optional and best left empty. iVar's amino-acid annotation is very slow on a
whole-genome pileup, the Grubaugh pipeline does not use it, and TBProfiler, Mykrobe and tbp-parser
already report amino-acid changes for the resistance genes.

tbp-parser runs in WGS mode by default in both TB workflows. Its tNGS mode is built for targeted
panels, and this scheme tiles the whole genome. Amplicon dropouts make tbp-parser's default
requirement of 100 percent gene breadth strict, so `tbp_parser_min_percent_coverage = 0.9` is often
a better fit.

## References

The amplicon panel and the pipeline that TBseq_Grubaugh_PE reproduces:

- Kalinich CC, Gonzalez FL, Osmaston A, et al. A tiled amplicon protocol for culture-free
  whole-genome sequencing of *Mycobacterium tuberculosis* from clinical specimens.
  *Journal of Clinical Microbiology* 64(3), 2026. <https://doi.org/10.1128/jcm.01823-25>
- Preprint: Tiled amplicon sequencing enables culture-free whole-genome sequencing of pathogenic
  bacteria from clinical specimens. *bioRxiv*, 2024. <https://doi.org/10.1101/2024.12.19.629550>
- Kalinich CC. Culture-free whole genome sequencing of *Mycobacterium tuberculosis* from clinical
  specimens. Yale MD thesis, 2025. <https://elischolar.library.yale.edu/ymtdl/4325>
- Code and primer schemes: <https://github.com/cck42/YSPH_TBseq>
- Raw data: BioProject [PRJNA1280504](https://www.ncbi.nlm.nih.gov/bioproject/1280504)

Tools used by TB_Characterization_PE that are not part of stock PHB:

- TBProfiler: <https://github.com/jodyphelan/TBProfiler>
- tbp-parser: <https://github.com/theiagen/tbp-parser>
- Mykrobe: <https://github.com/Mykrobe-tools/mykrobe>
- Dr. PRG: <https://github.com/mbhall88/drprg>
- fastlin: <https://github.com/rderelle/fastlin>
- pathotypr: <https://github.com/PathoGenOmics-Lab/pathotypr>
- SpoTyping: <https://github.com/xiaeryu/SpoTyping-v2.0>
- RD-Analyzer: <https://github.com/xiaeryu/RD-Analyzer>
- LoFreq: <https://github.com/CSB5/lofreq>
- Delly: <https://github.com/dellytools/delly>
- ISMapper: <https://github.com/jhawkey/IS_mapper>
- MAGMA, the source of the LoFreq, Delly, ISMapper, SpoTyping and RD-Analyzer settings and of the
  sample QC thresholds: <https://github.com/TORCH-Consortium/MAGMA>

## Credits

PHB is developed and maintained by [Theiagen Genomics](https://theiagen.com/). Full authorship,
contributor list and contribution guidelines are in the
[upstream repository](https://github.com/theiagen/public_health_bioinformatics) and its
[documentation](https://theiagen.github.io/public_health_bioinformatics/latest/). PHB uses Docker
images from [StaPH-B Docker Builds](https://github.com/StaPH-B/docker-builds), and originated from
collaborative work with Andrew Lang's [Genomic Analysis WDL workflows](https://github.com/AndrewLangvt/genomic_analyses).

Please cite PHB when publishing work that uses any of these workflows:

> Libuit KG, Doughty EL, Otieno JR, Ambrosio F, Kapsak CJ, Smith EA, Wright SM, et al. Accelerating
> bioinformatics implementation in public health. *Microbial Genomics* 9(7), 2023.
> <https://doi.org/10.1099/mgen.0.001051>

Questions about stock PHB workflows should go to Theiagen
(<support@theiagen.com>, or a [GitHub issue](https://github.com/theiagen/public_health_bioinformatics/issues/new))
rather than to this fork. Questions about the three workflows above belong here.
