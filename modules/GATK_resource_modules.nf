/*
 * ==========================================================================
 *  Reference genome and GATK known-sites resources
 * ==========================================================================
 *
 *  These processes unpack hg19 reference data that ships inside the
 *  'oliversi/hg19' container at /data.
 *
 *  Two changes from the original worth knowing about:
 *
 *  1. Each process now emits ONE tuple containing the data file together
 *     with its index, instead of several independent file outputs.
 *     In the original, REFERENCE_GENOME emitted .fasta, .dict and .fai as
 *     out[0], out[1], out[2], and main.nf then passed out[1] into an input
 *     called `fasta_fai` and out[2] into one called `fasta_dict` - i.e. the
 *     dict and the fai were swapped. It happened to work, because Nextflow
 *     stages files under their original names and GATK finds them by name,
 *     but any later edit to those argument lists would have broken silently.
 *     A tuple makes the grouping explicit and un-swappable.
 *
 *  2. `path` replaces the deprecated `file` qualifier throughout.
 *
 *  NOTE: these processes are not cached between runs by default. If you run
 *  the pipeline often, consider downloading the bundle once and pointing
 *  params at local copies instead - unpacking ~30 GB of VCFs on every run is
 *  the single slowest part of this pipeline.
 */


process REFERENCE_GENOME {
    label 'resource'
    publishDir "${params.outdir}/reference", mode: 'copy'

    output:
    tuple path("ucsc.hg19.fasta"), path("ucsc.hg19.fasta.fai"), path("ucsc.hg19.dict"), emit: fasta

    script:
    """
    gunzip -dc /data/ucsc.hg19.fasta.gz     > ucsc.hg19.fasta
    gunzip -dc /data/ucsc.hg19.fasta.fai.gz > ucsc.hg19.fasta.fai
    gunzip -dc /data/ucsc.hg19.dict.gz      > ucsc.hg19.dict
    """
}


process DBSNP {
    label 'resource'
    publishDir "${params.outdir}/reference", mode: 'copy'

    output:
    tuple path("dbsnp_138.hg19.vcf"), path("dbsnp_138.hg19.vcf.idx"), emit: vcf

    script:
    """
    gunzip -dc /data/dbsnp_138.hg19.vcf.gz     > dbsnp_138.hg19.vcf
    gunzip -dc /data/dbsnp_138.hg19.vcf.idx.gz > dbsnp_138.hg19.vcf.idx
    """
}


process GOLDEN_INDEL {
    label 'resource'
    publishDir "${params.outdir}/reference", mode: 'copy'

    output:
    tuple path("Mills_and_1000G_gold_standard.indels.hg19.sites.vcf"),
          path("Mills_and_1000G_gold_standard.indels.hg19.sites.vcf.idx"), emit: vcf

    script:
    """
    gunzip -dc /data/Mills_and_1000G_gold_standard.indels.hg19.sites.vcf.gz \\
        > Mills_and_1000G_gold_standard.indels.hg19.sites.vcf
    gunzip -dc /data/Mills_and_1000G_gold_standard.indels.hg19.sites.vcf.idx.gz \\
        > Mills_and_1000G_gold_standard.indels.hg19.sites.vcf.idx
    """
}


process HAPMAP {
    label 'resource'
    publishDir "${params.outdir}/reference", mode: 'copy'

    output:
    tuple path("hapmap_3.3.hg19.sites.vcf"), path("hapmap_3.3.hg19.sites.vcf.idx"), emit: vcf

    script:
    """
    gunzip -dc /data/hapmap_3.3.hg19.sites.vcf.gz     > hapmap_3.3.hg19.sites.vcf
    gunzip -dc /data/hapmap_3.3.hg19.sites.vcf.idx.gz > hapmap_3.3.hg19.sites.vcf.idx
    """
}


process OMNI {
    label 'resource'
    publishDir "${params.outdir}/reference", mode: 'copy'

    output:
    tuple path("1000G_omni2.5.hg19.sites.vcf"), path("1000G_omni2.5.hg19.sites.vcf.idx"), emit: vcf

    script:
    """
    gunzip -dc /data/1000G_omni2.5.hg19.sites.vcf.gz     > 1000G_omni2.5.hg19.sites.vcf
    gunzip -dc /data/1000G_omni2.5.hg19.sites.vcf.idx.gz > 1000G_omni2.5.hg19.sites.vcf.idx
    """
}


process PHASE1_SNPS {
    label 'resource'
    publishDir "${params.outdir}/reference", mode: 'copy'

    output:
    tuple path("1000G_phase1.snps.high_confidence.hg19.sites.vcf"),
          path("1000G_phase1.snps.high_confidence.hg19.sites.vcf.idx"), emit: vcf

    script:
    """
    gunzip -dc /data/1000G_phase1.snps.high_confidence.hg19.sites.vcf.gz \\
        > 1000G_phase1.snps.high_confidence.hg19.sites.vcf
    gunzip -dc /data/1000G_phase1.snps.high_confidence.hg19.sites.vcf.idx.gz \\
        > 1000G_phase1.snps.high_confidence.hg19.sites.vcf.idx
    """
}


/*
 *  BWA index.
 *
 *  The original emitted a tuple of (val, amb, ann, bwt, pac, sa) and main.nf
 *  then fed that tuple into a BWA input declared as a single `file`. A tuple
 *  channel cannot satisfy a single-file input - Nextflow raises a cardinality
 *  error at launch. Emitting a flat collection of paths and declaring the
 *  matching input as `path` fixes it: all five files are staged into the task
 *  directory alongside the FASTA, which is all bwa needs.
 */
process BWA_INDEX {
    label 'resource'
    publishDir "${params.outdir}/reference", mode: 'copy'

    output:
    path "ucsc.hg19.fasta.{amb,ann,bwt,pac,sa}", emit: index

    script:
    """
    gunzip -dc /data/ucsc.hg19.fasta.amb.gz > ucsc.hg19.fasta.amb
    gunzip -dc /data/ucsc.hg19.fasta.ann.gz > ucsc.hg19.fasta.ann
    gunzip -dc /data/ucsc.hg19.fasta.bwt.gz > ucsc.hg19.fasta.bwt
    gunzip -dc /data/ucsc.hg19.fasta.pac.gz > ucsc.hg19.fasta.pac
    gunzip -dc /data/ucsc.hg19.fasta.sa.gz  > ucsc.hg19.fasta.sa
    """
}


/*
 *  Bowtie2 index.
 *
 *  Same fix as BWA_INDEX. The original emitted six separate file outputs and
 *  the BOWTIE process declared six separate file inputs, but main.nf called
 *  BOWTIE with only two arguments (BOWTIE_INDEX.out and the reads), so
 *  Nextflow aborted with "process declares 7 input channels but 2 were
 *  specified". This emits one collection, matched by one `path` input.
 *
 *  This process was in process_modules.nf in the original; it belongs here
 *  with the other reference-data processes.
 */
process BOWTIE_INDEX {
    label 'bowtie'
    publishDir "${params.outdir}/reference", mode: 'copy'

    output:
    path "index_file.*.bt2", emit: index

    script:
    """
    gunzip -dc /data/index_file.1.bt2.gz     > index_file.1.bt2
    gunzip -dc /data/index_file.2.bt2.gz     > index_file.2.bt2
    gunzip -dc /data/index_file.3.bt2.gz     > index_file.3.bt2
    gunzip -dc /data/index_file.4.bt2.gz     > index_file.4.bt2
    gunzip -dc /data/index_file.rev.1.bt2.gz > index_file.rev.1.bt2
    gunzip -dc /data/index_file.rev.2.bt2.gz > index_file.rev.2.bt2
    """
}
