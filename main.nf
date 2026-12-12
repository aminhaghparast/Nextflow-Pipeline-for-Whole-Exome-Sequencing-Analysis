#!/usr/bin/env nextflow

/*
 * ==========================================================================
 *  Whole Exome Sequencing (WES) pipeline - GATK best practice
 * ==========================================================================
 *
 *  Reads -> QC -> trimming -> alignment -> BAM processing -> BQSR ->
 *  variant calling -> filtering -> annotation
 *
 *  Trimming  : fastp | trimmomatic      (--trimming)
 *  Alignment : bwa   | bowtie2          (--alignment)
 *  Filtering : hard  | vqsr | both      (--filtering)
 */

nextflow.enable.dsl = 2


/* --------------------------------------------------------------------------
 *  Parameters
 *
 *  Every parameter the pipeline uses is declared here with a default.
 *  (In the original, params.rg, params.samplename and params.ontreads were
 *  referenced in the processes but never declared anywhere, so they resolved
 *  to null at runtime.)
 * ------------------------------------------------------------------------ */

// --- input / output ---
params.reads      = "$projectDir/reads/*_{1,2}.fastq.gz"
params.outdir     = "./Results"

// --- reference / resource files ---
params.adapter    = "$projectDir/data/bed_files/adapter.fa"   // for trimmomatic ILLUMINACLIP
params.interval   = "$projectDir/data/bed_files/S31285117_Padded.bed"  // capture kit BED; set to null to disable -L
params.humandb    = "/opt/annovar/humandb"                    // ANNOVAR database dir inside the container

// --- workflow choices ---
params.trimming   = null        // 'fastp' | 'trimmomatic'
params.alignment  = null        // 'bwa'   | 'bowtie'
params.filtering  = 'hard'      // 'hard'  | 'vqsr' | 'both'

// --- read group metadata (written into the BAM by bwa / picard) ---
params.platform   = 'ILLUMINA'
params.library    = 'SureSelectV7'
params.unit       = 'novaseq6000'

// --- misc ---
params.ontreads   = false       // true -> lower fastp quality cutoff for ONT-style reads
params.help       = false


/* --------------------------------------------------------------------------
 *  Help message
 * ------------------------------------------------------------------------ */

def helpMessage() {
    log.info """
    ====================================================================
     Whole Exome Sequencing Pipeline
    ====================================================================

    USAGE:
      nextflow run main.nf -profile docker \\
          --reads 'reads/*_{1,2}.fastq.gz' \\
          --trimming fastp \\
          --alignment bwa

    Mandatory:
      --trimming     STR   Trimming tool: 'fastp' or 'trimmomatic'
      --alignment    STR   Aligner: 'bwa' or 'bowtie'

    Optional:
      --reads        GLOB  Paired FASTQ glob (default: ${params.reads})
      --outdir       DIR   Output directory (default: ${params.outdir})
      --filtering    STR   'hard', 'vqsr' or 'both' (default: ${params.filtering})
      --interval     FILE  Capture-kit BED for -L (default: the bundled BED)
                           Pass --interval null to call over the whole genome.
      --adapter      FILE  Adapter FASTA for trimmomatic
      --humandb      DIR   ANNOVAR humandb directory
      --ontreads     BOOL  Use a lower fastp quality cutoff (default: false)

    Profiles:
      -profile docker | singularity | podman
    ====================================================================
    """.stripIndent()
}

if (params.help) {
    helpMessage()
    exit 0            // 0, not 1 - asking for help is not an error
}


/* --------------------------------------------------------------------------
 *  Validate the parameters BEFORE any process is launched.
 *
 *  The original checked --trimming / --alignment in the middle of the
 *  workflow body, after FASTQC and all six resource-download processes had
 *  already been submitted. A typo in --alignment therefore cost you the full
 *  reference download before it failed.
 * ------------------------------------------------------------------------ */

def validTrimming  = ['fastp', 'trimmomatic']
def validAlignment = ['bwa', 'bowtie']
def validFiltering = ['hard', 'vqsr', 'both']

if (!params.trimming)
    exit 1, "ERROR: --trimming is required. Choose one of: ${validTrimming.join(', ')}"
if (!(params.trimming in validTrimming))
    exit 1, "ERROR: --trimming '${params.trimming}' is not valid. Choose one of: ${validTrimming.join(', ')}"

if (!params.alignment)
    exit 1, "ERROR: --alignment is required. Choose one of: ${validAlignment.join(', ')}"
if (!(params.alignment in validAlignment))
    exit 1, "ERROR: --alignment '${params.alignment}' is not valid. Choose one of: ${validAlignment.join(', ')}"

if (!(params.filtering in validFiltering))
    exit 1, "ERROR: --filtering '${params.filtering}' is not valid. Choose one of: ${validFiltering.join(', ')}"

if (params.trimming == 'trimmomatic') {
    def adapterFile = file(params.adapter)
    if (!adapterFile.exists())
        exit 1, "ERROR: adapter file not found: ${params.adapter}"
    if (adapterFile.size() == 0)
        exit 1, "ERROR: adapter file is empty: ${params.adapter}\n" +
                "       Trimmomatic ILLUMINACLIP needs a real adapter FASTA " +
                "(e.g. TruSeq3-PE-2.fa from the Trimmomatic distribution)."
}


log.info """
====================================================================
 Whole Exome Sequencing Pipeline
====================================================================
 reads      : ${params.reads}
 outdir     : ${params.outdir}
 trimming   : ${params.trimming}
 alignment  : ${params.alignment}
 filtering  : ${params.filtering}
 intervals  : ${params.interval ?: 'none (whole genome)'}
====================================================================
"""


/* --------------------------------------------------------------------------
 *  Import modules
 * ------------------------------------------------------------------------ */

include {
    REFERENCE_GENOME
    DBSNP
    GOLDEN_INDEL
    HAPMAP
    OMNI
    PHASE1_SNPS
    BWA_INDEX
    BOWTIE_INDEX
} from './modules/GATK_resource_modules.nf'

include {
    FASTQC
    FASTP
    TRIMMOMATIC
    BWA
    BOWTIE
    SORT_BAM
    MARK_DUPLICATES
    ADD_READGROUPS
    BASE_RECALIBRATOR
    APPLY_BQSR
    HAPLOTYPECALLER
    SELECT_SNPS
    SELECT_INDELS
    FILTER_SNPS
    FILTER_INDELS
    MERGE_FILTERED_VCFS
    VARIANTRECALIBRATOR_SNPS
    APPLY_VQSR_SNPS
    VARIANTRECALIBRATOR_INDELS
    APPLY_VQSR_INDELS
    ANNOTATION
    VCF2TSV
} from './modules/process_modules.nf'


/* --------------------------------------------------------------------------
 *  Workflow
 * ------------------------------------------------------------------------ */

workflow {

    /* ---- input channel -------------------------------------------------
     * size: 2 (not -1). The processes index reads[0] and reads[1], so a
     * sample that matched only one file would fail deep inside bwa rather
     * than here. size: 2 makes fromFilePairs reject it up front.
     * ------------------------------------------------------------------ */
    Channel
        .fromFilePairs( params.reads, checkIfExists: true, size: 2 )
        .ifEmpty { exit 1, "No read pairs found matching: ${params.reads}" }
        .set { ch_reads }

    /* ---- optional interval list ----------------------------------------
     * Collected into a value channel so it can be reused by every process
     * without being consumed. An empty list means "no -L argument".
     * ------------------------------------------------------------------ */
    ch_intervals = params.interval
        ? Channel.fromPath( params.interval, checkIfExists: true ).collect()
        : Channel.value( [] )

    /* ---- reference and known-sites resources ---------------------------
     * Each of these emits its data file(s) AND the matching index in one
     * tuple, so GATK can never be handed a VCF whose .idx was not staged.
     *
     * .first() converts each one-item queue channel into a VALUE channel.
     * This matters as soon as you have more than one sample: a queue channel
     * holding a single reference tuple is consumed by the first task that
     * reads it, so the second sample would simply never run and the pipeline
     * would exit "successfully" having processed one of them. A value channel
     * can be read an unlimited number of times.
     * ------------------------------------------------------------------ */
    REFERENCE_GENOME()
    DBSNP()
    GOLDEN_INDEL()
    HAPMAP()
    OMNI()
    PHASE1_SNPS()

    ch_fasta  = REFERENCE_GENOME.out.fasta.first()   // tuple(fasta, fai, dict)
    ch_dbsnp  = DBSNP.out.vcf.first()
    ch_mills  = GOLDEN_INDEL.out.vcf.first()
    ch_hapmap = HAPMAP.out.vcf.first()
    ch_omni   = OMNI.out.vcf.first()
    ch_phase1 = PHASE1_SNPS.out.vcf.first()

    /* ---- raw read QC ---------------------------------------------------- */
    FASTQC( ch_reads )

    /* ---- trimming -------------------------------------------------------
     * One if/else, not the 2x2 nest of the original. Trimming and alignment
     * are independent choices, so there is no reason to write the fastp call
     * twice (once under bwa and once under bowtie).
     * ------------------------------------------------------------------ */
    if ( params.trimming == 'fastp' ) {
        FASTP( ch_reads )
        ch_trimmed = FASTP.out.reads
    }
    else {
        TRIMMOMATIC( ch_reads )
        ch_trimmed = TRIMMOMATIC.out.reads
    }

    /* ---- alignment ------------------------------------------------------ */
    if ( params.alignment == 'bwa' ) {
        BWA_INDEX()
        BWA( ch_trimmed, ch_fasta, BWA_INDEX.out.index.first() )
        ch_bam = BWA.out.bam
    }
    else {
        BOWTIE_INDEX()
        BOWTIE( ch_trimmed, BOWTIE_INDEX.out.index.first() )
        ch_bam = BOWTIE.out.bam
    }

    /* ---- BAM processing -------------------------------------------------
     * SAM -> BAM conversion now happens inside the aligner processes
     * (piped straight from the aligner into samtools), so the intermediate
     * uncompressed SAM is never written to disk. On an exome that is
     * several tens of GB of I/O saved per sample.
     * ------------------------------------------------------------------ */
    SORT_BAM( ch_bam )
    MARK_DUPLICATES( SORT_BAM.out.bam )
    ADD_READGROUPS( MARK_DUPLICATES.out.bam )   // emits tuple(id, bam, bai)

    /* ---- base quality score recalibration ------------------------------- */
    BASE_RECALIBRATOR(
        ADD_READGROUPS.out.bam,
        ch_fasta,
        ch_dbsnp,
        ch_phase1,
        ch_mills,
        ch_intervals )

    APPLY_BQSR(
        ADD_READGROUPS.out.bam.join( BASE_RECALIBRATOR.out.table ),
        ch_fasta,
        ch_intervals )

    /* ---- variant calling ------------------------------------------------ */
    HAPLOTYPECALLER( APPLY_BQSR.out.bam, ch_fasta, ch_intervals )

    /* ---- filtering ------------------------------------------------------
     * The original ran hard filtering AND the full VQSR chain on every run,
     * then annotated only the hard-filtered VCF - so every VQSR step was
     * dead compute. Here the branch is chosen explicitly.
     * ------------------------------------------------------------------ */
    if ( params.filtering in ['hard', 'both'] ) {
        SELECT_SNPS(   HAPLOTYPECALLER.out.vcf, ch_fasta )
        SELECT_INDELS( HAPLOTYPECALLER.out.vcf, ch_fasta )
        FILTER_SNPS(   SELECT_SNPS.out.vcf,   ch_fasta )
        FILTER_INDELS( SELECT_INDELS.out.vcf, ch_fasta )
        MERGE_FILTERED_VCFS( FILTER_SNPS.out.vcf.join( FILTER_INDELS.out.vcf ) )
        ch_filtered = MERGE_FILTERED_VCFS.out.vcf
    }

    if ( params.filtering in ['vqsr', 'both'] ) {
        VARIANTRECALIBRATOR_SNPS(
            HAPLOTYPECALLER.out.vcf,
            ch_fasta,
            ch_hapmap,
            ch_omni,
            ch_phase1,
            ch_dbsnp )

        APPLY_VQSR_SNPS(
            HAPLOTYPECALLER.out.vcf.join( VARIANTRECALIBRATOR_SNPS.out.recal ),
            ch_fasta )

        VARIANTRECALIBRATOR_INDELS(
            APPLY_VQSR_SNPS.out.vcf,
            ch_fasta,
            ch_mills,
            ch_dbsnp )

        APPLY_VQSR_INDELS(
            APPLY_VQSR_SNPS.out.vcf.join( VARIANTRECALIBRATOR_INDELS.out.recal ),
            ch_fasta )

        // if both strategies ran, annotate the hard-filtered set (as before)
        if ( params.filtering == 'vqsr' )
            ch_filtered = APPLY_VQSR_INDELS.out.vcf
    }

    /* ---- annotation ----------------------------------------------------- */
    ANNOTATION( ch_filtered )
    VCF2TSV( ANNOTATION.out.vcf )
}


/* --------------------------------------------------------------------------
 *  Completion summary
 * ------------------------------------------------------------------------ */

workflow.onComplete {
    log.info """
    ====================================================================
     Completed at : ${workflow.complete}
     Duration     : ${workflow.duration}
     Success      : ${workflow.success}
     Results      : ${params.outdir}
     Work dir     : ${workflow.workDir}
    ====================================================================
    """.stripIndent()
}
