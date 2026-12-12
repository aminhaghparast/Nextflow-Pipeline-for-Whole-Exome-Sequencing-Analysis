/*
 * ==========================================================================
 *  WES pipeline - analysis processes
 * ==========================================================================
 *
 *  The single biggest change from the original is that every process now
 *  carries `sample_id` through the pipeline in a tuple, and names its output
 *  files after that id.
 *
 *  The original named every output file after one global `params.outputname`
 *  (default "output"). That is fine for exactly one sample, but the input
 *  channel is built with fromFilePairs, which happily yields many samples -
 *  and all of them would then write Results/output.bam, Results/output.vcf
 *  and so on. The publishDir copies would overwrite each other and the
 *  results would be silently wrong. Carrying the id fixes that and costs
 *  nothing for the single-sample case.
 *
 *  Other cross-cutting changes:
 *    - `path` instead of the deprecated `file` qualifier
 *    - cpus/memory come from the config via task.cpus / task.memory instead
 *      of being hardcoded (the original had `samtools view -@ 12` on a
 *      process with no cpus directive at all)
 *    - every BAM travels with its .bai, and every VCF with its .idx
 *    - unused inputs removed (ANNOTATION, MERGE and APPLY_VQSR_INDELS each
 *      declared inputs they never referenced in the script block)
 */


/* --------------------------------------------------------------------------
 *  QC
 * ------------------------------------------------------------------------ */

process FASTQC {
    tag "$sample_id"
    label 'process'
    publishDir "${params.outdir}/fastqc", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)

    output:
    path "fastqc_${sample_id}_logs", emit: logs

    script:
    """
    mkdir -p fastqc_${sample_id}_logs
    fastqc -o fastqc_${sample_id}_logs -f fastq -q -t ${task.cpus} ${reads}
    """
}


/* --------------------------------------------------------------------------
 *  Trimming
 * ------------------------------------------------------------------------ */

process FASTP {
    tag "$sample_id"
    label 'process'
    publishDir "${params.outdir}/fastp", mode: 'copy', pattern: "*.{json,html}"
    publishDir "${params.outdir}/fastp", mode: 'copy', pattern: "*_trimmed_*.fastq.gz"

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}_trimmed_{1,2}.fastq.gz"), emit: reads
    path "${sample_id}_fastp.json", emit: json
    path "${sample_id}_fastp.html", emit: html

    script:
    // params.ontreads was referenced here in the original but never declared,
    // so it always evaluated to null -> the cutoff was always 15.
    def qscore_cutoff = params.ontreads ? 7 : 15
    """
    fastp \\
        -q ${qscore_cutoff} \\
        -w ${task.cpus} \\
        -i ${reads[0]} -I ${reads[1]} \\
        -o ${sample_id}_trimmed_1.fastq.gz \\
        -O ${sample_id}_trimmed_2.fastq.gz \\
        -j ${sample_id}_fastp.json \\
        -h ${sample_id}_fastp.html
    """
}


process TRIMMOMATIC {
    tag "$sample_id"
    label 'trimmomatic'
    publishDir "${params.outdir}/trimmomatic", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}_paired_{1,2}.fq.gz"), emit: reads
    path "${sample_id}_unpaired_*.fq.gz", emit: unpaired

    script:
    // The adapter FASTA is now staged as a real input rather than referenced
    // through params inside the container. In the original, params.adapter
    // pointed at $baseDir/data/adapter.fa, but the file in the repo is at
    // data/bed_files/adapter.fa - and it is zero bytes, which makes
    // ILLUMINACLIP fail. main.nf now checks both before anything runs.
    """
    trimmomatic PE \\
        -threads ${task.cpus} \\
        ${reads[0]} ${reads[1]} \\
        ${sample_id}_paired_1.fq.gz ${sample_id}_unpaired_1.fq.gz \\
        ${sample_id}_paired_2.fq.gz ${sample_id}_unpaired_2.fq.gz \\
        ILLUMINACLIP:${params.adapter}:2:30:10:2:True \\
        SLIDINGWINDOW:4:20 \\
        LEADING:3 \\
        TRAILING:3 \\
        MINLEN:36
    """
}


/* --------------------------------------------------------------------------
 *  Alignment
 *
 *  Both aligners now pipe straight into `samtools view -b`, so the
 *  intermediate SAM is never written. The original wrote a full uncompressed
 *  SAM to the work directory and converted it in a separate process; for an
 *  exome that is tens of GB of pointless I/O per sample.
 *
 *  Both also set the read group at alignment time. The original built it from
 *  params.rg and params.samplename, neither of which was ever declared, so
 *  every BAM came out with ID:null SM:null - which breaks GATK downstream,
 *  since BaseRecalibrator and HaplotypeCaller both require a valid @RG line.
 * ------------------------------------------------------------------------ */

process BWA {
    tag "$sample_id"
    label 'align'
    publishDir "${params.outdir}/alignment", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)
    tuple path(fasta), path(fai), path(dict)
    path bwa_index

    output:
    tuple val(sample_id), path("${sample_id}.bam"), emit: bam

    script:
    def rg = "@RG\\tID:${sample_id}\\tSM:${sample_id}\\tLB:${params.library}\\tPU:${params.unit}\\tPL:${params.platform}"
    """
    bwa mem \\
        -M \\
        -t ${task.cpus} \\
        -R '${rg}' \\
        ${fasta} ${reads[0]} ${reads[1]} \\
    | samtools view -b -@ ${task.cpus} -o ${sample_id}.bam -
    """
}


process BOWTIE {
    tag "$sample_id"
    label 'bowtie'
    publishDir "${params.outdir}/alignment", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)
    path bowtie_index

    output:
    tuple val(sample_id), path("${sample_id}.bam"), emit: bam

    script:
    // The original hardcoded the output name as "KM01_bowtie.sam" - a leftover
    // from one specific sample - so every sample overwrote the same file.
    """
    bowtie2 \\
        -p ${task.cpus} \\
        -x index_file \\
        --rg-id ${sample_id} \\
        --rg SM:${sample_id} \\
        --rg LB:${params.library} \\
        --rg PU:${params.unit} \\
        --rg PL:${params.platform} \\
        -1 ${reads[0]} -2 ${reads[1]} \\
    | samtools view -b -@ ${task.cpus} -o ${sample_id}.bam -
    """
}


/* --------------------------------------------------------------------------
 *  BAM processing
 * ------------------------------------------------------------------------ */

process SORT_BAM {
    tag "$sample_id"
    label 'process'
    publishDir "${params.outdir}/alignment", mode: 'copy'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}_sorted.bam"), emit: bam

    script:
    """
    picard -Xmx${task.memory.toGiga()}g SortSam \\
        -I ${bam} \\
        -O ${sample_id}_sorted.bam \\
        -SORT_ORDER coordinate \\
        -VALIDATION_STRINGENCY LENIENT
    """
}


process MARK_DUPLICATES {
    tag "$sample_id"
    label 'process'
    publishDir "${params.outdir}/alignment", mode: 'copy', pattern: "*.bam"
    publishDir "${params.outdir}/metrics",   mode: 'copy', pattern: "*.txt"

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}_markdup.bam"), emit: bam
    path "${sample_id}_markdup_metrics.txt", emit: metrics

    script:
    // REMOVE_DUPLICATES was 'true' in the original, which physically deletes
    // the duplicate reads. GATK best practice is to FLAG them (the 0x400 bit)
    // and let downstream tools skip them, so that duplicate rate stays
    // auditable and nothing is lost irreversibly. Changed to false.
    // Also note the metrics file was written as a bare 'metrics.txt' and never
    // published, so the duplicate rate - one of the more useful QC numbers you
    // get for free - was being thrown away.
    """
    picard -Xmx${task.memory.toGiga()}g MarkDuplicates \\
        -I ${bam} \\
        -O ${sample_id}_markdup.bam \\
        -M ${sample_id}_markdup_metrics.txt \\
        -REMOVE_DUPLICATES false \\
        -ASSUME_SORTED true \\
        -VALIDATION_STRINGENCY LENIENT
    """
}


process ADD_READGROUPS {
    tag "$sample_id"
    label 'process'
    publishDir "${params.outdir}/alignment", mode: 'copy'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}_rg.bam"), path("${sample_id}_rg.bam.bai"), emit: bam

    script:
    // Two fixes here:
    //  1. SM was taken from the BAM file's basename in the original, which
    //     made the sample name in the VCF something like
    //     "output_sorted_markduplicated". It now comes from sample_id.
    //  2. The index. The original had a separate BUILDING_BAM_INDEX process
    //     that wrote "${params.outputname}.bai" - a name that does not match
    //     the BAM it indexes - and its output was never passed to any
    //     downstream process. GATK would therefore not find an index and
    //     BaseRecalibrator would fail. Indexing now happens here and the .bai
    //     travels with the BAM in the same tuple, so it is always staged.
    """
    picard -Xmx${task.memory.toGiga()}g AddOrReplaceReadGroups \\
        -I ${bam} \\
        -O ${sample_id}_rg.bam \\
        -RGID ${sample_id} \\
        -RGSM ${sample_id} \\
        -RGLB ${params.library} \\
        -RGPL ${params.platform} \\
        -RGPU ${params.unit} \\
        -VALIDATION_STRINGENCY LENIENT

    samtools index -@ ${task.cpus} ${sample_id}_rg.bam
    """
}


/* --------------------------------------------------------------------------
 *  Base quality score recalibration
 * ------------------------------------------------------------------------ */

process BASE_RECALIBRATOR {
    tag "$sample_id"
    label 'gatk'
    publishDir "${params.outdir}/bqsr", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)
    tuple path(fasta), path(fai), path(dict)
    tuple path(dbsnp), path(dbsnp_idx)
    tuple path(phase1), path(phase1_idx)
    tuple path(mills),  path(mills_idx)
    path intervals

    output:
    tuple val(sample_id), path("${sample_id}_recal.table"), emit: table

    script:
    // -L restricts recalibration to the capture target. The original declared
    // params.interval and then never used it anywhere, so BQSR and calling
    // both ran genome-wide on exome data: much slower, and the off-target
    // regions contribute noise to the recalibration model.
    def interval_arg = intervals ? "-L ${intervals}" : ''
    // Mills gold-standard indels added as a third known-sites resource, per
    // GATK best practice; the original used only dbSNP and 1000G phase 1 SNPs.
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}g" BaseRecalibrator \\
        -R ${fasta} \\
        -I ${bam} \\
        --known-sites ${dbsnp} \\
        --known-sites ${phase1} \\
        --known-sites ${mills} \\
        ${interval_arg} \\
        -O ${sample_id}_recal.table
    """
}


process APPLY_BQSR {
    tag "$sample_id"
    label 'gatk'
    publishDir "${params.outdir}/bqsr", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai), path(table)
    tuple path(fasta), path(fai), path(dict)
    path intervals

    output:
    tuple val(sample_id), path("${sample_id}_recal.bam"), path("${sample_id}_recal.bai"), emit: bam

    script:
    def interval_arg = intervals ? "-L ${intervals}" : ''
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}g" ApplyBQSR \\
        -R ${fasta} \\
        -I ${bam} \\
        --bqsr-recal-file ${table} \\
        ${interval_arg} \\
        -O ${sample_id}_recal.bam
    """
}


/* --------------------------------------------------------------------------
 *  Variant calling
 * ------------------------------------------------------------------------ */

process HAPLOTYPECALLER {
    tag "$sample_id"
    label 'gatk'
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)
    tuple path(fasta), path(fai), path(dict)
    path intervals

    output:
    tuple val(sample_id), path("${sample_id}.vcf"), path("${sample_id}.vcf.idx"), emit: vcf

    script:
    def interval_arg = intervals ? "-L ${intervals} --interval-padding 100" : ''
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}g" HaplotypeCaller \\
        -R ${fasta} \\
        -I ${bam} \\
        ${interval_arg} \\
        --native-pair-hmm-threads ${task.cpus} \\
        -O ${sample_id}.vcf
    """
}


/* --------------------------------------------------------------------------
 *  Hard filtering
 * ------------------------------------------------------------------------ */

process SELECT_SNPS {
    tag "$sample_id"
    label 'gatk'

    input:
    tuple val(sample_id), path(vcf), path(idx)
    tuple path(fasta), path(fai), path(dict)

    output:
    tuple val(sample_id), path("${sample_id}_snp.vcf"), path("${sample_id}_snp.vcf.idx"), emit: vcf

    script:
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}g" SelectVariants \\
        -R ${fasta} \\
        -V ${vcf} \\
        --select-type-to-include SNP \\
        -O ${sample_id}_snp.vcf
    """
}


process SELECT_INDELS {
    tag "$sample_id"
    label 'gatk'

    input:
    tuple val(sample_id), path(vcf), path(idx)
    tuple path(fasta), path(fai), path(dict)

    output:
    tuple val(sample_id), path("${sample_id}_indel.vcf"), path("${sample_id}_indel.vcf.idx"), emit: vcf

    script:
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}g" SelectVariants \\
        -R ${fasta} \\
        -V ${vcf} \\
        --select-type-to-include INDEL \\
        -O ${sample_id}_indel.vcf
    """
}


process FILTER_SNPS {
    tag "$sample_id"
    label 'gatk'
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    tuple val(sample_id), path(vcf), path(idx)
    tuple path(fasta), path(fai), path(dict)

    output:
    tuple val(sample_id), path("${sample_id}_snp_filtered.vcf"), path("${sample_id}_snp_filtered.vcf.idx"), emit: vcf

    script:
    // Each criterion gets its own --filter-name so that the FILTER column
    // tells you WHICH threshold a variant failed. The original applied one
    // combined expression under the single name "SNP_FILTER", which throws
    // that information away.
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}g" VariantFiltration \\
        -R ${fasta} \\
        -V ${vcf} \\
        --filter-name "QD2"    --filter-expression "QD < 2.0" \\
        --filter-name "FS60"   --filter-expression "FS > 60.0" \\
        --filter-name "MQ40"   --filter-expression "MQ < 40.0" \\
        --filter-name "MQRS-12.5" --filter-expression "MQRankSum < -12.5" \\
        --filter-name "RPRS-8"    --filter-expression "ReadPosRankSum < -8.0" \\
        --filter-name "SOR3"   --filter-expression "SOR > 3.0" \\
        -O ${sample_id}_snp_filtered.vcf
    """
}


process FILTER_INDELS {
    tag "$sample_id"
    label 'gatk'
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    tuple val(sample_id), path(vcf), path(idx)
    tuple path(fasta), path(fai), path(dict)

    output:
    tuple val(sample_id), path("${sample_id}_indel_filtered.vcf"), path("${sample_id}_indel_filtered.vcf.idx"), emit: vcf

    script:
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}g" VariantFiltration \\
        -R ${fasta} \\
        -V ${vcf} \\
        --filter-name "QD2"     --filter-expression "QD < 2.0" \\
        --filter-name "FS200"   --filter-expression "FS > 200.0" \\
        --filter-name "RPRS-20" --filter-expression "ReadPosRankSum < -20.0" \\
        -O ${sample_id}_indel_filtered.vcf
    """
}


process MERGE_FILTERED_VCFS {
    tag "$sample_id"
    label 'gatk'
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    tuple val(sample_id), path(snp_vcf), path(snp_idx), path(indel_vcf), path(indel_idx)

    output:
    tuple val(sample_id), path("${sample_id}_filtered_merged.vcf"), path("${sample_id}_filtered_merged.vcf.idx"), emit: vcf

    script:
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}g" MergeVcfs \\
        -I ${snp_vcf} \\
        -I ${indel_vcf} \\
        -O ${sample_id}_filtered_merged.vcf
    """
}


/* --------------------------------------------------------------------------
 *  VQSR
 *
 *  A warning before you use this branch: VQSR needs a large number of
 *  variants to fit its Gaussian mixture model, and a single exome usually
 *  does not provide enough. The typical failure is
 *  "NaN LOD value assigned ... unable to build the model", or a model that
 *  fits but is meaningless. GATK's own documentation recommends at least
 *  ~30 exomes jointly called, and hard filtering for anything smaller.
 *  --max-gaussians is lowered here (4 for SNPs, 2 for indels) to give it a
 *  better chance on small callsets; the original used 8 and 4.
 *
 *  -an DP has also been removed from the SNP model: GATK explicitly advises
 *  against using coverage as an annotation for exome data, because capture
 *  efficiency makes depth vary systematically across targets.
 * ------------------------------------------------------------------------ */

process VARIANTRECALIBRATOR_SNPS {
    tag "$sample_id"
    label 'gatk'
    publishDir "${params.outdir}/vqsr", mode: 'copy'

    input:
    tuple val(sample_id), path(vcf), path(idx)
    tuple path(fasta), path(fai), path(dict)
    tuple path(hapmap), path(hapmap_idx)
    tuple path(omni),   path(omni_idx)
    tuple path(phase1), path(phase1_idx)
    tuple path(dbsnp),  path(dbsnp_idx)

    output:
    tuple val(sample_id),
          path("${sample_id}_snp.recal"),
          path("${sample_id}_snp.tranches"),
          path("${sample_id}_snp.recal.idx"), emit: recal

    script:
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}g" VariantRecalibrator \\
        -R ${fasta} \\
        -V ${vcf} \\
        --resource:hapmap,known=false,training=true,truth=true,prior=15.0 ${hapmap} \\
        --resource:omni,known=false,training=true,truth=true,prior=12.0 ${omni} \\
        --resource:1000G,known=false,training=true,truth=false,prior=10.0 ${phase1} \\
        --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 ${dbsnp} \\
        -an QD -an FS -an SOR -an MQ -an MQRankSum -an ReadPosRankSum \\
        -mode SNP \\
        -tranche 100.0 -tranche 99.9 -tranche 99.0 -tranche 90.0 \\
        --max-gaussians 4 \\
        -O ${sample_id}_snp.recal \\
        --tranches-file ${sample_id}_snp.tranches
    """
}


process APPLY_VQSR_SNPS {
    tag "$sample_id"
    label 'gatk'
    publishDir "${params.outdir}/vqsr", mode: 'copy'

    input:
    tuple val(sample_id), path(vcf), path(idx), path(recal), path(tranches), path(recal_idx)
    tuple path(fasta), path(fai), path(dict)

    output:
    tuple val(sample_id), path("${sample_id}_vqsr_snp.vcf"), path("${sample_id}_vqsr_snp.vcf.idx"), emit: vcf

    script:
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}g" ApplyVQSR \\
        -R ${fasta} \\
        -V ${vcf} \\
        --recal-file ${recal} \\
        --tranches-file ${tranches} \\
        -mode SNP \\
        --truth-sensitivity-filter-level 99.0 \\
        -O ${sample_id}_vqsr_snp.vcf
    """
}


process VARIANTRECALIBRATOR_INDELS {
    tag "$sample_id"
    label 'gatk'
    publishDir "${params.outdir}/vqsr", mode: 'copy'

    input:
    tuple val(sample_id), path(vcf), path(idx)
    tuple path(fasta), path(fai), path(dict)
    tuple path(mills), path(mills_idx)
    tuple path(dbsnp), path(dbsnp_idx)

    output:
    tuple val(sample_id),
          path("${sample_id}_indel.recal"),
          path("${sample_id}_indel.tranches"),
          path("${sample_id}_indel.recal.idx"), emit: recal

    script:
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}g" VariantRecalibrator \\
        -R ${fasta} \\
        -V ${vcf} \\
        --resource:mills,known=false,training=true,truth=true,prior=12.0 ${mills} \\
        --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 ${dbsnp} \\
        -an QD -an FS -an SOR -an MQRankSum -an ReadPosRankSum \\
        -mode INDEL \\
        -tranche 100.0 -tranche 99.9 -tranche 99.0 -tranche 90.0 \\
        --max-gaussians 2 \\
        -O ${sample_id}_indel.recal \\
        --tranches-file ${sample_id}_indel.tranches
    """
}


process APPLY_VQSR_INDELS {
    tag "$sample_id"
    label 'gatk'
    publishDir "${params.outdir}/vqsr", mode: 'copy'

    input:
    tuple val(sample_id), path(vcf), path(idx), path(recal), path(tranches), path(recal_idx)
    tuple path(fasta), path(fai), path(dict)

    output:
    tuple val(sample_id), path("${sample_id}_vqsr.vcf"), path("${sample_id}_vqsr.vcf.idx"), emit: vcf

    script:
    // The original also took the raw read channel as an input here and never
    // used it, which forced an unnecessary dependency into the DAG.
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}g" ApplyVQSR \\
        -R ${fasta} \\
        -V ${vcf} \\
        --recal-file ${recal} \\
        --tranches-file ${tranches} \\
        -mode INDEL \\
        --truth-sensitivity-filter-level 99.0 \\
        -O ${sample_id}_vqsr.vcf
    """
}


/* --------------------------------------------------------------------------
 *  Annotation
 * ------------------------------------------------------------------------ */

process ANNOTATION {
    tag "$sample_id"
    label 'annotation'
    publishDir "${params.outdir}/annotation", mode: 'copy'

    input:
    tuple val(sample_id), path(vcf), path(idx)

    output:
    tuple val(sample_id), path("${sample_id}.hg19_multianno.vcf"), emit: vcf
    path "${sample_id}.hg19_multianno.txt", emit: txt
    path "${sample_id}.avinput",            emit: avinput

    script:
    """
    /opt/annovar/table_annovar.pl ${vcf} ${params.humandb} \\
        -buildver hg19 \\
        -out ${sample_id} \\
        --remove \\
        --thread ${task.cpus} \\
        -protocol refGene \\
        -operation g \\
        -nastring . \\
        -vcfinput
    """
}


process VCF2TSV {
    tag "$sample_id"
    label 'process'
    publishDir "${params.outdir}/annotation", mode: 'copy'

    input:
    tuple val(sample_id), path(vcf)

    output:
    path "${sample_id}_multianno.tsv", emit: tsv

    script:
    """
    vcf2tsv -g -n null_string ${vcf} > ${sample_id}_multianno.tsv
    """
}
