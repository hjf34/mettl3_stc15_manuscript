#!/usr/bin/env nextflow
nextflow.enable.dsl=2

params {
    // 1. Sample Information
    sample_info = "${projectDir}/sample_info/glori_sample_info.csv"
    
    // 2. Output Directories
    combined_fastq_dir = "${projectDir}/combined_fastq"
    trimmed_fastq_dir  = "${projectDir}//trimmed_fastq"
    atog_fastq_dir     = "${projectDir}/processing/glori/atog_fastq"
    alignment_dir      = "${projectDir}/processing/glori/alignment"
    mpileup_dir        = "${projectDir}/processing/glori/mpileup"

    // 3. Reference Genomes & Resource Files
    build_index = false

    genome_fasta            = "${projectDir}/genome_setup/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
    genome_gtf              = "${projectDir}/genome_setup/Homo_sapiens.GRCh38.108.gtf"
    combined_genome_fasta   = "${projectDir}/genome_setup/GRCh38_DNA_combined_strands_AtoG.fa"
    combined_annotations    = "${projectDir}/genome_setup/GRCh38_annotations_combined_positive_and_negative_revcomp.gtf"
    genome_star_index       = "${projectDir}/genome_setup/STARIndex_combined_strands_AtoG_withannot"
    si_atog_fasta           = "${projectDir}/resources/spike_in/atog_spikein.fa"
    si_star_index           = "${projectDir}/genome_setup/STARIndex_spike_in"
    apos_exons_dir          = "${projectDir}/genome_setup/apos_exons"
    chunks_dir              = "${projectDir}/genome_setup/chunks100"

    // 4. Derived Paths
    si_alignment_dir                = "${alignment_dir}/spikein"
    genome_alignment_dir            = "${alignment_dir}/genome"
    si_alignment_processing_dir     = "${alignment_dir}/spikein/processing"
    genome_alignment_processing_dir = "${alignment_dir}/genome/processing"
    genome_mpileup_dir              = "${mpileup_dir}/genome"
    si_mpileup_dir                  = "${mpileup_dir}/spikein"
}

workflow {

    main:
    samples = channel.fromPath(params.sample_info)
                     .splitCsv(header: true)
                     .map { row -> row.code }

    // ==========================================
    // 1. MANAGE GENOME INDEX
    // ==========================================
    
    def preppedFasta = file(params.combined_genome_fasta)
    def preppedGtf   = file(params.combined_annotations)
    def indexDir     = file(params.genome_star_index)

    // Check if everything already exists
    if ( !params.build_index && preppedFasta.exists() && preppedGtf.exists() && indexDir.exists() && indexDir.isDirectory() ) {
        
        log.info "Found pre-existing converted genome files and STAR index. Skipping setup!"
        raw_fasta_ch = channel.value(file(params.genome_fasta))
        fasta_ch = channel.value(preppedFasta)
        gtf_ch   = channel.value(preppedGtf)
        genome_index_ch = channel.value(indexDir)

    } else {
        
        // Converted files exist, but the 3-day index is missing
        if ( !params.build_index && preppedFasta.exists() && preppedGtf.exists() ) {
            log.info "Found converted genome files, but STAR Index is missing. Starting STAR build..."
            raw_fasta_ch = channel.value(file(params.genome_fasta))
            fasta_ch = channel.value(preppedFasta)
            gtf_ch   = channel.value(preppedGtf)
            
        // Clean slate. Nothing exists, run both steps sequentially
        } else {
            log.info "Running genome A-to-G conversion script followed by STAR indexing..."
            raw_fasta_ch = channel.value(file(params.genome_fasta))
            raw_gtf_ch   = channel.value(file(params.genome_gtf))
            
            // Run the R script process
            ref_files = genomeRCandAtoG(raw_fasta_ch, raw_gtf_ch)
            
            // Extract the emitted channels
            fasta_ch = ref_files.fasta
            gtf_ch   = ref_files.gtf
        }

        // Run the STAR process using the channels generated above
        genome_index_ch = generateGenomeIndex(fasta_ch, gtf_ch)
    }

    a_positions = transcriptomeApositions(raw_fasta_ch, gtf_ch)
    collected_a_positions_ch = a_positions.exon_a_positions.collect()

    chunk_output = chunkApositions(collected_a_positions_ch)
    streaming_chunks_ch = chunk_output.chunks.flatten()

    // ==========================================
    // 2. MANAGE SPIKE-IN INDEX
    // ==========================================

    def siIndexDir = file(params.si_star_index)

    if ( !params.build_index && siIndexDir.exists() && siIndexDir.isDirectory() ) {
        
        log.info "Found pre-existing Spike-in STAR index. Skipping build!"
        spikein_fasta_ch = channel.value(file(params.si_atog_fasta))
        spikein_index_ch = channel.value(siIndexDir)

    } else {
        log.info "Building Spike-in Index..."
        
        spikein_fasta_ch = channel.value(file(params.si_atog_fasta))
        spikein_index_ch = generateSpikeInIndex(spikein_fasta_ch)
    }

    // ==========================================
    // 3. PROCESSING GLORI SAMPLES
    // ==========================================

    // Trim FASTQ files of adapters and convert A to G for all samples
    trimmed = trimFastq(samples)
    atog = convertFastqAtoG(trimmed)

    // Align to spike-in and genome
    siAlign = alignSpikeIn(atog, spikein_index_ch)
    genomeAlign = alignGenome(atog, genome_index_ch)

    // Back-convert alignments to original sequences
    siBackConvert = backConvertSpikeIn(siAlign)
    genomeBackConvert = backConvertGenome(genomeAlign)

    // Generate mpileup for spike-in alignments
    spikeInMpileup(siBackConvert, spikein_fasta_ch)

    // Generate mpileup for genome alignments in 100-line chunks and then combine
    all_alignment_files_ch = genomeBackConvert.out
        .flatMap { sample, bam, bai -> [bam, bai] }
        .collect()

    individual_mpileups_ch = runMpileup(streaming_chunks_ch, all_alignment_files_ch, raw_fasta_ch)
    all_completed_chunks_ch = individual_mpileups_ch.mpileup_tsv.collect()

    combineMpileupChunks(all_completed_chunks_ch)
}

process genomeRCandAtoG {
    tag 'genome-rc-and-atog'
    cpus 8
    memory '16 GB'

    container 'bioconductor/bioconductor_docker:RELEASE_3_18'

    publishDir file(params.combined_genome_fasta).getParent(), mode: 'copy'

    input:
    path genome_fasta
    path genome_gtf

    output:
    path "GRCh38_DNA_combined_strands_AtoG.fa", emit: fasta
    path "GRCh38_annotations_combined_positive_and_negative_revcomp.gtf", emit: gtf

    script:
    def out_fasta = file(params.combined_genome_fasta).getName()
    def out_gtf   = file(params.combined_annotations).getName()
    """
    Rscript -e '
    required <- c("GenomicRanges", "Biostrings", "rtracklayer", "tidyr")
    missing <- required[!required %in% installed.packages()[,"Package"]]
    if(length(missing) > 0) {
        options(warn=-1)
        BiocManager::install(missing, update=FALSE, ask=FALSE, quiet=TRUE)
    }'

    Rscript ${projectDir}/bin/GRCh38_genome_reverse_complement_and_AtoG_conversion.R \
        ${genome_fasta} \
        ${genome_gtf} \
        ${out_fasta} \
        ${out_gtf}
    """
}

process transcriptomeApositions {
    tag 'transcriptome-A-positions'
    cpus 16
    memory '16 GB'

    container 'bioconductor/bioconductor_docker:RELEASE_3_18'

    publishDir file(params.apos_exons_dir), mode: 'copy'

    input:
    path genome_fasta
    path combined_gtf

    output:
    path "apos_exons_*.txt", emit: exon_a_positions
    path "cga_df.Rda", emit: raw_a_dataframe

    script:
    """
    Rscript -e '
    required <- c("GenomicRanges", "Biostrings", "rtracklayer", "tidyr")
    missing <- required[!required %in% installed.packages()[,"Package"]]
    if(length(missing) > 0) {
        options(warn=-1)
        BiocManager::install(missing, update=FALSE, ask=FALSE, quiet=TRUE)
    }'

    Rscript ${projectDir}/bin/GRCh38_genome_positive_strand_and_negative_reverse_complement_strand_transcriptome_A_positions.R \
        ${genome_fasta} \
        ${combined_gtf}
    """
}

process chunkApositions {
    tag "split-As-into-100-line-chunks"
    cpus 16
    memory '16 GB'

    // Automatically copy all generated chunks
    publishDir params.chunks_dir, mode: 'copy'

    input:
    path "apos_exons_*" 

    output:
    path "*_chunk_*.txt", emit: chunks

    script:
    """
    bash ${projectDir}/bin/split_A_positions_into_100_line_chunks_for_parallel_mpileup.sh
    """
}

process generateGenomeIndex {
    tag 'glori-genome-index'
    cpus 32
    
    container 'quay.io/biocontainers/star:2.7.10a--0'

    publishDir params.genome_star_index, mode: 'copy'

    input:
    path combined_fasta
    path combined_gtf

    output:
    path "STARIndex_combined_strands_AtoG_withannot"

    script:
    // Extract just the folder name from the full configuration path
    def index_dir = file(params.genome_star_index).getName()
    """
    STAR --runMode genomeGenerate \
        --runThreadN ${task.cpus} \
        --genomeDir ${index_dir} \
        --genomeFastaFiles ${combined_fasta} \
        --sjdbGTFfile ${combined_gtf} \
        --sjdbOverhang 100 \
        --genomeSuffixLengthMax 300
    """
}

process generateSpikeInIndex {
    tag 'glori-spikein-index'
    cpus 4
    
    container 'quay.io/biocontainers/star:2.7.10a--0'

    publishDir params.si_star_index, mode: 'copy'

    input:
    path si_atog_fasta

    output:
    path "STARIndex_spike_in"

    script:
    def si_index_dir = file(params.si_star_index).getName()
    """
    STAR --runMode genomeGenerate \
         --runThreadN ${task.cpus} \
         --genomeDir ${si_index_dir} \
         --genomeFastaFiles ${si_atog_fasta} \
         --genomeSAindexNbases 3
    """
}

process trimFastq {
    tag { sample }
    cpus 16
    memory '16 GB'

    container 'quay.io/biocontainers/cutadapt:4.8--pyh8cca7f_0'

    publishDir params.trimmed_fastq_dir, mode: 'copy'

    input:
    val sample

    output:
    tuple val(sample), path("${sample}_trim.fq.gz")

    script:
    def input_fastq = "${params.combined_fastq_dir}/${sample}.fq.gz"
    def output_fastq = "${sample}_trim.fq.gz"
    """
    cutadapt -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC -O 10 -m 20 -j ${task.cpus} --trimmed-only -o ${output_fastq} ${input_fastq}
    """
}

process convertFastqAtoG {
    tag { sample }
    cpus 16
    memory '16 GB'

    publishDir params.atog_fastq_dir, mode: 'copy'

    input:
    tuple val(sample), path(trimmed_fastq)

    output:
    tuple val(sample), path("${sample}_AtoG.fq.gz"), path("${sample}_GtoA_backconversion.csv")

    script:
    """
    zcat ${trimmed_fastq} | awk \
        -v basecount="${sample}_trim_basecount.csv" \
        -v atogfq="${sample}_AtoG.fq" \
        -v gtoacsv="${sample}_GtoA_backconversion.csv" \
        'BEGIN{print "A,C,G,T,N" > basecount} 
         NR%4==1{ rd_name=\$0; mod_rd_name=gensub("@", "", 1, \$1) } 
         NR%4==2{ seq=\$1; count_seq=\$1; mod_seq=\$1; acount=gsub("A","",count_seq); ccount=gsub("C","",count_seq); gcount=gsub("G","",count_seq); tcount=gsub("T","",count_seq); ncount=gsub("N","",count_seq); print acount","ccount","gcount","tcount","ncount >> basecount} 
         NR%4==0{ if (gsub("A","G",mod_seq) < 4) {print rd_name >> atogfq; print mod_seq >> atogfq; print "+" >> atogfq; print \$0 >> atogfq; print mod_rd_name","seq >> gtoacsv}}'

    # Compress the FASTQ after conversion
    gzip ${sample}_AtoG.fq
    """
}

process alignSpikeIn {
    tag { sample }
    cpus 16
    memory '32 GB'

    container 'quay.io/biocontainers/star:2.7.10a--0'

    publishDir params.si_alignment_dir, mode: 'copy'

    input:
    tuple val(sample), path(atog_fastq), path(backconversion_csv)
    path index_dir

    output:
    tuple val(sample), path("${sample}_AtoG_alignSI.Aligned.sortedByCoord.out.bam"), path(backconversion_csv)

    script:
    def prefix = "${sample}_AtoG_alignSI."
    """
    STAR --runThreadN ${task.cpus} --readFilesCommand zcat \
         --genomeDir ${index_dir} \
         --readFilesIn ${atog_fastq} \
         --outFilterType BySJout \
         --outFilterMultimapNmax 1 \
         --alignSJoverhangMin 999 \
         --alignSJDBoverhangMin 999 \
         --outFilterMismatchNmax 2 \
         --outFilterMismatchNoverLmax 0.3 \
         --alignIntronMin 1 \
         --alignIntronMax 1 \
         --outSAMtype BAM SortedByCoordinate \
         --alignEndsType EndToEnd \
         --limitBAMsortRAM 1027490585 \
         --outFileNamePrefix ${prefix}
    """
}

process alignGenome {
    tag { sample }
    cpus 32
    memory '32 GB'

    container 'quay.io/biocontainers/star:2.7.10a--0'

    publishDir params.genome_alignment_dir, mode: 'copy'

    input:
    tuple val(sample), path(atog_fastq), path(backconversion_csv)
    path index_dir

    output:
    tuple val(sample), path("${sample}_AtoG_alignGenome.Aligned.out.bam"), path(backconversion_csv)

    script:
    def prefix = "${sample}_AtoG_alignGenome."
    """
    STAR --runThreadN ${task.cpus} --readFilesCommand zcat \
         --genomeDir ${index_dir} \
         --readFilesIn ${atog_fastq} \
         --outFilterType BySJout \
         --outFilterMultimapNmax 10 \
         --outFilterMismatchNmax 2 \
         --alignIntronMin 20 \
         --alignIntronMax 1000000 \
         --outMultimapperOrder Random \
         --outSAMattributes All \
         --outSAMtype BAM Unsorted \
         --outFileNamePrefix ${prefix}
    """
}

process backConvertGenome {
    tag "${sample}"
    cpus 16
    memory '16 GB'

    container 'quay.io/biocontainers/samtools:1.17--h2e538c0_1'

    publishDir params.genome_alignment_processing_dir, mode: 'copy'

    input:
    tuple val(sample), path(genome_bam), path(gtoa_backconversion_csv)

    output:
    tuple val(sample), path("${sample}_alignGenome_gtoa.bam"), path("${sample}_alignGenome_gtoa.bam.bai")

    script:
    def genome_positive_sam   = "${sample}_alignGenome_positive_only.sam"
    def genome_positive_names = "${sample}_alignGenome_positive_only_names.txt"
    def genome_all_gtoa       = "${sample}_alignGenome_allsequences_gtoa.txt"
    def genome_gtoa_sam       = "${sample}_alignGenome_gtoa.sam"
    def genome_gtoa_bam       = "${sample}_alignGenome_gtoa.bam"
    """
    # 1. Keep forward-strand reads only and extract read names
    samtools view -F 16 ${genome_bam} > ${genome_positive_sam}
    cut -d\$'\t' -f1 ${genome_positive_sam} > ${genome_positive_names}

    # Map original sequences back
    awk -F'[,]' 'NR==FNR{a[\$1]=\$2; next} {print \$1, a[\$1]}' ${gtoa_backconversion_csv} ${genome_positive_names} > ${genome_all_gtoa}

    # Reconstruct SAM header and replace sequence strings
    samtools view -H ${genome_bam} > ${genome_gtoa_sam}
    awk 'FNR==NR{a[NR]=\$2;next}{\$10=a[FNR]}1' OFS='\t' ${genome_all_gtoa} ${genome_positive_sam} >> ${genome_gtoa_sam}
    
    # Sort and index
    samtools sort -@ ${task.cpus} ${genome_gtoa_sam} -o ${genome_gtoa_bam}
    samtools index ${genome_gtoa_bam}
    """
}

process backConvertSpikeIn {
    tag "${sample}"
    cpus 4
    memory '16 GB'

    container 'quay.io/biocontainers/samtools:1.17--h2e538c0_1'

    publishDir params.si_alignment_processing_dir, mode: 'copy'

    input:
    tuple val(sample), path(si_bam), path(gtoa_backconversion_csv)

    output:
    tuple val(sample), path("${sample}_alignSI_gtoa.bam"), path("${sample}_alignSI_gtoa.bam.bai")

    script:
    def si_positive_sam   = "${sample}_alignSI_positive_only.sam"
    def si_positive_names = "${sample}_alignSI_positive_only_names.txt"
    def si_all_gtoa       = "${sample}_alignSI_allsequences_gtoa.txt"
    def si_gtoa_sam       = "${sample}_alignSI_gtoa.sam"
    def si_gtoa_bam       = "${sample}_alignSI_gtoa.bam"
    """
    # Filter forward-strand reads
    samtools view -F 16 ${si_bam} > ${si_positive_sam}
    cut -d\$'\t' -f1 ${si_positive_sam} > ${si_positive_names}

    # Map original sequences back
    awk -F'[,]' 'NR==FNR{a[\$1]=\$2; next} {print \$1, a[\$1]}' ${gtoa_backconversion_csv} ${si_positive_names} > ${si_all_gtoa}

    # Reconstruct SAM header and replace sequence strings
    samtools view -H ${si_bam} > ${si_gtoa_sam}
    awk 'FNR==NR{a[NR]=\$2;next}{\$10=a[FNR]}1' OFS='\t' ${si_all_gtoa} ${si_positive_sam} >> ${si_gtoa_sam}
    
    # Sort and index
    samtools sort -@ ${task.cpus} ${si_gtoa_sam} -o ${si_gtoa_bam}
    samtools index ${si_gtoa_bam}
    """
}

process spikeInMpileup {
    tag { sample }
    cpus 4
    memory '8 GB'

    container 'quay.io/biocontainers/bcftools:1.17--h8cc25b3_0'

    publishDir params.si_mpileup_dir, mode: 'copy'

    input:
    tuple val(sample), path(si_bam), path(si_bai)
    path spikein_fasta

    output:
    path "${sample}_alignSI_all_mpileup_allpositions.txt"

    script:
    def output_file = "${sample}_alignSI_all_mpileup_allpositions.txt"
    """
    bcftools mpileup -f ${spikein_fasta} -d 1000000 -O u --annotate FORMAT/DP,FORMAT/AD ${si_bam} | bcftools query -i 'FORMAT/DP>0' -f '%CHROM\t%POS\t%REF\t%ALT[\t%DP\t%AD]\n' > ${output_file}
    """
}

process runMpileup {
    tag "${chunk.baseName}"
    cpus 2 
    memory '4 GB'

    container 'quay.io/biocontainers/bcftools:1.17--h8cc25b3_0'
    
    publishDir "${params.genome_mpileup_dir}/allsamples_alignGenome_chunks100_mpileup", mode: 'copy'

    input:
    path chunk
    path "bams/*"
    path reference_fasta

    output:
    path "${chunk.baseName}.tsv", emit: mpileup_tsv

    script:
    def bam_list = "all_alignGenome_gtoa_bamfiles.txt"
    def out_tsv  = "${chunk.baseName}.tsv"
    """
    # 1. Create your local file matrix inside this chunk's sandbox
    ls bams/*_alignGenome_gtoa.bam > ${bam_list}

    # 2. Run the core bcftools command directly for this specific chunk file
    bcftools mpileup -f ${reference_fasta} \
        -d 10000 \
        -B \
        -O u \
        -R ${chunk} \
        --annotate FORMAT/AD \
        -b ${bam_list} 2>/dev/null | \
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > ${out_tsv}
    """
}

process combineMpileupChunks {
    tag "combine-mpileup-chunks"
    cpus 4
    memory '16 GB'

    publishDir "${params.genome_mpileup_dir}", mode: 'copy'

    input:
    // Collects ALL the thousands of individual chunk TSV files into a 'chunks' folder
    path "chunks/*"

    output:
    path "combined_*_chunks.tsv", emit: combined_tsvs

    script:
    """
    chroms=\$(printf '%s\\n' chunks/apos_exons_chr*_*_chunk_*.tsv | sed -E 's/^chunks\\/apos_exons_(chr[^_]+_[^_]+)_chunk_.*\$/_\\1_/' | sort -u)

    for prefix in \$chroms; do
      echo "Combining chunks for prefix: \$prefix"
      
      OUTPUT_FILE="combined\${prefix}chunks.tsv"

      cat chunks/apos_exons\${prefix}chunk_*.tsv > "\$OUTPUT_FILE"

      echo "Combined \$prefix chunks into \$OUTPUT_FILE"
    done
    """
}
