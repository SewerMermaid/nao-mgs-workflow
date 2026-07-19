// Extract normalized read IDs from an interleaved or single-end FASTQ, then
// sort and deduplicate them into a compact ID list (one ID per surviving pair).
// Used to pass read membership to FILTER_VIRAL_SAM without reconstructing,
// sorting, or recompressing full sequence and quality records.
// NB: runs in the same `coreutils` container as SORT_FILE (which sorts the SAM
// this list is merged against), so both use identical `sort` collation.
process EXTRACT_SORTED_READ_IDS {
    label "coreutils"
    label "single"
    tag "id=${sample}"
    input:
        tuple val(sample), path(fastq) // Interleaved or single-end
    output:
        tuple val(sample), path("${sample}_sorted_read_ids.txt.gz"), emit: output
        tuple val(sample), path("input_${fastq}"), emit: input
    script:
        def extractCmd = fastq.toString().endsWith(".gz") ? "pigz -dc -p ${task.cpus}" : "cat"
        """
        set -euo pipefail
        # Collapse each 4-line FASTQ record to one line (paste), keep the header
        # (cut -f1), drop the mate number after the first space (cut -d' ' -f1),
        # drop the leading '@' (cut -c2-), and truncate at the first '/' to strip
        # any /1 or /2 suffix (cut -d/ -f1). sort -u yields one ID per read pair.
        ${extractCmd} ${fastq} \\
            | paste - - - - \\
            | cut -f1 \\
            | cut -d' ' -f1 \\
            | cut -c2- \\
            | cut -d/ -f1 \\
            | sort -u \\
            | pigz -p ${task.cpus} > ${sample}_sorted_read_ids.txt.gz
        # Link input to output for testing
        ln -s ${fastq} input_${fastq}
        """
}
