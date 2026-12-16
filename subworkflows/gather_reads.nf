process RESOLVE_READ_INPUTS {

    label "low"
    // cache false

    input:
    path samplesheet

    output:
    path "resolved_reads.jsonl", emit: jsonl

    script:
    """
    resolve_read_inputs.py \
        --samplesheet ${samplesheet} \
        --output-jsonl resolved_reads.jsonl
    """
}

workflow GATHER_READS {

    take:
    ch_samplesheet

    main:

        RESOLVE_READ_INPUTS(ch_samplesheet)

        ch_resolved_reads = RESOLVE_READ_INPUTS.out.jsonl
            .splitText()
            .filter { line -> line.trim() }
            .map { line -> new groovy.json.JsonSlurper().parseText(line) }

        ch_sra_accessions = ch_resolved_reads
            .filter { rec -> rec.source == "sra" }
            .map { rec ->
                def accession = rec.srr.toString().toUpperCase(java.util.Locale.ROOT)
                tuple(rec.sample_id, rec.platform, accession)
            }

        ch_local_bundles = ch_resolved_reads
             .filter { rec -> rec.source != "sra" }
             .map { rec ->
                def meta = [
                    id: rec.sample_id,
                    platform: rec.platform,
                    source: rec.source,
                    read_mode: rec.source in ["single_file", "single_glob"] ? "single" : "paired",
                ]
                // read_mode says how the files are laid out on disk: one file per
                // chunk ("single") or separate R1/R2 files ("paired"). An
                // interleaved file is one file per chunk that already holds both
                // mates, so it keeps read_mode "single" but is flagged here.
                meta.input_interleaved = rec.read_structure == "interleaved"
                // Deacon always emits paired input as one interleaved stream, so
                // everything downstream sees "interleaved" for every paired sample.
                def holds_pairs = meta.read_mode == "paired" || meta.input_interleaved
                meta.deacon_read_structure = holds_pairs ? "interleaved" : "single"
                if (meta.read_mode == "single") {
                    def reads = rec.reads.collect { file(it) }
                    meta.r1_count = reads.size()
                    return tuple(meta, reads)
                }
                def r1 = rec.r1.collect { file(it) }
                def r2 = rec.r2.collect { file(it) }
                meta.r1_count = r1.size()
                tuple(meta, r1 + r2)
            }

        // Every samplesheet row, SRA and local alike. This is the roster the
        // end-of-run completeness check reconciles the results against.
        ch_input_sample_ids = ch_resolved_reads.map { rec -> rec.sample_id.toString() }

        emit:
        reads = ch_local_bundles
        sra_accessions = ch_sra_accessions
        resolved_reads = RESOLVE_READ_INPUTS.out.jsonl
        input_sample_ids = ch_input_sample_ids

}
