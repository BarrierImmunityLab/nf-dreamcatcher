nextflow.enable.types = true

record DreamcatcherInput {
    sample_id: String
    instrument: String
    unmapped_reads_with_logs: Iterable<Path>
}

record DreamcatcherSample {
    sample_id: String
    instrument: String
    single_cell: Boolean
    cb_start: Integer?
    cb_len: Integer?
    umi_start: Integer?
    umi_len: Integer?
    whitelists: Iterable<Path>
    unmapped_reads_with_logs: Iterable<Path>
}

def isSingleCellInstrument(instrument: String) {
    return instrument in ['10x', 'dropseq', 'indrop', 'indrops']
}

def withDefaultSettings(r: DreamcatcherInput) {
    return record(
        sample_id: r.sample_id,
        instrument: r.instrument,
        single_cell: isSingleCellInstrument(r.instrument),
        cb_start: null,
        cb_len: null,
        umi_start: null,
        umi_len: null,
        whitelists: [],
        unmapped_reads_with_logs: r.unmapped_reads_with_logs,
    )
}

def toDreamcatcherSample(row: Map<String, String>) {
    if (row.mode && !(row.mode in ['single_cell', 'bulk'])) {
        error("Sample ${row.sample_id}: mode must be 'single_cell' or 'bulk', got '${row.mode}'")
    }
    return record(
        sample_id: row.sample_id,
        instrument: row.instrument,
        single_cell: row.mode ? row.mode == 'single_cell' : isSingleCellInstrument(row.instrument),
        cb_start: row.cb_start ? row.cb_start.toInteger() : null,
        cb_len: row.cb_len ? row.cb_len.toInteger() : null,
        umi_start: row.umi_start ? row.umi_start.toInteger() : null,
        umi_len: row.umi_len ? row.umi_len.toInteger() : null,
        whitelists: row.whitelist ? row.whitelist.tokenize(';').collect { p -> file(p.trim()) } : [],
        unmapped_reads_with_logs: files("${row.reads_dir}/{Unmapped.out.mate[12]*,Log.out,Log.final.out}"),
    )
}

record DreamcatcherResult {
    sample_id: String
    mapstats_tsv: Path
    kuniq_report_txt: Path
    detected_summary_tsv: Path?
    detected_annotated_fcounts_tsv: Path?
    filtered_summary_tsv: Path?
    filtered_annotated_fcounts_tsv: Path?
    filtered_cluster_tsv: Path?
    top_summary_tsv: Path?
    top_cluster_tsv: Path?
    top_annotated_fcounts_tsv: Path?
    barcode_to_species_tsv: Path?
}

record PreprocessedReads {
    sample_id: String
    reads_r1: Path
    reads_r2: Path?
    preprocess_log: Path
}
