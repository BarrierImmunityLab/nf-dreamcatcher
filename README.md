# nf-dreamcatcher

<img src="https://github.com/apredeus/dreamcatcher/blob/main/img/dreamcatcher.png">

Implementation of [Dreamcatcher](https://github.com/apredeus/dreamcatcher) in Nextflow.

## Samplesheet

| Column | Required | Description |
| --- | --- | --- |
| `sample_id` | yes | Unique sample name |
| `instrument` | yes | Platform label, e.g. `10x`, `dropseq`, `bulk` |
| `reads_dir` | yes | STARsolo/STAR output directory with `Unmapped.out.mate1/2`, `Log.out` and `Log.final.out` |
| `mode` | no | `single_cell` or `bulk`. Defaults to `single_cell` for `instrument` `10x`, `dropseq`, `indrop` or `indrops`, and `bulk` otherwise |
| `cb_start`, `cb_len`, `umi_start`, `umi_len` | no | Cell barcode and UMI position in the barcode read (1-based, as in STARsolo). Give all four or none |
| `whitelist` | no | Cell barcode whitelist(s), plain or gzipped, used for barcode correction. For multi-part barcodes (e.g. inDrop) give one per part, in `soloCBposition` order, separated by `;` |

### Single-cell samples

Supported: 10x (3' v1/v2/v3, 5'), Drop-seq, inDrop v1/v2, and other STARsolo `CB_UMI_Simple` or `CB_UMI_Complex` layouts.

Barcode and UMI positions are taken, in order of priority, from:

1. the `cb_start`/`cb_len`/`umi_start`/`umi_len` columns;
2. the STARsolo `Log.out`: `soloType CB_UMI_Simple` (`soloCBstart`/`soloCBlen`/`soloUMIstart`/`soloUMIlen`), or `CB_UMI_Complex` (`soloCBposition`/`soloUMIposition`, anchored to the read start, read end or `soloAdapterSequence`, allowing `soloAdapterMismatchesNmax` mismatches);
3. a 10x guess from the most common barcode read length.

Reads whose barcode read is too short for that layout, or that lack the adapter, are discarded, so every UMI has the same length. Multi-part cell barcodes are joined with `-` (e.g. `AACCGGTT-TTGGCCAA`).

Barcodes are corrected (1 mismatch) against the `whitelist` column, or else the `soloCBwhitelist` STARsolo used. Multi-part barcodes are corrected part by part, each against its own whitelist. Correction is skipped when there is no whitelist (e.g. Drop-seq).

## Using the subworkflow from another pipeline

`DREAMCATCHER` takes records of `sample_id`, `instrument` and `unmapped_reads_with_logs` (`DreamcatcherInput`) and fills in the defaults above from `instrument`. To set `mode`, barcode positions or whitelists per sample, call `DREAMCATCHER_WITH_SETTINGS` with `DreamcatcherSample` records instead, as `main.nf` does.

Not supported yet: inDrop v3 (barcode split across the read and the index read) and platforms without UMIs (e.g. Smart-seq2).
