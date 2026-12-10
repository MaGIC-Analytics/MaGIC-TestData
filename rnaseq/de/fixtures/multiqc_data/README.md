# Synthetic MultiQC data (all four `multiqc_data*/` directories)

**These files are synthetic.** They are shaped after MultiQC 1.35 (`multiqc/report.py`,
`modules/star/star.py`, `modules/kraken/kraken.py`, `modules/fastp/fastp.py`,
`modules/salmon/salmon.py`, read at tag v1.35) and **must be re-checked against real pipeline
output in task 12**. Task 10 records the real key names and where they live
(`magic-rnaseq/tests/reference/multiqc_general_stats_keys.json`, including the STAR counts of
PLAN.md 14.12 item 1), and task 13 runs `SUMMARY_JSON` on real `multiqc_data` before the push
gate (PLAN.md 14.12 item 3). Points to re-check in particular: the section keys under the custom
anchors `fastqc_raw` and `fastqc_trimmed`; `_1` / `_2` sample rows (no sample here has such a
suffix); the STAR `uniquely_mapped` and `multimapped` keys in general statistics and in the raw
`multiqc_star` table; and whether Bracken reports lack the unclassified line.

Derivation: `python3 rnaseq/de/scripts/make_de_fixtures.py` (see `rnaseq/de/README.md`). Each
directory holds one `multiqc_data.json` and is passed whole as the `multiqc_data` input of
`SUMMARY_JSON`, which reads `multiqc_data/multiqc_data.json`.

| Directory | Content |
|---|---|
| `multiqc_data/` | the main fixture (this file's tables) |
| `multiqc_data_no_raw/` | the main fixture without the `report_saved_raw_data` key (20 top-level keys instead of 21) |
| `multiqc_data_no_kraken/` | the main fixture without any Kraken section, header, raw table or data source (a `--skip_kraken` run); the string `kraken` occurs nowhere, in any case |
| `multiqc_data_hostile_ids/` | the main fixture plus the sample `PRJ042_S08; DROP TABLE` in every general-stats section, raw table and data source (STAR 90.0 %, 27000000 unique + 1500000 multi-mapped, Salmon 80.0 %, duplication 0.30, ordinary Kraken data) |

## Shape

- 21 top-level keys: `report_multiqc_command`, `report_data_sources`,
  `report_general_stats_data`, `report_general_stats_headers`, `report_creation_date` (fixed),
  `report_plot_data` (empty object), `config_analysis_dir`, `config_git_hash`,
  `config_intro_text`, `config_report_comment`, `config_report_header_info`,
  `config_script_path`, `config_short_version` (`1.35`), `config_subtitle`, `config_title`,
  `config_version` (`1.35`), `config_output_dir`, `config_sample_names_rename`,
  `config_sample_names_rename_buttons`, `config_analysis_dir_abs`, `report_saved_raw_data`.
- `report_general_stats_data`: section anchor, then sample, then metric, **raw** values.
  Sections: `fastqc_raw`, `fastp`, `fastqc_trimmed`, `star`, `salmon`, `samtools`, `picard`,
  `qualimap`, `kraken`.
- `report_saved_raw_data`: `multiqc_fastp`, `multiqc_star`, `multiqc_salmon`,
  `multiqc_picard_dups`, `multiqc_rseqc_infer_experiment`, `qualimap_rnaseq_genome_results`,
  `multiqc_kraken` (`{sample: {rank_code: {taxon: clade count}}}`, rank codes `U`, `R`, `D`, `K`,
  `P`, `C`, `O`, `F`, `G`, `S`).
- `report_data_sources` (`{module: {section: {sample: path}}}`), `config_analysis_dir_abs`,
  `config_script_path`, `config_output_dir` and `qualimap_rnaseq_genome_results.*.bam_file` hold
  synthetic path-like strings under `/synthetic/run/`, so tests can prove that no path reaches
  `magic_summary.json`.
- STAR values are floats, as `star.py` parses them (`float(...)`); `mapped` and `mapped_percent`
  are derived exactly as `star.py` does (`uniquely_mapped + multimapped`,
  `uniquely_mapped_percent + multimapped_percent`) and are therefore absent for `PRJ042_S05`.
  General statistics carry `total_reads`, `mapped`, `mapped_percent`, `uniquely_mapped`,
  `uniquely_mapped_percent`, `multimapped`; the raw `multiqc_star` table carries every parsed
  value.
- Kraken general statistics (`pct_top_one`, `pct_top_n`, `pct_unclassified`) are computed from
  the raw counts as `kraken.py` does (top species over all samples; `pct_unclassified` omitted
  when there is no `U` line).
- No fixture contains a `reads_after_trimming` key or value (retired by PLAN.md 14.12 item 1)
  and none contains an `aligned_reads` key: `aligned_reads` is what a consumer computes.

## Samples of the main fixture

Read depth is `aligned_reads` = STAR `uniquely_mapped` + `multimapped` (PLAN.md 14.12 item 1),
null when either count is missing. STAR `total_reads` and the fastp passed-filter count are
**decoys**: they are no longer depth sources. The fastp count is twice STAR `total_reads` for
every sample (reads against read pairs). `uniquely_mapped` = `round(total_reads *
uniquely_mapped_percent / 100)` exactly, and `uniquely_mapped + multimapped <= total_reads`.

| Sample | STAR unique % | `uniquely_mapped` | `multimapped` | `total_reads` (decoy) | fastp passed (decoy) | Salmon % | Picard dup (fraction) | Kraken |
|---|---|---|---|---|---|---|---|---|
| `PRJ042_S01` | 88.2 | 35280000 | 1600000 | 40000000 | 80000000 | 81.4 | 0.42 | `U` 713000, `R` 287000; species include `Homo sapiens` 124000 |
| `PRJ042_S02` | 79.5 | 28620000 | 1080000 | 36000000 | 72000000 | 84.0 | 0.35 | seven species; second largest `Escherichia coli <img src=x onerror=alert(1)>`, third `[Clostridium] scindens` |
| `PRJ042_S03` | 45.0 | 4500000 | 500000 | 10000000 | 20000000 | 50.0 | 0.50 | Bracken-style: no `U` entry, no `pct_unclassified`; `R` 500000 |
| `PRJ042_S04` | 85.0 | 4675000 | 220000 | 5500000 | 11000000 | 75.0 | 0.61 | ordinary (`U` 650000, `R` 350000) |
| `PRJ042_S05` | 91.0 | 29120000 | absent everywhere (no `multimapped*` key at all) | 32000000 | 64000000 | absent from every Salmon table | absent from every Picard table | ordinary (`U` 900000, `R` 100000) |
| `PRJ042_S06` | 80.0 | 27200000 | 2800000 | 34000000 | 68000000 | 45.0 | 0.28 | absent from every Kraken table |
| `PRJ042_S07` | absent | absent | absent | absent | 0 | absent | absent | absent |

`PRJ042_S07` is the sample dropped after fastp (PLAN.md 14.10 item 1): it appears only in the
`fastqc_raw` and `fastp` general-stats sections and in the raw `multiqc_fastp` table (not in
`report_data_sources` either), so no section that holds a summary metric key contains it, and
PLAN.md 14.9 item 9 keeps it out of the summary unless `sample_status` names it.

## Expected `magic_summary.json` values (default thresholds; confirmed by the SUMMARY_JSON tests)

Thresholds (PLAN.md 14.10 item 4 with 14.12 item 1, and 14.16 item 10): unique mapping pass 80 /
warn 50; `aligned_reads` pass 30000000 / warn 5000000; replicate Spearman pass 0.9 / warn 0.8.
`pass` at or above the pass value, `warn` at or above the warn value, `fail` below. The summary's
`thresholds` object lists these six values. `qc_status` is the worst flag in the order
`fail > warn > na > pass` (PLAN.md 14.9 item 6). Since PLAN.md 14.16 item 10 there is no
`quantification` flag and no `salmon_mapped_pct`: the fixture's Salmon values are still present
but no longer read.

| Sample | `uniquely_mapped_pct` | `aligned_reads` | `duplication_pct` | alignment | read_depth | `qc_status` | depth flag a consumer would wrongly get from `total_reads` / fastp count |
|---|---|---|---|---|---|---|---|
| `PRJ042_S01` | 88.2 | 36880000 | 42.0 | pass | pass | pass | pass / pass |
| `PRJ042_S02` | 79.5 | 29700000 | 35.0 | warn | **warn** | warn | **pass / pass** |
| `PRJ042_S03` | 45.0 | 5000000 | 50.0 | fail | warn (boundary) | fail | warn / warn |
| `PRJ042_S04` | 85.0 | 4895000 | 61.0 | pass | **fail** | fail | **warn / warn** |
| `PRJ042_S05` | 91.0 | `null` | `null` | pass | na | na | pass / pass |
| `PRJ042_S06` | 80.0 | 30000000 | 28.0 | pass (boundary) | pass (boundary) | pass | pass / pass |

Further decoy: `uniquely_mapped` alone would give `PRJ042_S03` `fail` (correct: `warn`) and
`PRJ042_S06` `warn` (correct: `pass`); treating `PRJ042_S05`'s missing `multimapped` as 0 would
give `warn` (29120000) instead of `na`. `duplication_pct` is the Picard fraction times 100,
rounded to two decimals.

Counters:

| `sample_status` input | `sample_count` | `n_pass` | `n_warn` | `n_fail` | `n_na` | `n_dropped` | other |
|---|---|---|---|---|---|---|---|
| absent, or `none_dropped` | 6 | 2 | 1 | 2 | 1 | 0 | `PRJ042_S07` is in no metric section (14.9 item 9) |
| `one_dropped` | 7 | 2 | 1 | 3 | 1 | 1 | `PRJ042_S07`: `pipeline_status` `dropped_no_reads`, `qc_status` `fail`, `uniquely_mapped_pct`, `aligned_reads`, `duplication_pct` all `null`, flags `alignment` and `read_depth` both `na` (PLAN.md 14.11 items 5 and 20, 14.12 item 1); Kraken `no_data` |
| `hostile_id` | 7 | 2 | 1 | 3 | 1 | 1 | as `one_dropped`, plus `omitted.sample_ids` 1 |

With `multiqc_data_hostile_ids/` the extra sample `PRJ042_S08; DROP TABLE` fails the ID pattern
and is dropped and counted in `omitted.sample_ids`.

Kraken. **Since PLAN.md 14.16 item 17 (task 11c) the summary no longer reads these Kraken data.**
Its Kraken block (`status`, `reads_screened`, `unclassified_pct`, and `top_hits` with
`pct_screened` and `pct_library`) comes only from the Kraken screening table that the pipeline's
`KRAKEN_SCREEN_TABLE` module gives MultiQC (`report_saved_raw_data`, the table whose rows carry
`reads_screened`). This fixture holds no such table, so a summary built from it reports every
sample's Kraken block as `no_data` with null values and no top hits (`not_run` only for
`multiqc_data_no_kraken/`), and no taxon name is read (`omitted.names_replaced` 0). The SUMMARY_JSON
tests derive a screening table from this fixture's counts (magic-rnaseq,
`modules/local/summary_json/tests/fixtures/README.md`). The table below is the earlier reading
(PLAN.md 14.9 item 8; top hits from the first populated rank of `S, G, F, O, C, P, K, D`,
`pct = count / (unclassified + root) * 100`), kept as a description of the counts:

| Sample | `status` | `unclassified_pct` | `top_hits` (rank `S`) |
|---|---|---|---|
| `PRJ042_S01` | `ok` | 71.3 | `Homo sapiens` 12.4, `Escherichia coli` 4.0, `Cutibacterium acnes` 2.5, `Staphylococcus epidermidis` 1.2, `Saccharomyces cerevisiae` 0.6 |
| `PRJ042_S02` | `ok` | 82.0 | `Homo sapiens` 6.0, `name_<n>` 3.0 (the hostile name, replaced and counted), `[Clostridium] scindens` 1.5 (kept: valid under PLAN.md 6.10), `Cutibacterium acnes` 0.9, `Staphylococcus epidermidis` 0.5 |
| `PRJ042_S03` | `ok` | `null` (no `pct_unclassified`) | inputs: `R.root` 500000, no `U`; `Homo sapiens` 400000, `Escherichia coli` 50000, `Cutibacterium acnes` 20000. **Open in PLAN.md:** how a missing `U` enters the denominator. The task 07 brief counts it as 0, which gives 80.0, 10.0, 4.0 |
| `PRJ042_S04` | `ok` | 65.0 | `Homo sapiens` 21.0, `Escherichia coli` 6.0, `Staphylococcus epidermidis` 3.0 |
| `PRJ042_S05` | `ok` | 90.0 | `Homo sapiens` 7.0, `Cutibacterium acnes` 1.2, `Escherichia coli` 0.8 |
| `PRJ042_S06` | `no_data` | `null` | `[]` |

Under that earlier reading `omitted.names_replaced` was 1 for the main fixture (only the `<img`
taxon). With `multiqc_data_no_kraken/` every sample is `not_run`. With `multiqc_data_no_raw/`
the Kraken general statistics remain without a screening table: every sample is `no_data`.
