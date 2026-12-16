# OrthoAudit reference

The long version: every rule, table and caveat that the [README](../README.md) skips.

## Inputs

Provide at least three annotated genomes. Four or more is preferable for an informative comparative analysis; three taxa constrain unrooted topology. Each input is an annotation/assembly dataset, so several assemblies of one biological species can be compared. Output filenames use dataset IDs, not inferred taxonomic labels. 

Accepted pairs:

```text
inputs/Chicken_Custom.fa.gz
inputs/Chicken_Custom.gff3.gz
inputs/Duck.fna.gz
inputs/Duck.gff.gz
inputs/Human.fasta
inputs/Human.gtf
```

Extensions: `.fa`, `.fna`, `.fasta` and `.gff`, `.gff3`, `.gtf`, optionally gzip-compressed. FASTA identifiers are the first whitespace-delimited header token; annotation sequence IDs must match exactly.

Alternatively, use a TSV manifest:

```text
sample	genome	annotation
Chicken_Custom	/path/chicken.curated.fa.gz	/path/chicken.genomic.gff.gz
Duck	/path/duck.fa.gz	/path/duck.gff.gz
Human	/path/human.fa.gz	/path/human.gtf.gz
```

```bash
orthoaudit scan --manifest samples.tsv --outdir audit --threads 24
```

Input directories are non-recursive and should contain the intended genome/annotation pairs only!

### NCBI accessions, or mixed inputs

```bash
# downloads go into audit/inputs/ when --inputs is omitted
orthoaudit scan --outdir audit --threads 24 \
  --accessions GCF_036370855.1 GCF_016700215.2 GCF_000001405.40

# add accessions to a directory that already contains custom pairs
orthoaudit scan --inputs inputs --outdir audit --threads 24 \
  --accessions GCF_036370855.1 GCF_047663525.1
```

The NCBI Datasets CLI retrieves the genome and GFF3 together. Files are saved as `<accession>.fa.gz` and `<accession>.gff.gz`, with a small download metadata JSON. Matching local pairs are reused, including prefixes such as `GCF_036370855.1_bDroNov1.hap1_genomic`. Accessions must include their version. An assembly with no available annotation fails!

An incomplete local pair fails rather than mixing an unknown/custom file with a downloaded counterpart. Finish that pair, move it aside, or use a clean download directory. NCBI can revise an annotation without changing the assembly version; the metadata and input hashes record the actual files used.

## Main scan outputs

`audit/results/` holds two tables and three folders:

| Output under `audit/results/` | Contents |
| --- | --- |
| `summary.tsv` | One row per sample: gene, protein and symbol counts, the number of symbols it lacks (`missing_symbols_present_in_all_others`, `missing_symbols_present_in_any_other`) and the completeness figure's numbers (`marker_orthogroups`, `orthogroups_single_copy`, `orthogroups_multiple_copies`, `orthogroups_rescuable`, `orthogroups_unresolved`). |
| `orthogroup_gaps.tsv` | The genes behind the non-single-copy bars of the completeness figure: one row per sample and conserved orthogroup that is `unresolved`, `rescuable` or `multiple_copies`, named by the symbol the other assemblies use most. `symbol_evidence` gives that symbol's status in the sample (for example `no_detectable_sequence` or `outside_rescue_scope`), `gene_ids` the sample's own copies and `rescue_locus` the rescuable location. Unresolved is not proof of absence. |
| `figures/` | `orthogroup_completeness.pdf` / `.png`: panel A, relative conserved orthogroup coverage; panel B, absolute counts of multiple-copy, rescuable and unresolved groups, with exact counts for all four categories. `symbol_counts.pdf` / `.png`: CDS-bearing models by distinct symbols, excess symbol occurrences, reference-supported unnamed and other unnamed models. Height scales with sample count; override with `--figure-height`. |
| `missing/<sample>.any_asm.tsv` | Every symbol the sample lacks that **at least one other annotation** carries, one flat row per symbol (no JSON column; reads directly with `read.delim`). `annotations_with_symbol` counts the annotations carrying it and `other_named_annotations` is the number that could (so the two are equal for a symbol every other named annotation has); `annotations` and `reference_gene_ids` are parallel `;`-separated lists naming those annotations and their gene IDs (several genes in one annotation are `,`-separated; IDs differ between annotations). `status` is the sample's evidence status (below), with the linked or overlapped genes in `target_gene_ids` / `target_symbols` and the best alignment in `seqid`, `start`, `end`, `strand`, `coverage`, `identity`. These files are large when many symbols belong to few annotations. |
| `missing/<sample>.conserved_all_asm.tsv` | The subset carried by **every other input that has symbols**, with the full alignment evidence (including a JSON `evidence` column). An annotation without any symbols is not counted as a reference, so it neither empties the other tables nor is skipped itself: its own table lists every symbol the named annotations share, and the `status` column separates genes that are annotated but unnamed (`annotated_without_symbol`) from genes with no annotated ortholog. Header-only files mean no candidates. |
| `extras/` | Supporting tables: `symbol_matrix.tsv` (one row per accepted symbol, one column per dataset, with gene IDs or an evidence status), `gene_matrix.tsv` and `symbol_evidence.jsonl` (gene lookups and machine-readable evidence), `missing_all_other_species.tsv` (the conserved tables combined), `symbol_counts*.tsv`, `symbol_coverage_cds.tsv`, `symbol_recovery_candidates.tsv`, `orthogroup_completeness.tsv` and `_detail.tsv`, `rescuable_orthogroup_hits.tsv`, `repeated_symbol_audit.tsv` and `_detail.tsv` (repeated CDS-bearing symbols with orthogroup classifications and per-model coordinates), `sample_metadata.tsv`, and the species tree drawn on the figures. |

`complete.json` is the stage receipt; leave it in place. Scans written before 0.2.1 keep these files at the top of `results/`, with the conserved tables as `missing/<sample>.tsv`; `assign`, `clade` and the report refresh read either layout. No whitelist, clade panel, expression analysis or gene-rescue editing is included.

The completeness marker set is defined separately for each assembly: at least 90% of the other assemblies must contain exactly one translated gene in the orthogroup. `--marker-fraction` changes that share (for example `1` for orthogroups that are single copy in every other assembly); the value is shown on the figure and recorded in `extras/orthogroup_completeness.tsv`. Counts refer to orthogroups, not excess gene copies. The symbol plot counts excess occurrences as named CDS-bearing models minus distinct case-insensitive symbols. Repeated-symbol groups may reflect paralogues, alternative assembly loci, redundant models or naming conventions; orthogroup classifications are review aids, not duplication calls. The audit distinguishes multiple observed orthogroups, one shared orthogroup, partial evidence and no orthogroup evidence. It does not infer alternative haplotypes from contig names. Reports describe scan inputs, not later assignments.

Regenerate reports from a completed scan without rerunning external tools: `python -m orthoaudit.report --outdir audit` (writes to `audit/coverage/`, in the same layout as `results/`). This rewrites `summary.tsv`, the figures, the coverage tables and both `missing/` tables from the scan's recorded evidence, for a scan made by any version. `--marker-fraction` and `--destination` let you compare marker thresholds side by side, for example `python -m orthoaudit.report --outdir audit --marker-fraction 1 --destination audit/coverage_all`. No search is repeated: symbols the scan did not search stay `outside_rescue_scope` until the scan itself is rerun.

Figure labels are display-only and never change sample IDs; `extras/sample_metadata.tsv` records the mapping. For a sample ID that starts with a versioned NCBI assembly accession, the figures print the common name from NCBI Datasets (the scientific name when there is none) with the sample ID in italics beneath. Other samples, and accessions without NCBI metadata (no `datasets` command or no network access), show the sample ID only, and one warning lists the affected accessions. Metadata are cached in `audit/metadata/ncbi/`, so regenerating the reports once on a machine with network access also supplies the names for later offline scans.

**"Missing" is initially a missing symbol, not a claim that a biological gene is absent.** A differently named ortholog therefore belongs in this table. Symbol comparison is case-insensitive; original capitalization is preserved for display. `-L1` suffixes are not automatically collapsed into a different symbol. The summary counts all genes, including noncoding genes and pseudogenes, and separately reports genes that produced a representative protein. It does not present protein-only counts as total annotation size.

### Evidence statuses

| Status | Interpretation |
| --- | --- |
| `present` | The original annotation carries the symbol. This alone does not establish orthology. |
| `annotated_different_symbol` | OrthoFinder links to an annotated gene carrying another accepted symbol. |
| `annotated_without_symbol` | OrthoFinder links to an annotated gene with no accepted symbol. |
| `annotated_unlinked` | A confident protein alignment overlaps same-strand annotated exon/CDS bases by the required fraction, but no orthology link was inferred. Requires review for paralogy/model differences. |
| `unannotated_hit` | A confident protein alignment with no same-strand exon/CDS overlap: candidate annotation gap. |
| `overlap_review` | A confident alignment overlaps annotated exon/CDS sequence, but below the overlap threshold. |
| `disrupted_hit` | Coverage/identity thresholds pass but miniprot reports frameshifts or internal stop codons. |
| `partial_hit` | Detectable alignment fails the coverage and/or identity threshold. |
| `no_detectable_sequence` | All attempted donor protein searches yielded no reported hit; candidate sequence absence, not proof. |
| `no_coding_model` | No donor protein is available; protein alignment cannot assess this symbol. |
| `outside_rescue_scope` | Not searched: the scan used `--rescue-scope universal` (the default before 0.2.1) and the symbol is not carried by every other annotation that has symbols. |
| `not_searched` | Miniprot was disabled with `--no-rescue`. |

By default (`--rescue-scope all`), miniprot searches each genome for every symbol its annotation lacks that any other annotation carries and that orthology did not already link to one of its genes. `--rescue-scope universal` restricts the search to symbols carried by every other annotation that has symbols; it is faster, and leaves the rest as `outside_rescue_scope`. Orthology and direct-symbol lookups cover all inputs in either mode. Noncoding genes remain in counts and symbol tables; this protein-based workflow does not establish sequence absence of noncoding genes.

Default exploratory thresholds: query coverage ≥0.70, amino-acid identity ≥0.30, same-strand exon/CDS overlap ≥0.50 of aligned coding bases, maximum intron 500,000 bp, up to five reported hits per query. These are configurable audit thresholds, **not calibrated universal orthology or absence criteria**. Miniprot is a protein-to-genome aligner, not an independent orthology test. Similar paralogs, divergence, assembly gaps and model errors can affect calls; see [Li, 2023](https://doi.org/10.1093/bioinformatics/btad014).

## What `assign` does

1. Reads the normalized annotation and the rooted species tree archived by the matching scan. No original input files or raw OrthoFinder directories are needed.
2. Uses named, pairwise OrthoFinder orthologs as donors. Starting at the target tip, successive ancestral nodes define tiers of phylogenetic proximity. Branch lengths and support values do not determine priority.
3. Preserves an unambiguous native symbol by default, recording discordant donor evidence as `native_conflict_review`. Conflicting native candidates are recorded without choosing a definitive symbol. `--override-native` allows orthology-based replacement.
4. For eligible transfers, chooses candidates from the nearest named tier, unless `--preferred-reference` supplies named orthologues. Within this pool, each reference dataset supports each candidate at most once. Other tiers break remaining ties in rank order; they cannot introduce new candidates. Multiple assemblies of the same species count separately.
5. Leaves residual ties unresolved (retaining an existing unambiguous native symbol if present). Explicit `--tie-policy seeded` permits a reproducible random choice among remaining candidates. All choices remain provisional; evidence, original symbols, candidates, support and changes are recorded.
6. Renumbers genes in natural contig/coordinate order, then transcripts and child features. Repeated symbols retain the same `gene_symbol` with unique display names. If exactly one locus retains a matching native symbol, it keeps the bare display name; other copies receive `-L#` suffixes. Otherwise all copies receive suffixes.

Outputs: `.gff3`, `.gtf`, `.symbols.tsv`, `.id_map.tsv`, `.reference_order.tsv`, `.assignment.json`, `.summary.tsv`, `.repeated_symbols.tsv`, `.summary.png`/`.summary.pdf` and a `.complete.json` receipt. `.summary.tsv` counts the outcome for every gene, the reference each transferred name came from, how many reference datasets carry it and how many transferred names had a competing candidate; the figure shows the same. `.repeated_symbols.tsv` lists every name that ended up on more than one gene, which can reflect paralogues, split models or one reference gene matching several loci. All ortholog-derived names are explicitly provisional. Original identifiers/names are retained as attributes and in the mapping table. Source RefSeq protein/transcript accessions are retained as naming evidence.

The emitted GFF3 is parsed again before publication. Multi-parent children belonging to one gene remain multi-parent in GFF3 and are emitted once per transcript in GTF. Features are not flattened according to row adjacency. `assign` does not add missing biological genes, change exon/CDS coordinates, or infer exons from gene spans.

Use `--require-exons` when preparing a reference for exon-counting software such as your PIPseeker workflow. Otherwise transcripts lacking exons are reported in `.assignment.json` and on screen; a structurally valid GTF can still be unsuitable for exon counting. Existing outputs are reused only when settings and checksums match. Different or modified outputs require a new prefix or explicit `--overwrite`.

## Symbols shared by a clade

`orthoaudit clade` asks, from a completed scan and without rerunning any tool, how one sample stands on every symbol that a whole clade carries:

```bash
orthoaudit clade --scan audit --target my_annotation \
  --between GCF_030867095.1_rAllMis1_genomic GCF_001723895.1_CroPor_comp1_genomic \
  --exclude croc_custom --out-prefix clades/my_annotation.crocodilians
```

The clade is everything below the most recent common ancestor of the two `--between` samples on the tree drawn in the scan figures. The shared set is the symbols carried by every annotation in that clade. The target never defines the set, annotations without any symbols are skipped, and `--exclude` leaves out others, such as custom annotations. A node close to the tips therefore gives a long list and a deep node a short one. The target may sit inside or outside the clade.

`.clade_symbols.tsv` has one row per shared symbol with the target's evidence status (see Evidence statuses), the linked gene and its symbol, whether the symbol is single copy in every defining annotation, and the alignment evidence. `.clade_summary.tsv` records which annotations defined the set and the count of each status. Symbols the scan did not search are `outside_rescue_scope`; this only happens for scans run with `--rescue-scope universal`, which was the default before 0.2.1.

## Preflight and unusual annotations

```bash
orthoaudit scan --inputs inputs --outdir audit --threads 24 --preflight-only
```

Preflight runs for every sample before translation or orthology. It checks matching pairs, gzip readability, FASTA uniqueness/content, nine-column annotation rows, coordinates, sequence ID compatibility, ID duplication, parent existence, cycles, strand agreement and hierarchy containment. CDS phase must be explicitly 0/1/2; phase discontinuities and overlapping CDS blocks are reported. Mixed GFF/GTF attribute styles are detected per row. A GTF record may repeat descriptive evidence attributes (`db_xref`, `inference`, `gene_synonym`, `transl_except`, `note`, `experiment`, `function`, `EC_number`, `old_locus_tag`, `tag`, `ont`, `go_component`, `go_function`, `go_process`); their values are merged in input order. Any other repeated key, including `gene_id`, `transcript_id` and the symbol attributes, is rejected.

Supported normalizations are recorded in `preflight.json`: GTF gene/transcript containers can be inferred from explicit IDs; missing GFF gene containers can be inferred from transcript Parent IDs; orphan RNA features receive gene containers; direct gene children receive transcript containers; child rows without IDs receive stable row IDs. A feature shared between different genes is rejected because renumbering its ownership would be ambiguous. Unknown missing Parent IDs are not guessed.

Original scores are preserved as attributes and the score column is normalized to `.`. Embedded FASTA is ignored in favour of the separately paired assembly, with a notice. Sequence IDs are never silently changed between `chr1`, accession names and numeric names. Circular features extending beyond contig length require explicit reconciliation before this release can process them.

Known placeholder patterns (`LOC...`, `GALGAL_...`, `CROPOR_...`, RefSeq transcript/protein IDs, Ensembl stable IDs such as `ENSGALG00010011577`, etc.) are excluded from symbols. Extend them with `--exclude-symbol-regex`. An annotation written by `orthoaudit assign` is read by its `gene_symbol` attribute alone, because its `gene_name` and `Name` fall back to the new gene ID for genes that received no name. Preflight also reports accepted names that share one text frame around a number of five or more digits (for example `LINC01234`, written `LINC#`) when a sample has at least 20 of them, and prints a ready-made `--exclude-symbol-regex` for them; they stay symbols unless you exclude them. `assign` applies the current placeholder rules and its own `--exclude-symbol-regex` to a finished scan: such names are neither kept as existing names nor transferred from a reference, and are recorded in the `symbol_excluded` column. An explicit symbol attribute (`gene_symbol`, `gene`, `symbol`, `gene_name`) is accepted even when it equals the gene ID, as in NCBI GTF files; a `Name` that only repeats the ID is not. `gene_symbol` takes priority over display-oriented `gene_name`/`Name` on each feature; unresolved differences among gene/transcript/CDS records remain visible as symbol candidates.

Translation uses gffread and selects the longest protein per gene, with deterministic ties. Internal stops are reported and converted to `X`. Transcripts explicitly marked with a nonstandard `transl_table` or `transl_except` are excluded from this standard-code translation path and appear among coding genes without proteins; this release does not silently translate them using the wrong genetic code. Repeated `transl_except` values are preserved as text only; exception-aware translation is not implemented. If a nonstandard code is not marked in the annotation, it cannot be detected automatically. The default maximum untranslated coding-gene fraction is 5%; override only after inspecting `translation.json` and the gffread logs. Protein-based evidence is principally intended for nuclear gene annotations.

## Restart, disk use and performance

Completed stages have SHA-256 input/parameter/tool fingerprints, output checksums and a completion receipt. A nonempty file alone never means success. Empty alignment results are valid completed results. Input changes invalidate affected stages; changing only `--threads` does not invalidate biological outputs. Fingerprinting reads input files sequentially on reruns, but avoids repeating the analyses.

Each sample is translated separately; inputs are not modified and gffread indexes are written only in temporary working space. Each target genome is indexed once per active rescue stage, donor queries are batched, and identical protein sequences are deduplicated across references. A completed miniprot index can be reused after an interrupted alignment. Chromosome-indexed, strand-aware exon/CDS intervals replace the previous full gene-span overlap scans.

By default, **all raw OrthoFinder results are deleted after validated compact orthology evidence has been created**. Retained evidence comprises the rooted tree, pairwise ortholog edges, orthogroup lookup, provenance, representative proteomes, normalized annotations, miniprot evidence and final tables. Raw miniprot indexes, query files and alignment text are also removed after the compact evidence stage completes. `--keep-work` retains these large intermediates; use it on the first real validation run if you want to inspect them. Already deleted raw intermediates are not recreated merely by adding `--keep-work` to an unchanged completed run.

FastME truncates input file names beyond 256 characters, which makes OrthoFinder's species-tree step fail beneath deeply nested output directories. When the working path would be too long, OrthoFinder is run through a short symbolic link created in `TMPDIR` (or `/tmp`); all data stay in `--outdir` and the link is removed afterwards. If no short link can be created, the scan stops before starting OrthoFinder.

If OrthoFinder fails after its all-versus-all sequence search has finished, the raw run is kept in `audit/work/orthofinder_failed/`. The next scan with unchanged proteomes and tool versions resumes from that search (`orthofinder -b`) instead of repeating it; delete the directory to force a new search. A run that fails before the search finishes, or a process killed outright (for example at a scheduler time limit), restarts the stage from its beginning.

Only internally created files are cleaned. `--orthofinder-results /path/Results_*` imports one existing result set and never deletes it. External results must use exact sample prefixes and original gene IDs matching the current translated proteomes; their original biological input provenance cannot be established from IDs alone. Do not point the importer at results from a different annotation revision.

An interrupted external analysis stage can restart from its beginning; this is stage-level restartability, not a promise to resume every internal OrthoFinder search. Successful earlier stages are preserved. A lock prevents concurrent writers to the same output directory. Multi-file assignment publication uses backups and rollback for handled failures; abrupt host loss can still interrupt publication, and the completion receipt must be present and valid before consuming outputs.
