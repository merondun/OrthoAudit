# OrthoAudit validation

Validated on Linux, Python 3.12. The included CI matrix also specifies Python 3.10 and 3.11; those jobs have not been executed in this workspace.

## Rename verification

The OrthoAudit source passes all 35 existing unit and fixture integration tests on Linux with Python 3.12. The public command, module, packaging, Conda files and examples use `orthoaudit`; internal identifiers and cache markers retain their original values for compatibility with existing scans. The real executable and live download checks below were performed on the initial build before the naming change.

## Automated tests

Run `python -m unittest discover -s tests -v` from the source directory. The suite covers:

- GFF3/GTF hierarchy inference, unsorted input, orphan RNA containers and direct gene-to-CDS records.
- Repeated GTF tags, encoded delimiters, shared exons within one gene and multipart CDS IDs.
- Merging of repeated GTF evidence attributes, rejection of repeated identifiers, and continued exclusion of `transl_except` transcripts from standard translation.
- Rejection of ambiguous duplicate files/IDs, missing parents, cycles, cross-gene shared features, incompatible strands, coordinates and missing CDS phases.
- Auxiliary RefSeq feature preservation, original scores, embedded FASTA notices and nonstandard-code translation exclusion.
- Placeholder filtering, symbol/display-name priority, nearest-reference selection, preferred-reference overrides and order-independent seeded ties.
- Strand-aware exon/CDS overlap, unknown-strand review, disrupted-hit classification and empty/corrupt stage caches.
- Full fixture `scan` → `assign`, default OrthoFinder cleanup, exact-sequence query deduplication and no-work reruns.
- Recovery after a failed external tool, input-change invalidation, cache tampering and safe handling of changed assignment settings.
- OrthoFinder execution through a short alias beneath a long output path; retention, resumption and invalidation of a failed OrthoFinder run.
- Display labels from both NCBI JSON key styles, and the fallback without NCBI metadata.
- Symbols that equal the gene ID (NCBI GTF layout), and the per-sample orthogroup gap table.
- The clade query: shared sets below a node, a target outside the clade, exclusions, unnamed annotations and its refusals; assigned annotations read back by `gene_symbol` alone.
- The 0.2.1 results layout (`summary.tsv`, `orthogroup_gaps.tsv`, `figures/`, `missing/`, `extras/`), the `any_asm` and `conserved_all_asm` tables, `--rescue-scope all` as the default, and `clade` and the report refresh on a scan written in the earlier flat layout (also run by hand on a fixture scan made with the 0.2.0 code). The runtime of the default scope on real genomes has not been measured.
- Ensembl stable IDs and other placeholders as non-symbols, the identifier-like name warning, placeholder exclusion at assignment time and the assignment summary outputs.
- GFF3 attribute keys that start with a digit; missing-symbol tables and rescue planning with an unnamed annotation in the scan; the marker fraction, including its use on a finished scan.
- NCBI archive extraction/reuse and rejection of incomplete local pairs.
- Failure before publication when `--require-exons` is not satisfied.

External-tool fixtures are deterministic stand-ins, not biological validation. The separate real-tool checks below exercise actual executable interfaces and output parsers.

## Real executable smoke test

Executed `examples/make_demo.py`, then a complete scan and assignment using:

| Executable | Tested version |
| --- | --- |
| gffread | 0.12.7 |
| OrthoFinder | 2.5.5 |
| DIAMOND | 2.1.8 |
| MCL | 14-137 |
| FastME | 2.1.6.3 |
| miniprot | 0.13-r248 |

The synthetic input comprises four genomes, 24 designed protein families, and 22 annotated genes in sample A versus 24 in the others. It contains an intentional naming difference, an annotation omission and a sequence omission.

| Planted sample A case | Observed scan status |
| --- | --- |
| DEMO001 annotated as OLD_NAME | `annotated_different_symbol` |
| DEMO004 sequence present, annotation omitted | `unannotated_hit` |
| DEMO005 sequence and annotation omitted | `no_detectable_sequence` |

`assign --require-exons` produced 22 genes and 22 transcripts in a revalidated GFF3 and a GTF. Raw OrthoFinder directories had already been removed. A repeated scan with a different thread count reused all completed stages; a repeated assignment reused its completed output set. This verifies the intended restart/cleanup interaction for the example.

## 0.1.5 real-tool checks

Performed on Linux with Python 3.13, OrthoFinder 2.5.5 run from source with its bundled DIAMOND 2.0.13, MCL and FastME 2.1.4, on the four OrthoFinder example proteomes.

- FastME accepted a 256-character input path and failed at 257 characters with a truncated file name; OrthoFinder then stopped at species-tree inference with no rooted tree.
- The orthology stage beneath a 168-character output directory completed through the short alias. Repeated runs of identical input differ slightly in ortholog pairs with these tool versions, with or without the alias, so results were not compared byte for byte.
- With FastME made to fail during species-tree inference, the raw run was retained; the next run resumed with `orthofinder -b`, ran no new DIAMOND search and completed.
- NCBI Datasets CLI 18.42.0 `summary genome accession --as-json-lines` returned snake_case keys (`organism_name`, `common_name`, `assembly_info.assembly_name`); labels resolved for 14 vertebrate RefSeq accessions.

Not tested: a scheduler-managed cluster, a `TMPDIR` on a different filesystem type, and resumption of a whole-vertebrate run.

## Live NCBI download and parsing

The actual NCBI Datasets CLI downloaded `GCF_000005845.2` with genome and GFF3. The package was extracted into matched compressed files. The complete annotation passed parser/coordinate checks: 4,651 genes, 4,524 explicit or inferred transcript containers, including preserved RefSeq mobile elements and other auxiliary features. This was a download/parser test, not a bacterial orthology benchmark; nonstandard translation tables are excluded from the current standard-code extraction path.

## Deployment checks and remaining limits

The Python source distribution and wheel are built from the delivered source. Installation and CLI entry-point checks are performed on the wheel. A local Conda recipe and environment file are included. For 0.2.3 the recipe's install step and test commands were run in a clean Python environment with stand-in executables; the recipe has not been built with conda-build here, nor submitted to Bioconda.

Whole chicken/crocodile/mammal annotation runs, wall-time benchmarks, peak-memory estimates, Windows/WSL and macOS execution, and biological sensitivity/specificity benchmarking remain untested. The user supplied workflow scripts rather than full genomic input files. The release should be validated on those real datasets before public release.

The inferred tree and gene identities in synthetic data should not be interpreted biologically. In real data, alignment failure is not proof of evolutionary loss, and an aligned homolog is not necessarily the ortholog sought. All transferred symbols are labelled provisional, and evidence/alternatives remain available for review.
