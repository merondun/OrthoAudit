# OrthoAudit

![](docs/orthoaudit.png)

**Find the genes your annotation forgot, and name the ones it left anonymous.**

Hand it a pile of annotated genomes. OrthoAudit runs OrthoFinder and miniprot across all of them and tells you, genome by genome, which gene names are missing, whether the sequence is actually sitting there unannotated, and which genes are just hiding under another name.

Three commands:

| Command | What it does |
| --- | --- |
| `scan` | Compares every annotation against every other. The slow one; go get a coffee. |
| `assign` | Names and renumbers one annotation using a finished scan. |
| `clade` | "What do all the other genomes have that mine doesn't?" Asks that of a finished scan. |

## Install

```bash
mamba create -n orthoaudit -c heritabilities -c conda-forge -c bioconda orthoaudit -y
```

or if you clone the repo: 

```bash
conda env create -f environment.yml
conda activate orthoaudit
python -m pip install . --no-deps --no-build-isolation
orthoaudit --help
```

## The quick tour (real genomes, a few minutes)

Three ~12 Mb yeast genomes, straight from RefSeq: *S. cerevisiae*, *S. paradoxus* and *S. mikatae*. 

```bash
# 1. compare the three annotations
orthoaudit scan --outdir yeast --threads 8 \
  --accessions GCF_000146045.2 GCF_002079055.1 GCF_947241705.1 \
  --exclude-symbol-regex '^(Y[A-P][LR]\d{3}[WC]|SPAR_|SMKI)'

# 2. S. mikatae has ~540 coding genes with no name: name what orthology can, renumber the lot
orthoaudit assign --scan yeast --sample GCF_947241705.1 \
  --out-prefix yeast_named/Smik --id-prefix SMIK_

# 3. how does S. mikatae stand on every symbol S. cerevisiae and S. paradoxus share?
orthoaudit clade --scan yeast --target GCF_947241705.1 \
  --between GCF_000146045.2 GCF_002079055.1 --out-prefix yeast_clades/Smik
```

Why the regex? These annotations give unnamed genes their locus tag as a stand-in name (`YAL067W-A`, `SPAR_G00020`, `SMKI01G0010`). `--exclude-symbol-regex` stops those counting as gene names, so the missing lists stay about real symbols.

`--sample`, `--target` and `--between` take the sample names that `scan` prints; for downloaded genomes that is the accession. Your own files go in with `--inputs` (next section), alone or alongside `--accessions`.

## Inputs

At least three genomes, each a FASTA plus a GFF3 or GTF (gzip is fine). Four or more makes a better comparison. Pick whichever is least effort:

- **A folder** of matching pairs: `Duck.fa.gz` + `Duck.gff3.gz`, `Human.fasta` + `Human.gtf`, and so on.
- **A manifest** (`--manifest samples.tsv`) with columns `sample`, `genome`, `annotation`.
- **Accessions** (`--accessions GCF_...`, version included): OrthoAudit downloads the genome and annotation for you.

Sequence names in the annotation must match the FASTA exactly. Not sure your files will behave? `orthoaudit scan ... --preflight-only` checks everything and runs nothing.

## What you get

```
audit/results/
  summary.tsv            one row per genome: the headline numbers
  orthogroup_gaps.tsv    the genes behind the coloured bars in the figure
  figures/               completeness and symbol-count plots (PDF + PNG)
  missing/               the gene lists, two per genome (below)
  extras/                every other table, for when you want to dig
```

### How complete is my annotation?

![Orthogroup completeness](docs/orthogroup_completeness.png)

A BUSCO-like view, but using your own set of genomes rather than a predefined lineage database. Each genome is assessed against orthogroups that occur as single copies in at least 90% of the other genomes (`--marker-fraction 0.9`).

- **Blue — Single copy:** one annotated gene in the orthogroup.
- **Green — Multiple copies:** more than one annotated gene in the orthogroup.
- **Yellow — Rescuable:** no annotated member, but a confident, symbol-linked genomic hit was found.
- **Red — Unresolved:** no confident rescue, or the orthogroup was not searched.

The percentage counts annotated single- and multiple-copy orthogroups as present. The right-hand panel zooms in on everything that isn't single copy, where most of the interesting differences tend to hide.


### How well are my genes named?

![Annotation symbol coverage](docs/symbol_counts.png)

Having a gene and knowing what to call it are two different things. This figure looks at CDS-bearing gene models and how many have informative gene symbols.

- **Blue — Distinct symbols:** unique gene names, ignoring capitalization.
- **Green — Excess symbol occurrences:** additional gene models sharing an existing symbol. Not necessarily biological duplications.
- **Yellow — Reference-supported unnamed:** unnamed genes with concordant named orthologues in at least two reference genomes. Good candidates for `assign`.
- **Grey — Other unnamed / placeholder:** gene models without an informative symbol or sufficient naming support.

The three numbers beside each bar are distinct symbols / currently named gene models / total CDS-bearing gene models.

Both figures follow the inferred species tree (topology only, not evolutionary distances).



The two lists in `missing/`:

- `<sample>.any_asm.tsv`: every symbol this genome lacks that **at least one** other annotation has. Big, flat, and happy in `read.delim()`.
- `<sample>.conserved_all_asm.tsv`: the short list, symbols **every** other named annotation has, with full alignment evidence.

**"Missing" means the name is missing, not necessarily the gene.** The `status` column tells you which:

| Status | In plain words |
| --- | --- |
| `annotated_different_symbol` | The gene is there, wearing another name. |
| `annotated_without_symbol` | The gene is there, with no name at all. |
| `annotated_unlinked` | The sequence sits inside an annotated gene that orthology didn't link. Often a merged model or a paralogue; worth a look. |
| `unannotated_hit` | The sequence is there and nothing is annotated on it. A real gap. |
| `overlap_review`, `disrupted_hit`, `partial_hit` | Something is there, but it is partial, broken or only grazes a gene. |
| `no_detectable_sequence` | Nothing found. A candidate loss, not proof of one. |
| `no_coding_model` | No protein to search with (non-coding genes). Can't say. |
| `outside_rescue_scope`, `not_searched` | Not searched (`--rescue-scope universal` or `--no-rescue`). |

`assign` writes a renamed `.gff3` and `.gtf`, a table of what was named from where, and a summary figure. `clade` writes one row per shared symbol plus a small summary.

### Finding priority gaps worth investigating

Want to find genes that other genomes have but yours forgot to annotate?

```bash
N_GENOMES=3  # minimum number of other genomes supporting the symbol

awk -F '\t' -v n="$N_GENOMES" \
  '$3 >= n && $5 == "unannotated_hit" {print $6":"$7"-"$8}' \
  audit/results/missing/<sample>.any_asm.tsv
```

This prints genomic coordinates ready to paste into IGV. Increase `N_GENOMES` for stronger comparative support, or swap `unannotated_hit` for another status to investigate different annotation problems.

## Handy knobs

| Want to... | Use |
| --- | --- |
| Search fewer symbols, finish sooner | `scan --rescue-scope universal` |
| Stop serial IDs counting as gene names | `--exclude-symbol-regex '^LINC\d+$'` (preflight suggests patterns) |
| Change how strict the completeness figure is | `--marker-fraction 1` |
| Redraw figures and tables without rerunning anything | `python -m orthoaudit.report --outdir audit` |
| Trust one reference above the others when naming | `assign --preferred-reference SAMPLE` |
| Let orthology overrule existing names | `assign --override-native` |
| Leave out custom annotations when defining a clade | `clade --exclude SAMPLE` |
| Keep the raw OrthoFinder and miniprot files | `scan --keep-work` |

## Good to know

- **Reruns are cheap.** Finished stages are verified and reused, so a crashed scan restarts at the stage it was on. A new OrthoAudit version rebuilds everything.
- **Placeholders aren't names.** `LOC123`, `ENSGALG000...` and friends never count as symbols.
- **An annotation with no names still gets audited**, it just can't vouch for anyone else's names.
- **It tidies up.** Raw OrthoFinder output is deleted once the compact evidence is saved.
- **Keep some scepticism.** A protein hit is not proof of orthology and no hit is not proof of loss. The thresholds are exploratory ([Li, 2023](https://doi.org/10.1093/bioinformatics/btad014)), and the comparison is relative to the genomes you supplied, not an absolute completeness score.

## Try the demo

```bash
python examples/make_demo.py --outdir demo_inputs
orthoaudit scan --inputs demo_inputs --outdir demo_scan --threads 2
orthoaudit assign --scan demo_scan --sample A --out-prefix demo_named/A --id-prefix DEMO_
python -m unittest discover -s tests -v
```

Sample A is rigged: `DEMO001` is annotated as `OLD_NAME`, `DEMO004` has sequence but no annotation, and `DEMO005` is gone entirely.

## More

- [Reference](docs/reference.md): every output column, status, input rule and restart behaviour, in full.
- [Validation](docs/validation.md): what has been tested, and what hasn't.
- [Build and distribute](docs/distribution.md): the conda recipe, your own channel, Bioconda.

## Method references

- OrthoFinder: [Emms & Kelly, 2019](https://doi.org/10.1186/s13059-019-1832-y)
- Miniprot: [Li, 2023](https://doi.org/10.1093/bioinformatics/btad014)
- GffRead: [Pertea & Pertea, 2020](https://doi.org/10.12688/f1000research.23297.2)
- Downloads: [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/command-line/datasets/download/genome/)
