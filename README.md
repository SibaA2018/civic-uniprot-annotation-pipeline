# CIViC → UniProt Annotation Pipeline

A Python pipeline that converts **CIViC clinical variant evidence** into **UniProt protein annotation lines**. It reads a CIViC evidence TSV export, extracts the genes in each molecular profile, maps them to reviewed human UniProt accessions, and writes one annotation line per evidence record and protein.

---

## What the pipeline does

1. **Loads** a CIViC "Accepted Clinical Evidence Summaries" TSV.
2. **Drops records** that should not be annotated:
   - records flagged in CIViC (`is_flagged = True`);
   - records whose `citation_id` is not a PubMed ID (e.g. conference abstracts cited by DOI).
3. **Extracts gene symbols** from each molecular profile (see [Molecular profiles](#molecular-profiles)).
4. **Maps each gene to UniProt** (see [Gene → UniProt mapping](#gene--uniprot-mapping)).
5. **Expands records to one row per gene**, so a profile with three genes produces three annotation lines.
6. **Builds the annotation text** and writes the output files.

---

## Usage

**First time only, on a computer that doesn't have the project yet.** Run this from the folder where you want the project to go (not from inside an existing copy, which would create a second copy nested inside it):

```bash
git clone https://github.com/SibaA2018/civic-uniprot-annotation-pipeline.git
cd civic-uniprot-annotation-pipeline
pip install -r requirements.txt
```

**If you already have the project**, don't clone again. To get the latest changes from GitHub, run this from the project folder:

```bash
git pull
```

For each CIViC release, put the downloaded TSV in its own folder inside the project (e.g. `December2026/`) and pass the script the path to it, from the project folder:

```bash
python CiviC_to_UniProt.py December2026/01-Dec-2026-AcceptedClinicalEvidenceSummaries.tsv 2> December2026/run.log
```

The argument is a path to the input file: a bare filename if the TSV is in the current folder, or a relative or full path if it is somewhere else. `2> December2026/run.log` saves the progress and summary messages (records dropped, lookup results, failed genes) to a log file; leave it off to see them on screen instead.

Output files are written **next to the input file** (here, in `December2026/`), named after it:

| File | Contents |
| --- | --- |
| `<input>_uniprot_annotations.txt` | The annotations (tab-delimited, `\n` line endings, no quoting) |
| `<input>_failed_uniprot_rows.tsv` | Records/genes with no UniProt accession, for review. Written on every run (header only if nothing failed). |

The gene cache (`uniprot_gene_cache.tsv`) is always read from and saved next to the script, wherever the input file is.

---

## Output format

`<input>_uniprot_annotations.txt` has these columns:

| Column | Description |
| --- | --- |
| UniProt_ID | Reviewed human UniProt accession |
| Source | `CIViC` |
| PubMed_ID | PubMed ID of the supporting publication |
| CIViC_ID | CIViC evidence ID |
| Annotation | Annotation text (below) |

Annotation text:

```
[Disease & Variants] Variant: <molecular profile>. Disease: <disease> (<DOID>). Therapy: <therapies>.
<evidence type>: <evidence type description>. Note: fusion protein. Evidence Statement: <statement>
```

- `Disease`, the DOID, and `Therapy` are left out when CIViC has no value (e.g. Functional evidence has no disease).
- The evidence type description is neutral wording ("evidence on whether the variant …"), so it reads correctly for positive, negative and inconclusive findings. The evidence statement gives the actual result.
- `Note: fusion protein.` is added only for genes that are fusion partners in the profile (`EML4::ALK`). Other genes in the same profile, e.g. ABCB1 in `EML4::ALK Fusion AND ABCB1 Overexpression`, do not get it.
- The annotation does not classify findings as positive or negative.

---

## Molecular profiles

Supported formats include:

```
TP53 R175H
EML4::ALK Fusion                 EML4, ALK
EML4::ALK e20::e20               EML4, ALK (exon labels ignored)
v::ALK Fusion                    ALK ("v" / "?" = unknown partner, ignored)
PIK3CA E545K AND FGFR3 S249C     PIK3CA, FGFR3   (also OR, " + ", commas)
BRAF Amplification AND ( BRAF V600E OR BRAF V600K )
VHL Splice Site (c.340+1G>A)     VHL
NOT KIT D816V                    KIT
```

- Genes after `NOT` **are mapped**: evidence about the absence of a variant is still informative for that protein.
- Lowercase `and` is not a separator (CIViC uses it for two variants of the same gene).
- Tokens that are not gene symbols (placeholders, exon labels, HGVS fragments) are ignored.
- `Methylation signature ST-EPN-ZFTA` (supratentorial ependymoma, ZFTA fusion-positive) is mapped to ZFTA only, as a fusion with an unknown partner: the methylation class does not identify the partner (RELA, NCOA1, NCOA2, MAML2 or MN1).
- Profiles without a gene symbol that has a UniProt entry (e.g. TMB, MSI, IGH, microRNAs) go to the failed-rows file.

---

## Gene → UniProt mapping

Each gene symbol is searched among **reviewed human UniProt entries** (`gene_exact:<gene> AND organism_id:9606 AND reviewed:true`). Because that search also matches gene synonyms, the result is chosen by the entry's **primary gene name**:

| Match | Meaning |
| --- | --- |
| `primary` | An entry's primary gene name equals the symbol (used) |
| `synonym` | No primary-name match, but exactly one entry lists the symbol as a synonym (used; logged for checking) |
| `ambiguous` | Several entries list the symbol only as a synonym (not mapped) |
| `not_found` | No reviewed human entry (not mapped) |
| `override` | Hand-curated correction (see below) |

### Cache and UniProt releases

Lookups are saved in `uniprot_gene_cache.tsv` (next to the script), with the UniProt release each was looked up in. At the start of each run the current UniProt release is checked:

- entries from the current release are reused without a lookup;
- entries from an older release are looked up again, and any accession that changed is logged as a warning;
- if UniProt can't be reached, the older cached result is used, and it is retried on the next run.

Delete the cache file to force every gene to be looked up again. The cache is committed to the repository as a record of which accessions were used.

Requests are paced and retried (timeouts, network errors, HTTP 429 rate limiting with `Retry-After`, 5xx errors), so a busy UniProt does not silently drop genes.

### Hand-curated corrections

`GENE_OVERRIDES` in `CiviC_to_UniProt.py` lists genes where the automatic mapping is known to be wrong:

| CIViC gene | Accession | Reason |
| --- | --- | --- |
| GNAS | P63092 | GNAS is the primary name of 4 entries; CIViC variants are in the G(s) alpha subunit |
| TTF1 | P43699 | In CIViC, TTF1 is thyroid transcription factor 1 (NKX2-1), not transcription termination factor 1 |

Each correction is checked against UniProt once per release. If an accession has been merged, made obsolete, or moved out of Swiss-Prot, a warning is logged on every run until the table is updated.

---

## Tests

```bash
python -m unittest discover tests
```

The tests cover gene extraction, annotation text, record filtering, per-gene fusion notes, and the UniProt lookup logic (with UniProt responses mocked, so no network access is needed).

---

## Repository structure

```
civic-uniprot-annotation-pipeline/
├── CiviC_to_UniProt.py       pipeline script
├── uniprot_gene_cache.tsv    gene → accession cache (updated by each run)
├── tests/                    unit tests
├── requirements.txt
└── README.md
```

CIViC input files and generated outputs are ignored by git (see `.gitignore`).

---

## Author

**Atsede Siba**

M.S. in Bioinformatics | Computational Biology | Genomics | Proteomics | Molecular Biology | Biomedical Data Science | AI

Interested in building scalable bioinformatics tools, biomedical knowledge curation pipelines, and AI-assisted scientific data integration.
