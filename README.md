# CIViC → UniProt Annotation Pipeline

A Python pipeline for transforming **CIViC clinical variant evidence** into **standardized UniProt protein annotations**. The pipeline automates gene extraction, UniProt mapping, evidence normalization, and annotation generation, producing structured outputs suitable for protein knowledgebases and downstream bioinformatics workflows.

---

## Overview

Clinical variant knowledgebases such as **CIViC (Clinical Interpretation of Variants in Cancer)** contain valuable evidence describing the relationships between genetic variants, diseases, therapies, and clinical significance. However, these records are not directly compatible with UniProt's protein annotation format.

This project bridges that gap by automatically converting CIViC evidence records into standardized UniProt-compatible annotations while preserving important biological context.

The pipeline:

- Parses complex molecular profiles
- Maps genes to reviewed human UniProt accessions
- Detects fusion proteins
- Preserves disease ontology information (DOID)
- Includes therapy information when available
- Flags potentially negative clinical evidence
- Generates standardized UniProt annotation text
- Exports annotations to Excel for downstream curation

---

## Features

- Gene extraction from complex CIViC molecular profiles
- Automatic mapping to reviewed human UniProt accessions
- Support for fusion proteins
- Disease Ontology (DOID) formatting
- Therapy annotation
- Detection of negative or non-supportive evidence statements
- Standardized UniProt annotation generation
- Automatic reporting of failed UniProt mappings
- Dynamic input/output filenames
- Logging for reproducible processing

---

## Supported Molecular Profile Formats

The parser supports common CIViC molecular profile formats, including:

```
TP53 R175H

EML4::ALK

PIK3CA E545K AND FGFR3 S249C

PIK3CA E545K OR FGFR3 S249C

EGFR + MET

BRAF, KRAS

NOT KIT D816V
```

Duplicate gene symbols are removed while preserving their original order.

---

## Workflow

```
CIViC TSV
     │
     ▼
Load Evidence Records
     │
     ▼
Normalize Molecular Profiles
     │
     ▼
Extract Gene Symbols
     │
     ▼
Map Genes to UniProt
     │
     ▼
Expand Multi-Gene Records
     │
     ▼
Generate UniProt Annotations
     │
     ▼
Export Excel Annotation Table
```

---

## Installation

Clone the repository

```bash
git clone https://github.com/<username>/CiviC-uniprot-annotation-pipeline.git

cd CiviC-uniprot-annotation-pipeline
```

Create a virtual environment

```bash
python -m venv .venv
```

Activate

macOS/Linux

```bash
source .venv/bin/activate
```

Windows

```bash
.venv\Scripts\activate
```

Install dependencies

```bash
pip install -r requirements.txt
```

---

## Usage

Run the pipeline on any CIViC Accepted Clinical Evidence TSV file.

```bash
python CiviC_to_UniProt.py 01-Jul-2026-AcceptedClinicalEvidenceSummaries.tsv
```

Example outputs

```
01-Jul-2026-AcceptedClinicalEvidenceSummaries_uniprot_annotations.xlsx

01-Jul-2026-AcceptedClinicalEvidenceSummaries_failed_uniprot_rows.tsv
```

---

## Output

The final annotation table contains:

| Column     | Description                      |
| ---------- | -------------------------------- |
| Gene       | Gene symbol                      |
| UniProt_ID | Reviewed human UniProt accession |
| Source     | CIViC                            |
| PubMed_ID  | Supporting publication           |
| CIViC_ID   | CIViC evidence identifier        |
| Annotation | Standardized UniProt annotation  |

---

## Technologies

- Python
- pandas
- requests
- pathlib
- logging
- Regular Expressions (re)
- UniProt REST API
- CIViC Knowledgebase

---

## Future Improvements

- Support additional CIViC molecular profile types

---

## Repository Structure

```
CiviC-uniprot-annotation-pipeline/

├── CiviC_to_UniProt.py
├── README.md
├── requirements.txt
├── LICENSE
├── .gitignore
│
├── docs/
│
├── examples/
│
└── data/
```

---

## Author

**Atsede Siba**

M.S. in Bioinformatics | Computational Biology | Genomics | Proteomics | Molecular Biology | Biomedical Data Science | AI

Interested in building scalable bioinformatics tools, biomedical knowledge curation pipelines, and AI-assisted scientific data integration.
