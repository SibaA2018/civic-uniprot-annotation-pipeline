
import pandas as pd
from pathlib import Path
import re
import urllib.parse
import requests
import sys
import logging

import sys

print("DEBUG sys.argv:", sys.argv)
print("DEBUG count:", len(sys.argv))


if len(sys.argv) != 2:
    print("Usage: python CiviC_to_UniProt.py <input_file.tsv>")
    sys.exit(1)

input_file = sys.argv[1]
input_stem = Path(input_file).stem

df = pd.read_csv(
    input_file,
    sep="\t",
)


logging.info("Loaded %d CIViC records.", len(df))

# add gene-t-uniprot
from functools import lru_cache

from functools import lru_cache

# Cache queries to prevent duplicate API requests for identical genes
@lru_cache(maxsize=None)
def add_gene_to_uniprot(gene):
    # Ignore invalid symbols, punctuation, and reserved boolean keywords
    invalid_genes = {"NOT", "AND", "OR", "?", "-", "N/A", "NONE", "NULL"}
    
    # Return None if gene is empty, in invalid_genes, contains '>', starts with a digit,
    # or contains special Lucene search characters like colons or parentheses
    if (
        not gene 
        or gene.upper() in invalid_genes 
        or ">" in gene 
        or re.match(r"^\d", gene)
        or re.search(r"[:\(\)\[\]\*\?]", gene)
    ):
        return None

    query = f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true"
    encoded_query = urllib.parse.quote(query)
    url = f"https://rest.uniprot.org/uniprotkb/search?query={encoded_query}&fields=accession&format=json"
    
    try:
        # Timeout after 5 seconds if UniProt doesn't respond
        r = requests.get(url, timeout=5)
        if r.status_code == 200:
            results = r.json().get("results", [])
            if results: 
                accession = results[0]["primaryAccession"]
                print(f"{gene} mapped -> {accession}")
                return accession
            else:
                print(f"{gene}: No UniProt record found")
        else:
            print(f"API Error for {gene}: HTTP {r.status_code}")

    except requests.exceptions.Timeout:
        # Explicit print statement for timeouts
        print(f"⚠️ TIMEOUT ERROR: API call timed out after 5s for gene '{gene}'")
        logging.warning("API call timed out for gene: %s", gene)

    except requests.exceptions.RequestException as e:
        # Catch-all for other network errors (connection failed, DNS errors, etc.)
        print(f"⚠️ NETWORK ERROR for gene '{gene}': {e}")
        logging.warning("Failed request for %s: %s", gene, e)
        
    return None

# Compile a regular expression that identifies common words and phrases
# indicating negative, absent, or non-supportive findings in CIViC evidence statements (e.g., "no evidence", "not associated", "did not respond").
# The resulting pattern is used to flag evidence that may describe negative experimental or clinical outcomes for downstream review.
NEGATIVE_PATTERN = re.compile(
    r"\b("
    r"not|"
    r"no|"
    r"lack|"
    r"lacks|"
    r"absent|"
    r"without|"
    r"did not|"
    r"does not|"
    r"was not|"
    r"were not|"
    r"is not|"
    r"failed|"
    r"fails|"
    r"failure|"
    r"unable|"
    r"insensitive|"
    r"resistant|"
    r"no evidence|"
    r"not associated|"
    r"no association|"
    r"not observed|"
    r"did not improve|"
    r"did not respond"
    r")\b",
    flags=re.IGNORECASE,
)

# Flag evidence statements containing potential negative findings.
# Missing values are replaced with empty strings before searching to avoid errors during pattern matching.

df["flag_potential_negative_statement"] = (
    df["evidence_statement"]
    .fillna("")
    .str.contains(NEGATIVE_PATTERN)
)

# Define concise descriptions for each CIViC evidence type.These definitions are used when constructing the final
# UniProt annotation to provide human-readable context about the biological or clinical significance of the variant.

EVIDENCE_TYPE_DEF = {
    "Predictive": "variant correlates with drug response or resistance",
    "Diagnostic": "variant is associated with disease subtype or diagnosis",
    "Prognostic": "variant correlates with clinical outcome independent of therapy",
    "Predisposing": "germline variant confers inherited disease risk",
    "Oncogenic": "variant contributes to cancer development or progression",
    "Functional": "variant alters molecular/biochemical function",
}

# Standardize Disease Ontology (DOID) identifiers by converting numeric values (e.g., 1234 or 1234.0) to the UniProt-compatible
# format "DOID:1234". Invalid or missing values are replaced with an empty string.
def format_doid(x):
    try:
        id_int = int(float(x))
        return f"DOID:{id_int}"
    except (ValueError, TypeError):
        return ""

df["doid"] = df["doid"].apply(format_doid)

# Flag evidence statements that explicitly state a variant does not support a clinical association. This flag is
# preserved separately from the broader negative-statement flag because it represents a specific CIViC evidence phrase.

df["flag_does_not_support"] = (
    df["evidence_statement"]
    .str.contains("does not support", case=False)
)

# Prepare the curated therapy information provided by the CIViC TSV.
# Missing values are replaced with empty strings, all entries are converted to strings, and leading/trailing whitespace is removed
# to ensure consistent formatting in the final UniProt annotations.

df["therapies"] = (
    df["therapies"]
    .fillna("")
    .astype(str)
    .str.strip()
)


# Extract gene symbols from supported CIViC molecular profile formats.

def extract_genes(profile):
    """ Extract all gene symbols from a CiVIC molecular profile.
     supported formats:
      - TP53 R175H
      - EML4::ALK
      - PIK3CA E545K AND FGFR3 S249C
      - PIK3CA E545K OR FGFR3 S249C
      - EGFR + MET
      - BRAF, KRAS
      - NOT KIT D816V
      
    Returns:
        list[str]: Unique gene symbols in their original order.
    """
    if pd.isna(profile):
        return[]

    profile = str(profile).strip()

    # Remove a leading "NOT " qualifier while preserving legitimate gene symbols such as "NOTCH1".
    
    if profile.startswith("NOT "): 
       profile = profile[4:]
       
  
    # Split the molecular profile using common gene separators (AND, OR, fusion "::", "+", and comma).
    
    parts= re.split(

        r"\s+AND\s+|\s+OR\s+|::|\+|,",
        profile, 
        flags= re.IGNORECASE
        )
    
    genes =[]
    
    for part in parts:
        part = part.strip()

        if part=="":
            continue

         # The first token of each segment is assumed to be  the gene symbol.
        gene = part.split()[0]
        genes.append(gene)

    # Remove duplicate gene symbols while preserving their original order.
    genes = list(dict.fromkeys(genes))
    return genes 

# Create a copy of the original molecular profile column.This preserves the original CIViC data while allowing profile normalization for gene mapping.

df["molecular_profile_for_mapping"] = df["molecular_profile"]


# Normalize known molecular profile formats that require special handling before gene extraction.

df["molecular_profile_for_mapping"] = (
    df["molecular_profile_for_mapping"]
    .replace({
        "NOT KIT D816V": "KIT",
        "Methylation signature ST-EPN-ZFTA": "ZFTA::RELA"
    })
)

# Identify molecular profiles representing gene fusions.This flag is later used to generate fusion-specific UniProt annotations.
df["is_fusion"] = (
    df["molecular_profile_for_mapping"]
    .str.contains("::")
)

# Extract gene symbols from each normalized molecular profile.
df["mapped_genes"]= df["molecular_profile_for_mapping"].apply(extract_genes)



# Map each extracted gene symbol to its reviewed human UniProt accession using the UniProt REST API.
df["uniprot_ids"] = df["mapped_genes"].apply(
    lambda genes: [add_gene_to_uniprot(g) for g in genes])


# Build a standardized UniProt annotation from a CIViC evidence record.The annotation summarizes the disease, variant, therapy, evidence type,
# and evidence statement. Additional notes are included for fusion proteins and evidence describing negative or non-supportive findings.
def build_annotation(row):
    disease = row["disease"]
    doid = row["doid"]
    ev_type = row["evidence_type"]
    statement = row["evidence_statement"]
    variant = row["molecular_profile"] # Use the original molecular profile to preserve the exact CIViC variant description in the annotation.

    definition = EVIDENCE_TYPE_DEF.get(ev_type, "CIViC evidence")

    # Add a note when the evidence statement suggests a negative or non-supportive finding.
    neg_flag = (
        "Note: negative results / no association found. "
        if row.get("flag_potential_negative_statement")
        else ""
    )

    # Append the Disease Ontology identifier when available.
    doid_part = f" ({doid})" if doid else ""

    # Include therapy information only when provided.
    therapy = str(row.get("therapies", "")).strip()
    therapy_part = f"Therapy: {therapy}. " if therapy else ""

    # Generate a specialized annotation for gene fusions.
    if row.get("is_fusion"):

        return (
            f"[Disease & Variants] Variant: {variant}. "
            f"Disease: {disease}{doid_part}. "
            f"{therapy_part}"
            f"{ev_type}: {definition}. "
            f"Note: fusion protein {variant}. "
            f"{neg_flag}"
            f"Evidence Statement: {statement}"
        )

    # Generate the standard annotation for non-fusion variants.
    return (
        f"[Disease & Variants] Variant: {variant}. "
        f"Disease: {disease}{doid_part}. "
        f"{therapy_part}"
        f"{ev_type}: {definition}. "
        f"{neg_flag}"
        f"Evidence Statement: {statement}"
    )

# Preserve the original CIViC evidence identifier from the evidence_id column for traceability and cross-referencing.
df["civic_evidence_id"] = df["evidence_id"]

expanded_gene_rows = []

for _, row in df.iterrows():
    genes = row["mapped_genes"]
    uniprots = row["uniprot_ids"]

    # Check if the row had no genes or if ANY gene failed to map to UniProt (i.e., contains None)
    any_failed = (len(genes) == 0) or (None in uniprots)

    if any_failed:
        # If any part failed to map, append every gene-uniprot pair so failed entries are tracked
        if genes:
            for gene, uniprot in zip(genes, uniprots):
                new_row = row.copy()
                new_row["gene_symbol"] = gene
                new_row["uniprot_id"] = uniprot
                expanded_gene_rows.append(new_row)
        else:
            # Handle empty mapped_genes list
            new_row = row.copy()
            new_row["gene_symbol"] = None
            new_row["uniprot_id"] = None
            expanded_gene_rows.append(new_row)

    else:
        # All genes mapped successfully
        if len(genes) > 1:
            for gene, uniprot in zip(genes, uniprots):
                new_row = row.copy()
                new_row["gene_symbol"] = gene
                new_row["uniprot_id"] = uniprot
                expanded_gene_rows.append(new_row)
        else:
            new_row = row.copy()
            new_row["gene_symbol"] = genes[0]
            new_row["uniprot_id"] = uniprots[0]
            expanded_gene_rows.append(new_row)
        
# Create the expanded annotation table with one row per mapped gene–UniProt pair.
df_expanded= pd.DataFrame(expanded_gene_rows)
 
# Flag records with successfully mapped UniProt accessions.   
df_expanded["uniprot_found"] = (
    df_expanded["uniprot_id"].notna()
)

# Extract the variant description by removing the mapped gene symbol from the original molecular profile.

df_expanded["variant_name"] = df_expanded.apply(
    lambda row: str(row["molecular_profile"])
    .replace(str(row["gene_symbol"]), "")
    .strip(),
    axis=1
)

# Save records with missing UniProt accessions for manual review rather than applying hard-coded corrections.
failed_uniprot = df_expanded[df_expanded["uniprot_id"].isna()].copy()




if not failed_uniprot.empty:
    failed_filename = f"{input_stem}_failed_uniprot_rows.tsv"
    failed_uniprot.to_csv(
        failed_filename,
        sep="\t",
        index=False
    )

    logging.info("Failed UniProt mappings written to %s", failed_filename)

# Retain only records with successfully mapped UniProt accessions for annotation generation.
df_expanded = df_expanded[df_expanded["uniprot_id"].notna()].copy()


logging.info(
    "Rows after molecular profile expansion: %d",
    len(df_expanded)
)

logging.info(
    "Failed UniProt mappings: %d",
    len(failed_uniprot)
)


# Generate standardized UniProt annotations for each successfully mapped CIViC evidence record.
df_expanded["uniprot_annotation"] = df_expanded.apply(
    build_annotation,
    axis=1
)

# Create the final UniProt annotation table for export (excluding "Gene")
uniprot_table = pd.DataFrame({
    "UniProt_ID": df_expanded["uniprot_id"],
    "Source": "CIViC",
    "PubMed_ID": df_expanded["citation_id"],
    "CIViC_ID": df_expanded["civic_evidence_id"],
    "Annotation": df_expanded["uniprot_annotation"]
})

# Define output filename for a tab-delimited text file (.txt)
final_filename = f"{input_stem}_uniprot_annotations.txt"

# Save as a tab-separated text file with Unix newline line endings (\n)
uniprot_table.to_csv(
    final_filename,
    sep="\t",
    index=False,
    lineterminator="\n"
)

logging.info(
    "Unique mapped genes: %d",
    df["mapped_genes"].explode().nunique()
)

logging.info(
    "Failed mappings by gene:\n%s",
    failed_uniprot["gene_symbol"].value_counts()
)

logging.info("Output written to %s", final_filename)
