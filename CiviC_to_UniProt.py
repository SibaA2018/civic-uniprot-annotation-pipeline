"""Convert a CIViC evidence TSV export into UniProt annotation lines.

Usage:
    python CiviC_to_UniProt.py <input_file.tsv>

Writes <input>_uniprot_annotations.txt and <input>_failed_uniprot_rows.tsv next to the input.
"""

import csv
import logging
import re
import sys
import time
import urllib.parse
from pathlib import Path

import pandas as pd
import requests

# ---------------------------------------------------------------------------
# Gene symbol -> UniProt accession mapping
# ---------------------------------------------------------------------------
# Results are saved in a cache file next to this script so reruns are fast and give the
# same answers. Each entry records the UniProt release it was looked up in. At the start of
# each run the current UniProt release is checked, and entries from an older release are
# looked up again, so the cache is never more than one release behind UniProt.
# Deleting the file forces every gene to be looked up again.
CACHE_FILE = Path(__file__).resolve().with_name("uniprot_gene_cache.tsv")
CACHE_COLUMNS = ["gene", "accession", "match", "uniprot_gene", "uniprot_release", "looked_up"]
UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_ENTRY_URL = "https://rest.uniprot.org/uniprotkb/{accession}"

# Hand-curated corrections, used instead of the UniProt lookup for these CIViC gene symbols.
# Add an entry only when the automatic mapping is known to be wrong, with the reason.
# Each correction is checked against UniProt once per release (see check_gene_overrides).
GENE_OVERRIDES = {
    # GNAS is the primary gene name of 4 UniProt entries with equal annotation scores; the
    # search returns P84996 (Protein ALEX) first. CIViC's GNAS variants (e.g. R201H, Q227)
    # are in the G(s) alpha subunit.
    "GNAS": "P63092",
    # In CIViC "TTF1" refers to thyroid transcription factor 1 (TTF-1), the protein encoded by
    # NKX2-1 (e.g. "TTF1 AMPLIFICATION" in lung adenocarcinoma). The UniProt entry whose primary
    # gene name is TTF1 is the unrelated transcription termination factor 1 (Q15361).
    "TTF1": "P43699",
}
REQUEST_PAUSE_SECONDS = 0.2

# Lookup state for the current run, set up by init_gene_cache().
gene_cache = {}          # gene -> cache entry from the current UniProt release
stale_gene_cache = {}    # gene -> entry from an older release, kept as a fallback
uniprot_release = None   # current UniProt release, or None if it could not be checked


def load_gene_cache():
    if not CACHE_FILE.exists():
        return {}
    cached = pd.read_csv(CACHE_FILE, sep="\t", dtype=str, keep_default_na=False)
    cached = cached.reindex(columns=CACHE_COLUMNS, fill_value="")
    return {row["gene"]: row for row in cached.to_dict("records")}


def current_uniprot_release():
    """Return UniProt's current release (e.g. "2026_04"), or None if it can't be reached."""
    for attempt in range(1, 4):
        try:
            r = requests.get(
                UNIPROT_SEARCH_URL,
                params={"query": "gene_exact:TP53 AND organism_id:9606", "fields": "accession",
                        "format": "json", "size": 1},
                timeout=10,
            )
            release = r.headers.get("X-UniProt-Release")
            if r.status_code == 200 and release:
                return release
        except requests.exceptions.RequestException:
            pass
        time.sleep(2 ** attempt)
    return None


def init_gene_cache():
    """Load the cache file and set aside entries from an older UniProt release."""
    global gene_cache, stale_gene_cache, uniprot_release
    gene_cache = load_gene_cache()
    stale_gene_cache = {}
    logging.info("Loaded %d cached gene lookups from %s", len(gene_cache), CACHE_FILE)

    # Entries from an older UniProt release are set aside to be looked up again. They are kept
    # as a fallback in case UniProt can't be reached during this run.
    uniprot_release = current_uniprot_release()
    if uniprot_release is None:
        logging.warning("Could not get the current UniProt release; using cached lookups as they are.")
        return
    logging.info("Current UniProt release: %s", uniprot_release)
    stale_gene_cache = {g: e for g, e in gene_cache.items() if e["uniprot_release"] != uniprot_release}
    for g in stale_gene_cache:
        del gene_cache[g]
    if stale_gene_cache:
        logging.info("%d cached genes are from an older UniProt release and will be looked up again.",
                     len(stale_gene_cache))


def save_gene_cache():
    # Keep stale entries that this run didn't need; they are refreshed when next used.
    entries = {**stale_gene_cache, **gene_cache}
    pd.DataFrame(list(entries.values()), columns=CACHE_COLUMNS).sort_values("gene").to_csv(
        CACHE_FILE, sep="\t", index=False, lineterminator="\n"
    )
    logging.info("Gene cache saved to %s", CACHE_FILE)


class UniProtLookupError(Exception):
    """UniProt could not be reached after several attempts (result is not cached)."""


def _primary_gene_names(entry):
    return [g.get("geneName", {}).get("value") for g in entry.get("genes", [])]


def _get_with_retries(url, label, params=None):
    """GET a UniProt URL, retrying timeouts, network errors, rate limiting (429) and temporary
    server errors (5xx), so a slow or busy UniProt does not silently drop a gene's annotations.
    Waits grow 2, 4, 8, 16, 32 s, or longer if UniProt asks for it (Retry-After header).

    Returns the response for any other status (200, 404, 400, ...). Raises
    UniProtLookupError if UniProt cannot be reached.
    """
    max_attempts = 6
    for attempt in range(1, max_attempts + 1):
        retry_after = 0
        try:
            # A short pause between requests keeps a full refresh under UniProt's rate limit.
            time.sleep(REQUEST_PAUSE_SECONDS)
            r = requests.get(url, params=params, timeout=10)
            if r.status_code != 429 and r.status_code < 500:
                return r
            problem = f"HTTP {r.status_code}"
            try:
                retry_after = int(r.headers.get("Retry-After", 0))
            except ValueError:
                retry_after = 0
        except requests.exceptions.Timeout:
            problem = "timed out after 10s"
        except requests.exceptions.RequestException as e:
            # Other network errors (connection failed, DNS errors, etc.)
            problem = f"network error: {e}"

        if attempt < max_attempts:
            wait = max(2 ** attempt, retry_after)
            logging.warning("%s: %s; retrying in %ds (attempt %d/%d)",
                            label, problem, wait, attempt, max_attempts)
            time.sleep(wait)

    raise UniProtLookupError(f"{problem} after {max_attempts} attempts")


def query_uniprot(gene):
    """Search reviewed human UniProt entries for a gene symbol.

    The gene_exact search matches primary gene names and synonyms, so the result is chosen by
    the entry's primary gene name (gene_primary):
      - "primary":   an entry whose primary gene name equals the symbol (preferred)
      - "synonym":   no primary-name match, but exactly one entry lists the symbol as a synonym
                     (e.g. an outdated symbol such as MLL -> KMT2A)
      - "ambiguous": several entries list the symbol only as a synonym; none is chosen
      - "not_found": no reviewed human entry

    Returns (accession or "", match, uniprot_gene, uniprot_release). Raises
    UniProtLookupError if UniProt cannot be reached.
    """
    query = f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true"
    url = (
        f"{UNIPROT_SEARCH_URL}?query="
        f"{urllib.parse.quote(query)}&fields=accession,gene_primary&format=json"
    )
    r = _get_with_retries(url, gene)
    if r.status_code != 200:
        # Client errors (e.g. 400 bad query) will not succeed on retry.
        logging.warning("UniProt API error for %s: HTTP %d", gene, r.status_code)
        return "", f"http_{r.status_code}", "", ""

    release = r.headers.get("X-UniProt-Release", uniprot_release or "")
    results = r.json().get("results", [])
    primary = [e for e in results if gene in _primary_gene_names(e)]
    if primary:
        if len(primary) > 1:
            logging.warning("%s is the primary gene name of %d entries; using %s",
                            gene, len(primary), primary[0]["primaryAccession"])
        return primary[0]["primaryAccession"], "primary", gene, release
    if len(results) == 1:
        names = _primary_gene_names(results[0])
        return results[0]["primaryAccession"], "synonym", names[0] if names else "", release
    if results:
        candidates = ", ".join(
            f"{e['primaryAccession']} ({'/'.join(filter(None, _primary_gene_names(e)))})"
            for e in results
        )
        logging.warning("%s is only a synonym, in several entries: %s", gene, candidates)
        return "", "ambiguous", "", release
    return "", "not_found", "", release


def check_gene_overrides():
    """Confirm each hand-curated correction is still a current reviewed UniProt entry.

    Runs once per UniProt release: a confirmed correction is saved in the cache (match
    "override") with the release it was checked in. If an accession has been merged, made
    obsolete or moved out of Swiss-Prot, a warning is logged on every run until GENE_OVERRIDES
    is updated. The correction is still used, so the output does not change silently.
    """
    if uniprot_release is None:
        return
    for gene, accession in GENE_OVERRIDES.items():
        entry = gene_cache.get(gene)
        if entry and entry["match"] == "override" and entry["accession"] == accession:
            continue  # already confirmed in this release
        try:
            r = _get_with_retries(UNIPROT_ENTRY_URL.format(accession=accession), gene,
                                  params={"fields": "accession,gene_primary", "format": "json"})
        except UniProtLookupError as e:
            logging.warning("Could not check correction %s -> %s: %s", gene, accession, e)
            continue
        data = r.json() if r.status_code == 200 else {}
        if (data.get("primaryAccession") != accession
                or "Swiss-Prot" not in data.get("entryType", "")):
            problem = (f"HTTP {r.status_code}" if r.status_code != 200 else
                       f"entry is now {data.get('primaryAccession')} ({data.get('entryType')})")
            logging.warning("Correction %s -> %s needs review in UniProt release %s: %s. "
                            "Update GENE_OVERRIDES.", gene, accession, uniprot_release, problem)
            continue
        names = _primary_gene_names(data)
        uniprot_gene = names[0] if names else ""
        stale_gene_cache.pop(gene, None)
        gene_cache[gene] = {
            "gene": gene, "accession": accession, "match": "override",
            "uniprot_gene": uniprot_gene, "uniprot_release": uniprot_release,
            "looked_up": time.strftime("%Y-%m-%d"),
        }
        logging.info("Correction %s -> %s (%s) confirmed in UniProt release %s",
                     gene, accession, uniprot_gene, uniprot_release)


def add_gene_to_uniprot(gene):
    """Return the UniProt accession for a gene symbol, or None. Uses the cache file first."""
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

    if gene in GENE_OVERRIDES:
        return GENE_OVERRIDES[gene]

    if gene not in gene_cache:
        try:
            accession, match, uniprot_gene, release = query_uniprot(gene)
        except UniProtLookupError as e:
            if gene in stale_gene_cache:
                # Fall back to the result from the previous release; it stays marked with
                # that release, so it is looked up again on the next run.
                logging.warning("UniProt lookup failed for gene %s (%s); using cached result from "
                                "release %s", gene, e, stale_gene_cache[gene]["uniprot_release"])
                gene_cache[gene] = stale_gene_cache[gene]
                return gene_cache[gene]["accession"] or None
            # Not cached, so the gene is retried on the next run.
            logging.warning("Gave up on UniProt lookup for gene %s: %s", gene, e)
            return None
        old = stale_gene_cache.get(gene)
        if old and old["accession"] != accession:
            logging.warning("UniProt mapping for %s changed in release %s: %s -> %s",
                            gene, release, old["accession"] or "(none)", accession or "(none)")
        gene_cache[gene] = {
            "gene": gene, "accession": accession, "match": match, "uniprot_gene": uniprot_gene,
            "uniprot_release": release, "looked_up": time.strftime("%Y-%m-%d"),
        }
        if accession:
            note = "" if match == "primary" else f" (synonym of {uniprot_gene})"
            logging.info("%s mapped -> %s%s", gene, accession, note)
        else:
            logging.info("%s: no UniProt accession (%s)", gene, match)

    return gene_cache[gene]["accession"] or None


# ---------------------------------------------------------------------------
# Record filtering and annotation text
# ---------------------------------------------------------------------------

# Define concise descriptions for each CIViC evidence type. These definitions are used when constructing the final
# UniProt annotation to explain what the evidence type means. They are deliberately neutral ("evidence on whether...")
# so they read correctly for positive, negative and inconclusive findings; the evidence statement gives the result.
# Wording follows CIViC's evidence type definitions: https://civic.readthedocs.io/en/latest/model/evidence/type.html

EVIDENCE_TYPE_DEF = {
    "Predictive": "evidence on whether the variant affects response to a therapy (sensitivity, resistance, or adverse response)",
    "Diagnostic": "evidence on whether the variant supports or rules out a diagnosis or disease subtype",
    "Prognostic": "evidence on whether the variant is associated with disease outcome, such as survival or progression",
    "Predisposing": "evidence on whether an inherited (germline) variant affects the risk of developing disease",
    "Oncogenic": "evidence on whether an acquired (somatic) variant contributes to cancer development",
    "Functional": "evidence on whether the variant changes the function of the protein",
}

# Molecular profiles that need rewriting before gene extraction.
PROFILE_REPLACEMENTS = {
    # ST-EPN-ZFTA is the DNA-methylation class "supratentorial ependymoma, ZFTA fusion-positive".
    # The class is defined by a ZFTA fusion, but the partner varies (RELA, NCOA1, NCOA2, MAML2,
    # MN1), so only ZFTA is mapped. "?" marks the unknown partner, like "v" in "v::ALK", so ZFTA
    # still gets the fusion-protein note.
    "Methylation signature ST-EPN-ZFTA": "ZFTA::?",
}


def filter_records(df):
    """Drop CIViC-flagged records and records not cited by a PubMed ID."""
    # Drop records that CIViC has flagged as possibly problematic (is_flagged = True).
    flagged = df["is_flagged"].astype(str).str.strip().str.lower().eq("true")
    logging.info("Dropped %d records flagged in CIViC (is_flagged = True).", flagged.sum())
    df = df[~flagged].copy()

    # Keep only records cited by a PubMed ID. Conference abstracts (ASCO, ASH) have a DOI in
    # citation_id instead, which does not belong in the PubMed_ID output column.
    has_pmid = df["citation_id"].astype(str).str.strip().str.fullmatch(r"\d+")
    logging.info(
        "Dropped %d records whose citation is not a PubMed ID (e.g. a DOI): evidence IDs %s",
        (~has_pmid).sum(),
        df.loc[~has_pmid, "evidence_id"].tolist(),
    )
    return df[has_pmid].copy()


# Standardize Disease Ontology (DOID) identifiers by converting numeric values (e.g., 1234 or 1234.0) to the UniProt-compatible
# format "DOID:1234". Invalid or missing values are replaced with an empty string.
def format_doid(x):
    try:
        id_int = int(float(x))
        return f"DOID:{id_int}"
    except (ValueError, TypeError):
        return ""


# Extract gene symbols from supported CIViC molecular profile formats.

# A gene symbol starts with an uppercase letter (e.g. TP53, MIR218-1, C11orf95).
# This rejects CIViC placeholders and variant fragments that are not genes, such as
# "v" (unknown fusion partner), "?", exon labels ("e20") and HGVS pieces ("1G>A)").
GENE_SYMBOL_PATTERN = re.compile(r"[A-Z][A-Za-z0-9-]*")

# Parenthesized text without spaces is variant notation, e.g. "(c.340+1G>A)" or "inv(3)".
# Grouping brackets with spaces, e.g. "( ABL1 F317L OR ABL1 F317V )", are kept for splitting.
VARIANT_PARENS_PATTERN = re.compile(r"\([^\s()]*\)")


def extract_genes(profile, fusion_only=False):
    """ Extract all gene symbols from a CiVIC molecular profile.
    With fusion_only=True, return only the genes that are fusion partners ("EML4::ALK"),
    so "EML4::ALK Fusion AND ABCB1 Overexpression" gives EML4 and ALK but not ABCB1.
     supported formats:
      - TP53 R175H
      - EML4::ALK  /  EML4::ALK e20::e20  (exon labels after the fusion are ignored)
      - v::ALK Fusion  (unknown partner "v" or "?" is ignored)
      - PIK3CA E545K AND FGFR3 S249C
      - PIK3CA E545K OR FGFR3 S249C
      - BRAF Amplification AND ( BRAF V600E OR BRAF V600K )
      - EGFR + MET
      - BRAF, KRAS
      - NOT KIT D816V
      - MET Amplification AND NOT KRAS Mutation  (genes after NOT are mapped too)

    Returns:
        list[str]: Unique gene symbols in their original order.
    """
    if pd.isna(profile):
        return []

    profile = str(profile).strip()

    # Drop variant notation in parentheses so "+" and other symbols inside it are not split on.
    profile = VARIANT_PARENS_PATTERN.sub(" ", profile)

    # Split into components on uppercase AND / OR (CIViC's boolean operators), a spaced "+",
    # and commas. Lowercase "and" is not a separator: in CIViC it joins two variants of the
    # same gene, e.g. "VHL P81S (c.241C>T) and L188V (c.562C>G)".
    parts = re.split(r"\s+AND\s+|\s+OR\s+|\s+\+\s+|,", profile)

    genes = []

    for part in parts:
        # Remove grouping brackets around this component.
        part = part.strip().strip("()").strip()

        # Genes preceded by NOT are still mapped: evidence about a variant's absence is
        # informative for that protein. Removing "NOT " (with the space) keeps symbols
        # such as NOTCH1 intact.
        if part.startswith("NOT "):
            part = part[4:].strip()

        if part == "":
            continue

        # The first token of each component holds the gene, or both fusion partners
        # ("EML4::ALK"). Later tokens are variant details such as exon labels ("e20::e20").
        first_token = part.split()[0]
        if fusion_only and "::" not in first_token:
            continue
        for candidate in first_token.split("::"):
            if GENE_SYMBOL_PATTERN.fullmatch(candidate):
                genes.append(candidate)

    # Remove duplicate gene symbols while preserving their original order.
    genes = list(dict.fromkeys(genes))
    return genes


# Build a standardized UniProt annotation from a CIViC evidence record.The annotation summarizes the disease, variant, therapy, evidence type,
# and evidence statement. A note is added for fusion proteins.
def build_annotation(row):
    disease = row["disease"]
    doid = row["doid"]
    ev_type = row["evidence_type"]
    statement = row["evidence_statement"]
    variant = row["molecular_profile"] # Use the original molecular profile to preserve the exact CIViC variant description in the annotation.

    definition = EVIDENCE_TYPE_DEF.get(ev_type, "CIViC evidence")

    # Include the disease only when provided (Functional evidence has no disease), and
    # append the Disease Ontology identifier when available.
    disease = "" if pd.isna(disease) else str(disease).strip()
    doid_part = f" ({doid})" if doid else ""
    disease_part = f"Disease: {disease}{doid_part}. " if disease else ""

    # Include therapy information only when provided.
    therapy = str(row.get("therapies", "")).strip()
    therapy_part = f"Therapy: {therapy}. " if therapy else ""

    # The fusion note is only added for genes that are fusion partners in this profile.
    fusion_part = "Note: fusion protein. " if row.get("is_fusion") else ""

    return (
        f"[Disease & Variants] Variant: {variant}. "
        f"{disease_part}"
        f"{therapy_part}"
        f"{ev_type}: {definition}. "
        f"{fusion_part}"
        f"Evidence Statement: {statement}"
    )


def prepare_records(df):
    """Clean DOIDs and therapies, and extract each record's genes and fusion partners."""
    df = df.copy()
    df["doid"] = df["doid"].apply(format_doid)

    # Missing therapies become empty strings so they are left out of the annotation.
    df["therapies"] = df["therapies"].fillna("").astype(str).str.strip()

    # The original molecular_profile is kept for the annotation text; this copy is
    # normalized for gene extraction.
    df["molecular_profile_for_mapping"] = df["molecular_profile"].replace(PROFILE_REPLACEMENTS)

    # Genes that are fusion partners in each profile. After expansion to one row per gene,
    # only these genes get the "Note: fusion protein." (not other genes in the same profile).
    df["fusion_genes"] = df["molecular_profile_for_mapping"].apply(
        lambda p: extract_genes(p, fusion_only=True))
    df["mapped_genes"] = df["molecular_profile_for_mapping"].apply(extract_genes)

    # Preserve the original CIViC evidence identifier for traceability.
    df["civic_evidence_id"] = df["evidence_id"]
    return df


def expand_by_gene(df):
    """Return one row per (record, gene), with gene_symbol, uniprot_id and is_fusion set.

    A record with no genes keeps one row with no gene or accession, so it appears in the
    failed-mapping file.
    """
    expanded_gene_rows = []
    for _, row in df.iterrows():
        pairs = list(zip(row["mapped_genes"], row["uniprot_ids"])) or [(None, None)]
        for gene, uniprot in pairs:
            new_row = row.copy()
            new_row["gene_symbol"] = gene
            new_row["uniprot_id"] = uniprot
            new_row["is_fusion"] = gene in row["fusion_genes"]
            expanded_gene_rows.append(new_row)
    return pd.DataFrame(expanded_gene_rows)


def log_mapping_summary(df):
    used_genes = set(df["mapped_genes"].explode().dropna())
    match_counts = pd.Series(
        [gene_cache[g]["match"] for g in used_genes if g in gene_cache]
    ).value_counts()
    logging.info("Gene lookup results (primary / synonym / ambiguous / not_found / override):\n%s",
                 match_counts.to_string())
    synonym_genes = sorted(g for g in used_genes if gene_cache.get(g, {}).get("match") == "synonym")
    if synonym_genes:
        logging.info("Mapped via synonym (check these): %s",
                     ", ".join(f"{g}->{gene_cache[g]['uniprot_gene']}" for g in synonym_genes))
    overridden = sorted(used_genes & GENE_OVERRIDES.keys())
    if overridden:
        logging.info("Hand-curated corrections used: %s",
                     ", ".join(f"{g}->{GENE_OVERRIDES[g]}" for g in overridden))


def write_annotations(df_mapped, filename):
    uniprot_table = pd.DataFrame({
        "UniProt_ID": df_mapped["uniprot_id"],
        "Source": "CIViC",
        "PubMed_ID": df_mapped["citation_id"],
        "CIViC_ID": df_mapped["civic_evidence_id"],
        "Annotation": df_mapped["uniprot_annotation"],
    })

    # Tabs or line breaks inside a field would break the tab-delimited format, so replace any
    # with a space. This makes it safe to write without CSV quoting (below).
    uniprot_table = uniprot_table.replace(r"[\t\r\n]+", " ", regex=True)

    # Save as a tab-separated text file with Unix newline line endings (\n). QUOTE_NONE writes
    # quotation marks inside evidence statements as-is, instead of wrapping the field in quotes
    # and doubling the inner quotes ("...""ATG""...").
    uniprot_table.to_csv(
        filename,
        sep="\t",
        index=False,
        lineterminator="\n",
        quoting=csv.QUOTE_NONE,
    )


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------

def main(argv):
    # Show INFO-level messages (progress and summary counts) on the console.
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")

    if len(argv) != 2:
        print("Usage: python CiviC_to_UniProt.py <input_file.tsv>", file=sys.stderr)
        return 1

    input_file = argv[1]
    # Output files are written next to the input file, named after it.
    output_prefix = Path(input_file).with_suffix("")

    df = pd.read_csv(input_file, sep="\t")
    logging.info("Loaded %d CIViC records.", len(df))
    df = filter_records(df)
    logging.info("%d CIViC records remain for annotation.", len(df))

    df = prepare_records(df)

    # Map each extracted gene symbol to its reviewed human UniProt accession.
    init_gene_cache()
    check_gene_overrides()
    df["uniprot_ids"] = df["mapped_genes"].apply(
        lambda genes: [add_gene_to_uniprot(g) for g in genes])
    save_gene_cache()
    log_mapping_summary(df)

    df_expanded = expand_by_gene(df)
    logging.info("Rows after molecular profile expansion (one per gene): %d", len(df_expanded))

    # Save rows without a UniProt accession for manual review. The file is always written
    # (header only when nothing failed), so a failed-rows file left over from an earlier run
    # of the same input is overwritten rather than looking current.
    failed_uniprot = df_expanded[df_expanded["uniprot_id"].isna()].copy()
    failed_filename = f"{output_prefix}_failed_uniprot_rows.tsv"
    failed_uniprot.to_csv(failed_filename, sep="\t", index=False)
    logging.info("Failed UniProt mappings written to %s", failed_filename)

    # Retain only rows with a UniProt accession for annotation generation.
    df_mapped = df_expanded[df_expanded["uniprot_id"].notna()].copy()
    df_mapped["uniprot_annotation"] = df_mapped.apply(build_annotation, axis=1)

    final_filename = f"{output_prefix}_uniprot_annotations.txt"
    write_annotations(df_mapped, final_filename)

    logging.info("Failed UniProt mappings: %d", len(failed_uniprot))
    logging.info("Rows with a UniProt accession (annotation lines): %d", len(df_mapped))
    logging.info(
        "Unique gene symbols extracted: %d (%d with a UniProt accession)",
        df["mapped_genes"].explode().nunique(),
        df_mapped["gene_symbol"].nunique(),
    )
    if failed_uniprot.empty:
        logging.info("Failed mappings by gene: none")
    else:
        logging.info("Failed mappings by gene:\n%s",
                     failed_uniprot["gene_symbol"].value_counts(dropna=False).to_string())
    logging.info("Output written to %s", final_filename)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
