#!/usr/bin/env python3
"""Task 1.4 only. Two bounded authenticated GDA queries; no raw records saved."""
import getpass
import json
import re
import sys
import urllib.error
import urllib.parse
import urllib.request
import warnings
from datetime import datetime, timezone

BASE = "https://api.disgenet.com/api/v1"
CUI = ("C0872084", "C0011849")
MAX_BYTES = 2_000_000
CURATED_SOURCES = {
    "CLINGEN", "CLINPGX", "CLINVAR", "GENCC", "MGD_HUMAN",
    "RGD_HUMAN", "ORPHANET", "PSYGENET", "UNIPROT", "CURATED",
}
FIELD_GROUPS = {
    "disease ID": ("diseaseUMLSCUI", "diseaseId", "disease_id"),
    "disease name": ("diseaseName", "disease_name"),
    "NCBI Gene ID": ("geneNcbiID", "geneNcbiIDs", "geneId", "gene_id"),
    "gene symbol": ("geneSymbol_keyword", "symbolOfGene", "geneSymbol", "gene_symbol"),
    "Ensembl ID": ("geneEnsemblIDs", "geneEnsemblID"),
    "UniProt ID": ("geneProteinStrIDs", "geneUniprotID"),
    "source/evidence": ("source", "sources", "scoreBreakdown", "sourceDB", "sourceDb"),
    "score": ("score", "normalizedScore", "rawScore"),
    "association ID": ("assocID", "associationId"),
    "PMID/count": ("pmids", "PMIDs", "numPMIDs", "pubmedIds"),
    "taxon": ("taxon", "taxonId", "organism", "species"),
}
SAFE_METADATA = {
    "count", "total", "totalcount", "totalresults", "totalelements",
    "totalrecords", "totalpages", "pagesize", "pagenumber", "page", "limit",
    "offset", "size", "numberofelements", "numresults", "nresults", "httpstatus",
}

class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None

OPENER = urllib.request.build_opener(NoRedirect())

def request_json(endpoint, params=None, key=None):
    url = BASE + endpoint
    if params:
        url += "?" + urllib.parse.urlencode(params)
    headers = {"Accept": "application/json", "User-Agent": "Bioinfo checkpoint1 feasibility"}
    if key is not None:
        headers["Authorization"] = key
    req = urllib.request.Request(url, headers=headers)
    print("REQUEST", url, flush=True)  # key is only in the HTTPS header
    try:
        with OPENER.open(req, timeout=30) as resp:
            print("HTTP", resp.status, flush=True)
            data = resp.read(MAX_BYTES + 1)
        if len(data) > MAX_BYTES:
            print("ERROR: bounded response exceeded; not parsed.")
            return None
        doc = json.loads(data)
        return doc if isinstance(doc, dict) else None
    except urllib.error.HTTPError as err:
        print("HTTP", err.code, "(response body not displayed)", flush=True)
    except (OSError, ValueError, UnicodeError) as err:
        print("ERROR:", type(err).__name__, "(details suppressed)", flush=True)
    return None

def present(value):
    return value is not None and value != "" and value != [] and value != {}

def normalized_key(key):
    return re.sub(r"[^a-z0-9]", "", str(key).lower())

def get_value(row, fields):
    for field in fields:
        if present(row.get(field)):
            return row[field]
    return None

def known_source_markers(value):
    """Report only recognised source labels, not association values."""
    if isinstance(value, dict):
        result = set()
        for k, v in value.items():
            result.update(known_source_markers(k))
            result.update(known_source_markers(v))
        return result
    if isinstance(value, list):
        result = set()
        for item in value:
            result.update(known_source_markers(item))
        return result
    if isinstance(value, str):
        norm = value.upper().replace(" ", "_").replace("-", "_")
        return {norm} if norm in CURATED_SOURCES else set()
    return set()

def summarize(doc, cui):
    if not isinstance(doc, dict):
        print("RESULT: unable to validate JSON envelope.")
        return False
    print("Envelope field names:", sorted(doc.keys()))
    status = doc.get("status")
    if status != "OK":
        print("API status is not the documented OK; response not accepted.")
        return False
    if doc.get("errors") or doc.get("error"):
        print("Application error present; response not accepted.")
        return False
    print("API status: OK")
    # Only numeric pagination metadata and recognised warning categories are printed.
    blocks = [("envelope", doc)]
    for name in ("pagination", "metadata", "page", "meta"):
        if isinstance(doc.get(name), dict):
            blocks.append((name, doc[name]))
    for block, obj in blocks:
        for k, v in sorted(obj.items()):
            if normalized_key(k) in SAFE_METADATA and type(v) in (int, float):
                print("Reported metadata:", block + "." + k, "=", v)
    warning_obj = doc.get("warnings") or []
    warning_text = json.dumps(warning_obj).lower()
    print("Warnings present:", bool(warning_obj))
    print("Warning topics:", [x for x in ("source", "curated", "invalid", "trial", "top", "limit", "page") if x in warning_text])
    rows = doc.get("payload")
    if not isinstance(rows, list) or not all(isinstance(row, dict) for row in rows):
        print("RESULT: unrecognized payload structure; manual review required.")
        return False
    print("Rows returned (trial sample, not total):", len(rows))
    if len(rows) > 30:
        print("RESULT: exceeds trial ceiling; do not use or save sample; verify account plan.")
        return False
    fields = sorted({key for row in rows for key in row})
    print("Row field names:", fields)
    if not rows:
        print("RESULT: no rows returned; cannot confirm concept or absence of GDA.")
        return False
    for label, candidates in FIELD_GROUPS.items():
        found = [field for field in candidates if field in fields]
        populated = sum(get_value(row, candidates) is not None for row in rows)
        print(f"{label}: fields={found}; populated={populated}/{len(rows)}")
    observed = [get_value(row, FIELD_GROUPS["disease ID"]) for row in rows]
    exact = sum(isinstance(v, str) and v.upper().removeprefix("UMLS_") == cui for v in observed)
    print("Disease CUI exact matches:", exact, "/", len(rows))
    markers = set()
    markers_n = 0
    for row in rows:
        current = set()
        for name in FIELD_GROUPS["source/evidence"]:
            current.update(known_source_markers(row.get(name)))
        if current:
            markers_n += 1
            markers.update(current)
    print("Recognised curated source labels in exposed evidence fields:", sorted(markers))
    print("Rows with recognised labels:", markers_n, "/", len(rows))
    print("Curated filter requested; validate provider semantics/warnings before any later extraction.")
    print("Completeness: NOT certified; no further pages or raw exports requested.")
    return exact == len(rows)

def main():
    print("Task 1.4 — trial-only feasibility, no modules; UTC:", datetime.now(timezone.utc).isoformat())
    print("Public release endpoint (no key):", flush=True)
    doc = request_json("/public/version")
    if doc and doc.get("status") == "OK" and isinstance(doc.get("payload"), dict):
        for field in ("apiVersion", "dataVersion", "lastUpdate", "version"):
            value = doc["payload"].get(field)
            if isinstance(value, str) and re.fullmatch(r"[A-Za-z0-9 .,:-]{1,100}", value):
                print(field, "=", value)
    else:
        print("Public version not confirmed; inspect account documentation.")
    if not sys.stdin.isatty() and not sys.stderr.isatty():
        print("Run directly in an interactive WSL terminal (no input pipe).")
        return 2
    with warnings.catch_warnings():
        warnings.simplefilter("error", getpass.GetPassWarning)
        try:
            key = getpass.getpass("DisGeNET API key (hidden; press Enter): ").strip()
        except (getpass.GetPassWarning, EOFError, KeyboardInterrupt):
            print("Secure input unavailable or cancelled.")
            return 2
    if not key or not re.fullmatch(r"[\x21-\x7e]+", key):
        print("Missing or invalid-format key. No authenticated request.")
        return 2
    ok = []
    for cui in CUI:
        print("\nConcept", cui)
        # One page only, no automatic retries, no gene lists written or printed.
        response = request_json("/gda/summary", {"disease": "UMLS_" + cui, "source": "CURATED", "page_number": 0}, key)
        if response is None:
            print("Stopping after unsuccessful request; no additional authenticated quota spent.")
            del key
            return 1
        ok.append(summarize(response, cui))
        del response
    del key
    print("\nEXACT-CUI sample checks:", sum(ok), "/", len(CUI))
    print("Trial evidence only. Full authorized export and license remain pending.")
    return 0 if all(ok) else 1

if __name__ == "__main__":
    raise SystemExit(main())
