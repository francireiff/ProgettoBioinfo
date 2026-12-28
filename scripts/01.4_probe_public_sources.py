#!/usr/bin/env python3
"""Task 1.4 only: bounded public-resource access/schema tests (no FASTQ)."""
import concurrent.futures
import urllib.error
import urllib.parse
import urllib.request
import zlib
from datetime import datetime, timezone

RANGE = "bytes=0-65535"
MAX_READ = 50_002
ROOT_STRING = "https://stringdb-downloads.org/download/"
ROOT_ENS = "https://ftp.ensembl.org/pub/release-116/"
MART = "https://jun2026.archive.ensembl.org/biomart/martservice"
VERSIONED_STRING = "https://version-12-5.string-db.org/api/tsv/"
QUERY = ('<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" '
         'datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default">'
         '<Filter name="ensembl_gene_id" value="ENSG00000141510"/>'
         '<Attribute name="ensembl_gene_id"/><Attribute name="ensembl_peptide_id"/>'
         '<Attribute name="hgnc_symbol"/><Attribute name="entrezgene_id"/>'
         '<Attribute name="uniprotswissprot"/></Dataset></Query>')
PROBES = {
    "STRING physical full": ROOT_STRING + "protein.physical.links.full.v12.5/9606.protein.physical.links.full.v12.5.txt.gz",
    "STRING info": ROOT_STRING + "protein.info.v12.5/9606.protein.info.v12.5.txt.gz",
    "STRING aliases": ROOT_STRING + "protein.aliases.v12.5/9606.protein.aliases.v12.5.txt.gz",
    "Ensembl cDNA": ROOT_ENS + "fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz",
    "Ensembl ncRNA": ROOT_ENS + "fasta/homo_sapiens/ncrna/Homo_sapiens.GRCh38.ncrna.fa.gz",
    "Ensembl GTF": ROOT_ENS + "gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz",
    "Ensembl DNA": ROOT_ENS + "fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz",
    "GO current OBO": "https://current.geneontology.org/ontology/go-basic.obo",
    "GO current GAF": "https://current.geneontology.org/annotations/gaf/HUMAN-uniprot.gaf.gz",
    "GO dated OBO attempt": "https://release.geneontology.org/2026-07-26/ontology/go-basic.obo",
    "GO dated GAF attempt": "https://release.geneontology.org/2026-07-26/annotations/gaf/HUMAN-uniprot.gaf.gz",
    "BioMart attributes": MART + "?type=attributes&dataset=hsapiens_gene_ensembl",
    "BioMart example": MART + "?" + urllib.parse.urlencode({"query": QUERY}),
    "STRING version": VERSIONED_STRING + "version",
    "STRING mapping example": VERSIONED_STRING + "get_string_ids?identifiers=TP53%0DMDM2&species=9606&limit=1&echo_query=1",
    "STRING physical example": VERSIONED_STRING + "network?identifiers=TP53%0DMDM2&species=9606&network_type=physical&required_score=700&add_nodes=0",
    "DisGeNET public landing": "https://www.disgenet.com/",
    "DisGeNET unauthenticated sarcopenia": "https://api.disgenet.com/api/v1/gda/summary?disease=C0872084",
    "DisGeNET unauthenticated diabetes": "https://api.disgenet.com/api/v1/gda/summary?disease=C0011849",
}

def check(label_url):
    label, url = label_url
    try:
        req = urllib.request.Request(url, headers={"Range": RANGE, "Accept-Encoding": "identity", "User-Agent": "Bioinfo academic feasibility test"})
        with urllib.request.urlopen(req, timeout=25) as resp:
            lines = [f"{label}: HTTP {resp.status}", f"  URL: {resp.url}",
                     f"  Content-Range: {resp.headers.get('Content-Range', 'not supplied')}",
                     f"  Content-Type: {resp.headers.get('Content-Type', 'not supplied')}"]
            # Never collect association results from a protected database, even if a
            # future unauthenticated response differs from the previously observed 401.
            if label.startswith("DisGeNET"):
                return "\n".join(lines)
            raw = resp.read(MAX_READ)
            if url.endswith(".gz"):
                if raw[:2] != b"\x1f\x8b":
                    lines.append("  WARNING: response is not a gzip prefix")
                    return "\n".join(lines)
                raw = zlib.decompressobj(31).decompress(raw, 10_000)
            decoded = raw.decode("utf-8", errors="replace")
            if label.startswith("BioMart") and ("Query ERROR" in decoded or "BioMart::Exception" in decoded):
                lines.append("  WARNING: application error despite HTTP success; no valid mapping/schema returned")
                return "\n".join(lines)
            rows = decoded.splitlines()
            if label == "BioMart attributes":
                wanted = {"ensembl_gene_id", "ensembl_peptide_id", "hgnc_symbol", "entrezgene_id", "uniprotswissprot", "uniprotsptrembl", "go_id", "namespace_1003"}
                rows = [r for r in rows if r.split("\t")[0] in wanted]
                limit = 12
            elif label.startswith("Ensembl") and label != "Ensembl GTF":
                limit = 1  # reference ID header only; don't print sequences
            else:
                limit = 5
            lines.extend("  " + row[:330] for row in rows[:limit])
            return "\n".join(lines)
    except urllib.error.HTTPError as err:
        return f"{label}: HTTP {err.code}\n  URL: {url}"
    except (OSError, ValueError, zlib.error) as err:
        return f"{label}: ERROR {type(err).__name__}: {err}\n  URL: {url}"

if __name__ == "__main__":
    print("Feasibility only; no complete files or scientific analyses")
    print(datetime.now(timezone.utc).isoformat())
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
        for result in executor.map(check, PROBES.items()):
            print(result, flush=True)
    print("HTTP success is not a full integrity, completeness or license check.")
