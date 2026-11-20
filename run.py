"""
Visit https://blast.ncbi.nlm.nih.gov/doc/blast-help/developerinfo.html for more 
documentation on the NCBI API use.
"""

# MARK: Imports & Globals

# System Imports
import os, csv, re, shutil, time
from datetime import datetime
from urllib.parse import urlencode
from urllib.request import Request, urlopen

# Run definitions
MAX_MISSES = 4
BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
EMAIL = "farukefeyencilek@gmail.com"
TOOL = "ncbi-meltcurve-pipeline"
POLL_SECONDS = 60  


# MARK: Helpers


def _field(text: str, name: str) -> str | None:
    """
    Extract the desired field from the request query using regex.

    @params:
        - text: str. The body of text to filter from. In our context this is the NCBi response.
        - name: str. The field to search for.
    
    @returns:
        - match: str | None. Either the value where the value for the name (key) is found, or nothing.
    """
    match = re.search(rf"{name}\s*=\s*(\S+)", text)
    return match.group(1) if match else None


def _log(filename: str, message: str):
    """
    Log into commane line interface the filename and update message.
    """
    print(f"[{datetime.now():%H:%M:%S}] {filename}: {message}", flush=True)


# MARK: Blast


def _blast_request(params: dict, timeout: int = 120):
    """
    Make blast request based on entry parameters and personal information.
    """
    params = {**params, "email": EMAIL, "tool": TOOL}
    data = urlencode(params).encode()
    return urlopen(Request(BLAST_URL, data, {"User-Agent": TOOL}), timeout=timeout)


def submit_blast(query: str, entrez_query: str | None, hitlist_size: int) -> tuple[str, int]:
    """
    Submit a nucleotide blast (blastn) request with your query string (sequence) and additional 
    query fields i.e. organism(s) to run the search on.

    @params:
        - hitlist_size: int. Number of hits you will cap your results at.
        - query: str. Your query sequence to run the alignment on.
        - entrez_query: additional query to configure the request.
    
    @returns:
        - rid: str. The request ID that NCBI assigns to the search.
        - rtoe: int. NCBI's estimated time until the search is done, in seconds.
    """

    # Built parameter card
    params = {
        "CMD": "Put",
        "PROGRAM": "blastn",
        "DATABASE": "nt",
        "QUERY": query,
        "MEGABLAST": "on",
        "HITLIST_SIZE": hitlist_size,
    }
    if entrez_query:
        params["ENTREZ_QUERY"] = entrez_query

    # Send over the blast request
    with _blast_request(params) as handle:
        page = handle.read().decode()


    # Extract request id and estimated time for the request
    rid = _field(page, "RID")
    rtoe = _field(page, "RTOE")
    # If no rid is found, skip the verbose and NCBI request likely didn't register
    if not rid:
        error = re.search(r"Message ID#\d+ Error:[^<\n]*", page)
        raise RuntimeError(f"NCBI did not return an RID: {error.group(0) if error else 'unknown error'}")
    # Return rid and rtoe
    return rid, int(rtoe) if rtoe and rtoe.isdigit() else 0


def wait_for_blast(rid: str, rtoe: int, filename: str):
    """
    Log time elapsed verbose with task status while waiting for the BLAST request.
    """
    start = time.time()
    # first check at NCBI's own estimate (at least 10 s), then once a minute
    time.sleep(max(rtoe, 10))
    while True:
        with _blast_request({"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid}) as handle:
            info = handle.read().decode()
        status = _field(info, "Status") or "UNKNOWN"
        elapsed = int(time.time() - start)
        _log(filename, f"status {status} after {elapsed // 60}m{elapsed % 60:02d}s (RID {rid})")

        if status == "READY":
            if _field(info, "ThereAreHits") != "yes":
                _log(filename, "search finished with no hits")
            return
        if status in ("FAILED", "UNKNOWN"):
            raise RuntimeError(
                f"BLAST search {rid} {status.lower()}; UNKNOWN usually means the RID expired"
            )
        time.sleep(POLL_SECONDS)


def download_blast_xml(rid: str, path: str):
    """
    Dump BLAST job results into .xml file format.
    """
    with _blast_request({"CMD": "Get", "FORMAT_TYPE": "XML", "RID": rid}, timeout=600) as handle:
        with open(path, "wb") as f:
            shutil.copyfileobj(handle, f)


def blast_run(query: str, outdir: str, filename: str, include: list[str] = [], hitlist_size: int = 5000):

    # Restrict the search to any of the given organisms
    eq = " OR ".join(f'"{organism}"[Organism]' for organism in include) or None

    os.makedirs(outdir, exist_ok=True)
    filedir = os.path.join(outdir, f"{filename}.xml")
    riddir = os.path.join(outdir, f"{filename}_rid.txt")

    # Submit blast job and print verbose
    rid, rtoe = submit_blast(query, eq, hitlist_size)
    submitted = datetime.now()
    tracking = "\n".join([
        f"RID:            {rid}",
        f"submitted:      {submitted:%Y-%m-%d %H:%M:%S}",
        f"NCBI estimate:  ~{rtoe} s until done (RTOE, often optimistic)",
        f"organisms:      {eq or 'all'}",
        f"hitlist size:   {hitlist_size}",
        f"status:         {BLAST_URL}?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}",
        f"browser view:   {BLAST_URL}?CMD=Get&FORMAT_TYPE=HTML&RID={rid}",
        f"download XML:   {BLAST_URL}?CMD=Get&FORMAT_TYPE=XML&RID={rid}",
        "NCBI keeps results for about 36 hours after submission.",
    ])
    
    with open(riddir, "w") as f:
        f.write(tracking + "\n")

    _log(filename, f"submitted to NCBI BLAST (saved to {riddir})")
    print("    " + tracking.replace("\n", "\n    "), flush=True)

    # Wait for blast job to complete
    wait_for_blast(rid, rtoe, filename)
    _log(filename, "downloading XML results")
    download_blast_xml(rid, filedir)

    # Write the results on the table.
    write_tables(filedir, outdir, filename, hitlist_size)


# MARK: Results


def parse_hits(xml_path: str) -> tuple[list[dict], int]:
    from Bio.Blast import NCBIXML

    hits = []
    with open(xml_path) as f:
        record = NCBIXML.read(f)
        query_len = record.query_letters
        for aln in record.alignments:
            for hsp in aln.hsps:
                gaps = hsp.gaps or 0
                mismatches = hsp.align_length - hsp.identities - gaps
                unaligned = (hsp.query_start - 1) + (query_len - hsp.query_end)
                misses = mismatches + gaps + unaligned
                if misses > MAX_MISSES:
                    continue
                hits.append({
                    "accession": aln.accession,
                    "organism": " ".join(aln.hit_def.split()[:2]),   # genus + species
                    "misses": misses,
                    "mismatches": mismatches,
                    "gaps": gaps,
                    "unaligned_ends": unaligned,
                    "identity_pct": round(100 * hsp.identities / hsp.align_length, 2),
                    "align_length": hsp.align_length,
                    "query_start": hsp.query_start,
                    "query_end": hsp.query_end,
                    "evalue": hsp.expect,
                    "bitscore": hsp.bits,
                    "subject_start": hsp.sbjct_start,
                    "subject_end": hsp.sbjct_end,
                    "description": aln.hit_def,
                    "sequence": hsp.sbjct.replace("-", ""),   # aligned region, gaps stripped
                })
    return hits, len(record.alignments)


def write_tables(xml_path: str, outdir: str, filename: str, hitlist_size: int):
    hits, n_alignments = parse_hits(xml_path)
    hits.sort(key=lambda h: (h["misses"], -h["bitscore"]))

    if n_alignments >= hitlist_size:
        print(
            f"warning: {filename} returned {n_alignments} subjects, the hitlist_size cap; "
            "more hits likely exist, raise --hitlist-size"
        )

    tabledir = os.path.join(outdir, f"{filename}_selections.csv")
    with open(tabledir, "w", newline="", encoding="utf-8") as file:
        if hits:
            writer = csv.DictWriter(file, fieldnames=list(hits[0].keys()))
            writer.writeheader()
            writer.writerows(hits)

    # identical sequences give identical melting curves, so collapse them
    unique = {}
    for hit in hits:
        entry = unique.setdefault(hit["sequence"], {
            "sequence": hit["sequence"],
            "length": len(hit["sequence"]),
            "misses": hit["misses"],
            "mismatches": hit["mismatches"],
            "gaps": hit["gaps"],
            "unaligned_ends": hit["unaligned_ends"],
            "hit_count": 0,
            "organisms": set(),
            "accessions": [],
        })
        entry["hit_count"] += 1
        entry["organisms"].add(hit["organism"])
        entry["accessions"].append(hit["accession"])

    uniquedir = os.path.join(outdir, f"{filename}_unique.csv")
    with open(uniquedir, "w", newline="", encoding="utf-8") as file:
        rows = sorted(unique.values(), key=lambda u: (u["misses"], -u["hit_count"]))
        if rows:
            writer = csv.DictWriter(file, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            for row in rows:
                writer.writerow({
                    **row,
                    "organisms": ";".join(sorted(row["organisms"])),
                    "accessions": ";".join(row["accessions"]),
                })

    print(f"{filename}: {len(hits)} hits with <= {MAX_MISSES} misses, {len(unique)} unique sequences")
