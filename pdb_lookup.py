#!/usr/bin/env python3
"""
pdb_lookup_v6.py - browse experimental PDB metadata for a human protein.

Windows (Miniforge Prompt, in Protein-Finder):
    python pdb_lookup_v6.py hemoglobin
    python pdb_lookup_v6.py "myoglobin"
    python pdb_lookup_v6.py visfatin

Name discovery pages through ALL matching human experimental protein
polymer-entity hits from RCSB full-text search (up to NAME_MAX_HITS, 5000),
reads their identity metadata in batches, and groups them by UniProt accession.
Only then does it say whether one or several proteins match. If any name page
or identity batch fails, or the name matches more hits than the ceiling, the
list is labeled INCOMPLETE and the tool never claims a unique or absent match.
Once a protein is selected, its exact UniProt accession is searched separately
and all verified entries can be browsed in pages of 10. Scope: structures whose
RCSB polymer entity is human-only, protein, experimental, and mapped to that
UniProt accession. Unmapped or differently mapped structures, models, and
non-human or mixed-origin entities are outside the scope.

For identity discovery the tool combines verified RCSB description/gene hits
with reviewed human UniProt protein and gene names, including aliases. It
merges candidates by accession; a direct hit does not hide an alias match.
The UniProt search checks up to 50 indexed records. If either source is
incomplete or unavailable, the tool requires an explicit choice and does
not infer absence from the result. Unmapped RCSB hits can only be browsed as
name hits, not as a complete accession catalog.

Use N/P for next/previous, G for page jump, or type a structure's number for
its details. Use R/M/C to change the descriptive comparison: finer resolution,
more modeled residues on a matched chain, or more other protein chains.
The comparison checks the complete retrieved catalog, not the visible page.
It reports missing/incomparable metadata and never compares unlike methods
or chain lengths. This is for browsing, not a biological quality assessment.

Optional: --pick N chooses the protein; --details N opens a catalog row by
its absolute number; --prefer more-protein or --prefer other-chains sets the
initial comparison. Default: reported resolution within one experiment type.

Python standard library only. Sources: public RCSB PDB, PDBe, and UniProt
metadata. No coordinate files. Requests stop for the run if a source returns
HTTP 429.
"""

import http.client
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
import math

SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
ENTITY_URL = "https://data.rcsb.org/rest/v1/core/polymer_entity/{entry}/{entity}"
ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{entry}"

MOLECULES_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/molecules/{entry}"
COVERAGE_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/polymer_coverage/{entry}"
MISSING = "not reported"

UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
ALIAS_MAX_MATCHES = 50  # cap on reviewed human UniProt records offered as alternate names

PREF_CHOICES = ("more-protein", "other-chains")  # --prefer values

NAME_MAX_HITS = 5000     # ceiling on name-phase hits; above it the tool says so
IDENTITY_BATCH = 150     # entities per GraphQL identity request
SEARCH_ROWS = 100        # size of a network page (one overlapping hit after page 1)
METADATA_BATCH = 30
DISPLAY_ROWS = 10
GRAPH_URL = "https://data.rcsb.org/graphql"
COVERAGE_BATCH_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/polymer_coverage"
PDB_ID = r"(?:[0-9][A-Za-z0-9]{3}|pdb_[A-Za-z0-9]{8})"
ENTITY_ID = re.compile(rf"({PDB_ID})_([1-9][0-9]*)", re.IGNORECASE)
ACCESSION = re.compile(r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})")
POLITE_DELAY = 0.34      # seconds between metadata requests to data.rcsb.org
RETRY_DELAYS = (1, 2, 4) # backoff after a 5xx or network error


class ApiError(Exception):
    """A metadata API failed in a way that is not a 'protein not found'."""


class RateLimited(ApiError):
    pass


def decode_object(body):
    try:
        obj = json.loads(body)
    except (ValueError, UnicodeError) as exc:
        raise ApiError("Invalid JSON response") from exc
    if not isinstance(obj, dict) or not obj:
        raise ApiError("Invalid response")
    return obj


def post_data(url, data, content_type):
    time.sleep(POLITE_DELAY)
    req = urllib.request.Request(url, data=data, headers={
        "Content-Type": content_type, "Accept": "application/json",
    })
    for attempt in range(len(RETRY_DELAYS) + 1):
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                return None if resp.status == 204 else decode_object(resp.read())
        except urllib.error.HTTPError as exc:
            if exc.code == 429:
                raise RateLimited("HTTP 429: the service asked us to slow down; try later") from exc
            if exc.code not in (500, 502, 503, 504) or attempt == len(RETRY_DELAYS):
                raise ApiError(f"HTTP {exc.code}") from exc
        except (OSError, http.client.HTTPException) as exc:
            if attempt == len(RETRY_DELAYS):
                raise ApiError(f"network error ({exc})") from exc
        time.sleep(RETRY_DELAYS[attempt])


def post_json(url, payload):
    return post_data(url, json.dumps(payload).encode("utf-8"), "application/json")


def get_json_headers(url):
    """Like get_json, but also returns response headers (for result totals).
    Same failure contract: None on a genuine 404, ApiError otherwise."""
    time.sleep(POLITE_DELAY)
    last_error = "unknown error"
    for attempt in range(len(RETRY_DELAYS) + 1):
        req = urllib.request.Request(url, headers={"Accept": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                return decode_object(resp.read()), {k.lower(): v for k, v in resp.headers.items()}
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None, {}
            last_error = f"HTTP {e.code}"
            if e.code == 429:
                raise RateLimited("HTTP 429: the metadata service is rate limiting requests; try later") from e
            if e.code in (500, 502, 503, 504) and attempt < len(RETRY_DELAYS):
                time.sleep(RETRY_DELAYS[attempt])
                continue
            raise ApiError(f"{last_error} (the service may be busy or rate-limiting)")
        except (OSError, http.client.HTTPException) as e:
            last_error = f"network error ({e})"
            if attempt < len(RETRY_DELAYS):
                time.sleep(RETRY_DELAYS[attempt])
                continue
            raise ApiError(last_error)
    raise ApiError(last_error)


def get_json(url):
    """GET JSON from the metadata API with politeness delay and retries.
    Returns None on a genuine 404 (record not there). Raises ApiError when the
    service keeps failing, so callers never mistake it for a negative result."""
    time.sleep(POLITE_DELAY)
    last_error = "unknown error"
    for attempt in range(len(RETRY_DELAYS) + 1):
        req = urllib.request.Request(url, headers={"Accept": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                body = resp.read()
                return decode_object(body)
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            last_error = f"HTTP {e.code}"
            if e.code == 429:
                raise RateLimited("HTTP 429: the metadata service is rate limiting requests; try later") from e
            if e.code in (500, 502, 503, 504) and attempt < len(RETRY_DELAYS):
                time.sleep(RETRY_DELAYS[attempt])
                continue
            raise ApiError(f"{last_error} (the service may be busy or rate-limiting)")
        except (OSError, http.client.HTTPException) as e:
            last_error = f"network error ({e})"
            if attempt < len(RETRY_DELAYS):
                time.sleep(RETRY_DELAYS[attempt])
                continue
            raise ApiError(last_error)
    raise ApiError(last_error)


def norm(text):
    return re.sub(r"\s+", " ", (text or "").strip().lower())


def pretty_org(name):
    return name.title() if name and name.isupper() else name


def obj(value):
    return value if isinstance(value, dict) else {}


def items(value):
    return value if isinstance(value, list) else []


def clean(value):
    if not isinstance(value, str):
        return ""
    text = value.encode("ascii", "replace").decode("ascii")
    return " ".join("".join(ch if ch.isprintable() else " " for ch in text).split())


def text_list(values):
    return ", ".join(filter(None, (clean(v) for v in items(values)))) or MISSING


def count(value):
    return str(value) if type(value) is int and value >= 0 else MISSING


def fetch_entity(entry, entity):
    """Public identity metadata for one polymer entity."""
    d = get_json(ENTITY_URL.format(entry=entry, entity=entity))
    if d is None:
        return None
    return parse_entity(d, entry, entity)


def parse_entity(d, entry, entity):
    if str(d.get("rcsb_id")).upper() != f"{entry}_{entity}".upper():
        raise ApiError("Polymer record did not match its requested ID")
    ids = obj(d.get("rcsb_polymer_entity_container_identifiers"))
    polymer = obj(d.get("entity_poly"))
    orgs = [obj(org) for org in items(d.get("rcsb_entity_source_organism"))]
    if polymer.get("rcsb_entity_polymer_type") != "Protein" or not orgs or any(
            str(org.get("ncbi_taxonomy_id")) != "9606" for org in orgs):
        # Do not expand a human name search to other taxa or mixed-origin entities.
        return False
    desc = clean(obj(d.get("rcsb_polymer_entity")).get("pdbx_description")) or "(unnamed entity)"
    seq_len = polymer.get("rcsb_sample_sequence_length")
    if type(seq_len) is not int or seq_len <= 0:
        seq_len = None
    genes = [clean(g.get("value") if isinstance(g, dict) else g)
             for org in orgs for g in items(org.get("rcsb_gene_name"))]
    uniprots = items(ids.get("uniprot_ids"))
    return {
        "desc": desc,
        "organism": "Homo sapiens",
        "genes": list(filter(None, genes)),
        "uniprot": (clean(uniprots[0]) or None) if len(uniprots) == 1 else None,
        "chains": text_list(ids.get("auth_asym_ids")),
        "seq_len": seq_len,
        "struct_chains": [c for c in items(ids.get("asym_ids")) if isinstance(c, str) and c],
    }


def fetch_entry(entry):
    """Public per-structure metadata, never a coordinate file."""
    d = get_json(ENTRY_URL.format(entry=entry))
    if d is None:
        return None
    if obj(d.get("entry")).get("id") != entry:
        raise ApiError("Entry record did not match its requested ID")
    return d


def entry_method(record):
    return text_list([obj(rec).get("method") for rec in items(record.get("exptl"))])


def entry_date(record):
    date = clean(obj(record.get("rcsb_accession_info")).get("initial_release_date"))[:10]
    return date if re.fullmatch(r"[0-9]{4}-[0-9]{2}-[0-9]{2}", date) else MISSING


def water_count(entry, record, get=None):
    """Return water copies only on a usable component inventory. Do not read
    compound names or infer ions or binding from the component records."""
    get = get_json if get is None else get
    data = get(MOLECULES_URL.format(entry=entry.lower()))
    if data is None:
        raise ApiError("PDBe molecule record could not be retrieved (HTTP 404)")
    rows = obj(data).get(entry.lower())
    if not isinstance(rows, list) or any(not isinstance(row, dict) for row in rows):
        raise ApiError("PDBe response did not contain the requested molecule list")
    waters = [row for row in rows if row.get("molecule_type") == "water"]
    copies = [row.get("number_of_copies") for row in waters]
    expected = items(obj(record.get("rcsb_entry_container_identifiers")).get("entity_ids"))
    seen = [str(row.get("entity_id")) for row in rows]
    if (not expected or sorted(map(str, expected)) != sorted(seen)
            or any(not clean(row.get("molecule_type")) for row in rows)
            or any(count(n) == MISSING for n in copies)):
        return MISSING + " (component inventory incomplete or not confirmed)"
    return str(sum(copies))


def show_entry_details(entry, record, entities):
    info = obj(record.get("rcsb_entry_info"))
    values = [format(n, ".2f") for n in items(info.get("resolution_combined"))
              if type(n) in (int, float) and 0 < n < 10000 and math.isfinite(n)]
    print(f"\nPDB {entry} | Deposited metadata")
    print(f"Experiment: {entry_method(record)}")
    print(f"Released: {entry_date(record)}")
    print("Reported resolution: " + (", ".join(values) + " angstrom" if values else MISSING))
    print("\nDeposited model")
    chains = sorted({c for e in entities for c in e["chains"].split(", ") if c != MISSING})
    chain_text = ", ".join(chains) or MISSING
    if chains and any(e["chains"] == MISSING for e in entities):
        chain_text += " (some IDs not reported)"
    print("Selected protein's chain IDs among matched entities: " + chain_text)
    for key, label in (
        ("deposited_polymer_entity_instance_count", "Polymer chains in whole entry"),
        ("deposited_modeled_polymer_monomer_count", "Modeled polymer residues in whole entry"),
        ("deposited_polymer_monomer_count", "Deposited polymer residues in whole entry"),
        ("nonpolymer_entity_count", "Non-water non-polymer component types (RCSB)"),
        ("deposited_nonpolymer_entity_instance_count", "Non-water non-polymer component copies (RCSB)"),
    ):
        print(f"{label}: {count(info.get(key))}")
    try:
        waters = water_count(entry, record)
    except RateLimited:
        raise
    except ApiError as e:
        waters = f"could not verify from PDBe ({e})"
    print("Modeled water copies (PDBe): " + waters)
    print("Component counts do not establish binding or biological roles.")
    growth = any(isinstance(row, dict) and bool(row)
                 for row in items(record.get("exptl_crystal_grow")))
    print("\nCrystal growth record: " + ("reported by depositors" if growth else MISSING))
    print("'Not reported' is a missing field, not proof of absence.")
    print(f"\nPDB record: https://www.rcsb.org/structure/{entry}")


def name_matches(query, descs, genes):
    """Does this group plausibly answer the searched name? A word of any name
    variant matches, or the query equals one of the protein's gene names."""
    q = norm(query)
    if not q:
        return False
    for desc in descs:
        d = norm(desc)
        if q in re.findall(r"[a-z0-9]+", d) or (" " in q and q in d):
            return True
    return any(q == g.lower() for g in genes)


def label(g):
    desc = g["descs"].most_common(1)[0][0]
    org = g["organisms"].most_common(1)[0][0] if g["organisms"] else ""
    return desc, pretty_org(org)


# Small differences in resolution are treated as close for browsing. This is
# an interface convention, not a statistical confidence or quality score.
RESOLUTION_MARGIN = 0.10
COMPARABLE_METHODS = ('X-RAY DIFFRACTION', 'ELECTRON MICROSCOPY')


def chain_coverage(entry, target, data):
    """Count nonoverlapping observed positions for each verified target chain."""
    molecules = items(obj(obj(data).get(entry.lower())).get('molecules'))
    verified = {}
    for mol in molecules:
        entity = str(obj(mol).get('entity_id'))
        for row in items(obj(mol).get('chains')):
            chain = obj(row).get('struct_asym_id')
            if not isinstance(chain, str) or chain not in target:
                continue
            expected_entity, length = target[chain]
            spans = row.get('observed')
            if (entity != expected_entity or chain in verified or type(length) is not int
                    or length <= 0 or not isinstance(spans, list)):
                return None
            positions = []
            for span in spans:
                start = obj(obj(span).get('start')).get('residue_number')
                end = obj(obj(span).get('end')).get('residue_number')
                if type(start) is not int or type(end) is not int or not 1 <= start <= end <= length:
                    return None
                positions.append((start, end))
            last, n = 0, 0
            for start, end in sorted(positions):
                if start <= last:
                    return None
                last = end
                n += end - start + 1
            verified[chain] = (n, length)
    if set(verified) != set(target) or any(n == 0 for n, _ in verified.values()):
        return None
    lengths = {length for _, length in verified.values()}
    return (max(n for n, _ in verified.values()), lengths)


def exact_term(attribute, value):
    return {"type": "terminal", "service": "text", "parameters": {
        "attribute": attribute, "operator": "exact_match", "value": value,
    }}


def and_group(*nodes):
    return {"type": "group", "logical_operator": "and", "nodes": list(nodes)}


def collect_ids(query, post=None, page_size=SEARCH_ROWS, max_total=None):
    """Page every polymer-entity hit of a query, sorted by stable entity ID.

    Returns (ordered [(key, entry, entity)], total, issue, rate_limited).
    Offset pagination has no snapshot token. Overlap adjacent pages by one
    entity and check total, length, order and IDs. Fail closed on anomalies;
    a live database can still change without any of these checks catching it.
    """
    post = post_json if post is None else post
    if page_size < 2:
        raise ValueError("API pages must contain at least two rows")
    ident = "rcsb_polymer_entity_container_identifiers.rcsb_id"
    total, seen, ordered, boundary = None, set(), [], None
    while total is None or len(seen) < total:
        offset = max(0, len(seen) - 1)
        try:
            data = post(SEARCH_URL, {
                "query": query, "return_type": "polymer_entity", "request_options": {
                    "results_content_type": ["experimental"],
                    "paginate": {"start": offset, "rows": page_size},
                    "sort": [{"sort_by": ident, "direction": "asc"}],
                },
            })
            if data is None:
                if total is None:
                    return [], 0, None, False
                raise ApiError("an expected page was empty")
            page_total, hits = data.get("total_count"), data.get("result_set", [])
            if type(page_total) is not int or page_total < 0 or not isinstance(hits, list):
                raise ApiError("invalid count or results")
            if total is None:
                total = page_total
                if max_total is not None and total > max_total:
                    return [], total, f"{total} hits is above the {max_total}-hit ceiling", False
            if total != page_total:
                raise ApiError("RCSB's result count changed during paging")
            if len(hits) != min(page_size, total - offset):
                raise ApiError("an expected page was short or missing")
            page = []
            for hit in hits:
                value = obj(hit).get("identifier")
                match = ENTITY_ID.fullmatch(value) if isinstance(value, str) else None
                if not match:
                    raise ApiError("an invalid polymer-entity ID was returned")
                entry, entity = match.groups()
                entry = entry.upper()
                page.append((f"{entry}_{entity}", entry, entity))
            ids = [row[0] for row in page]
            if ids != sorted(set(ids)) or (boundary and (not ids or ids[0] != boundary)):
                raise ApiError("result IDs repeated, changed order, or no longer overlap")
            new = page[1:] if boundary else page
            if any(key in seen for key, _, _ in new):
                raise ApiError("a result ID repeated outside the expected overlap")
            for row in new:
                seen.add(row[0])
                ordered.append(row)
            if page:
                boundary = ids[-1]
        except ApiError as exc:
            return ordered, total, f"search offset {offset}: {clean(str(exc))}", isinstance(exc, RateLimited)
    return ordered, total, None, False


def collect_catalog(accession, post=None, page_size=SEARCH_ROWS):
    """Exact human-source entity hits for one UniProt accession, by PDB entry."""
    if not isinstance(accession, str) or not ACCESSION.fullmatch(accession):
        raise ValueError("Not a supported UniProt accession")
    ref = "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers."
    query = and_group(
        and_group(exact_term(ref + "database_accession", accession),
                  exact_term(ref + "database_name", "UniProt")),
        exact_term("rcsb_entity_source_organism.taxonomy_lineage.id", "9606"),
        exact_term("entity_poly.rcsb_entity_polymer_type", "Protein"),
    )
    ordered, total, issue, rate = collect_ids(query, post, page_size)
    grouped = {}
    for _, entry, entity in ordered:
        grouped.setdefault(entry, set()).add(entity)
    return grouped, total, issue, rate


def resolve_uniprot_name(name, get=None):
    """Search only indexed human protein and gene names, not all text fields."""
    get = get_json_headers if get is None else get
    phrase = " ".join(name.split())
    escaped = phrase.replace("\\", "\\\\").replace('"', '\\"')
    quoted = f'"{escaped}"'
    url = UNIPROT_SEARCH_URL + "?" + urllib.parse.urlencode({
        "query": f"(protein_name:{quoted} OR gene:{quoted}) AND organism_id:9606 AND reviewed:true",
        "fields": "accession,id,protein_name,gene_names,organism_id,reviewed",
        "format": "json",
        "size": str(ALIAS_MAX_MATCHES),
    })
    data, headers = get(url)
    if data is None:
        raise ApiError("UniProt search record not available (HTTP 404)")
    rows = data.get("results")
    if not isinstance(rows, list):
        raise ApiError("UniProt search did not return a result list")
    raw = str(headers.get("x-total-results", "")).strip()
    total = int(raw) if re.fullmatch(r"[0-9]{1,10}", raw) else None
    candidates, seen, issues = [], set(), []
    if total is None:
        issues.append("UniProt did not confirm its result count")
    elif total > ALIAS_MAX_MATCHES:
        issues.append(f"{total} UniProt hits exceed the {ALIAS_MAX_MATCHES}-record limit")
    elif total != len(rows):
        issues.append(f"UniProt reported {total} hits but returned {len(rows)} rows")
    if 'rel="next"' in headers.get("link", "") and total is not None and total <= ALIAS_MAX_MATCHES:
        issues.append("UniProt reported a further page unexpectedly")
    if len(rows) > ALIAS_MAX_MATCHES:
        issues.append("UniProt returned more records than requested")
    for row in rows[:ALIAS_MAX_MATCHES]:
        row = obj(row)
        accession = clean(row.get("primaryAccession"))
        if (not ACCESSION.fullmatch(accession) or accession in seen
                or obj(row.get("organism")).get("taxonId") != 9606
                or row.get("entryType") != "UniProtKB reviewed (Swiss-Prot)"):
            if "unverified or repeated UniProt record" not in issues:
                issues.append("unverified or repeated UniProt record")
            continue
        seen.add(accession)
        prot = obj(obj(row.get("proteinDescription")).get("recommendedName"))
        pname = (clean(obj(prot.get("fullName")).get("value"))
                 or clean(row.get("uniProtkbId")) or accession)
        genes = [clean(obj(obj(g).get("geneName")).get("value"))
                 for g in items(row.get("genes"))]
        candidates.append({"accession": accession, "name": pname,
                           "genes": sorted(set(filter(None, genes)))})
    return {"candidates": candidates, "total": total, "issue": "; ".join(issues) or None}


def collect_name_hits(name, post=None, page_size=SEARCH_ROWS, max_total=NAME_MAX_HITS):
    """Every human experimental protein polymer-entity hit for a full-text name."""
    query = and_group(
        {"type": "terminal", "service": "full_text", "parameters": {"value": name}},
        exact_term("rcsb_entity_source_organism.taxonomy_lineage.id", "9606"),
        exact_term("entity_poly.rcsb_entity_polymer_type", "Protein"),
    )
    return collect_ids(query, post, page_size, max_total)


IDENTITY_QUERY = """query Identity($ids: [String!]!) {
  polymer_entities(entity_ids: $ids) {
    rcsb_id rcsb_polymer_entity { pdbx_description }
    entity_poly { rcsb_entity_polymer_type rcsb_sample_sequence_length }
    rcsb_entity_source_organism { ncbi_taxonomy_id rcsb_gene_name { value } }
    rcsb_polymer_entity_container_identifiers { asym_ids auth_asym_ids uniprot_ids }
  }
}"""


def fetch_identities(batch, post=None):
    """Batched identity metadata. batch: list of (entry, entity).
    Returns {key: info | False(non-human/mixed) } for confirmed records only;
    keys absent from the result were NOT confirmed (failed, missing, duplicated)."""
    post = post_json if post is None else post
    wanted = [f"{e}_{n}" for e, n in batch]
    result = post(GRAPH_URL, {"query": IDENTITY_QUERY, "variables": {"ids": wanted}})
    rows = obj(obj(result).get("data")).get("polymer_entities")
    if not isinstance(rows, list) or obj(result).get("errors"):
        raise ApiError("identity batch not available")
    found, dup = {}, set()
    for row in rows:
        raw = obj(row).get("rcsb_id")
        key = raw.upper() if isinstance(raw, str) else ""
        if key in wanted:
            if key in found:
                dup.add(key)
            found[key] = row
    out = {}
    for key, row in found.items():
        if key in dup:
            continue
        entry, entity = key.split("_", 1)
        try:
            out[key] = parse_entity(row, entry, entity)
        except (ApiError, TypeError, AttributeError):
            pass
    return out


# Ask only for the public descriptive fields the catalog actually uses.
GRAPH_QUERY = """query Catalog($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id exptl { method } rcsb_accession_info { initial_release_date }
    rcsb_entry_info { resolution_combined deposited_polymer_entity_instance_count }
    polymer_entities {
      rcsb_id entity_poly { rcsb_entity_polymer_type rcsb_sample_sequence_length }
      rcsb_entity_source_organism { ncbi_taxonomy_id }
      rcsb_polymer_entity_container_identifiers {
        asym_ids auth_asym_ids reference_sequence_identifiers { database_name database_accession }
      }
    }
  }
}"""


def fetch_batch(batch):
    result = post_json(GRAPH_URL, {"query": GRAPH_QUERY, "variables": {"ids": batch}})
    rows = obj(obj(result).get("data")).get("entries")
    if not isinstance(rows, list):
        raise ApiError("RCSB entry metadata batch not available")
    requested, found, duplicates = set(batch), {}, set()
    for row in rows:
        raw = obj(row).get("rcsb_id")
        key = raw.upper() if isinstance(raw, str) else ""
        if key in requested:
            if key in found:
                duplicates.add(key)
            found[key] = row
    return {key: row for key, row in found.items() if key not in duplicates}


def source_kind(entity):
    sources = [obj(s).get("ncbi_taxonomy_id") for s in items(obj(entity).get("rcsb_entity_source_organism"))]
    if any(type(t) is int and t != 9606 for t in sources):
        return "nonhuman"
    if sources and all(type(t) is int and t == 9606 for t in sources):
        return "human"
    return "unknown"


def verify_match(entry, record, expected, accession):
    """Confirm advertised IDs, human source, and the same UniProt reference."""
    mapped = {}
    unresolved = 0
    excluded = 0
    entities = items(record.get("polymer_entities"))
    by_key = {}
    for row in entities:
        raw = obj(row).get("rcsb_id")
        match = ENTITY_ID.fullmatch(raw) if isinstance(raw, str) else None
        if match and match.group(1).upper() == entry:
            by_key.setdefault(match.group(2), []).append(row)
    for key in expected:
        rows = by_key.get(key, [])
        if len(rows) != 1:
            unresolved += 1
            continue
        row = rows[0]
        kind = source_kind(row)
        poly = obj(row.get("entity_poly"))
        ids = obj(row.get("rcsb_polymer_entity_container_identifiers"))
        refs = items(ids.get("reference_sequence_identifiers"))
        # Human-only at the matched-entity level. Mixed-origin entities are
        # excluded; human target chains in multi-protein entries can be listed.
        if kind == "nonhuman":
            excluded += 1
        elif (kind == "human" and poly.get("rcsb_entity_polymer_type") == "Protein"
              and any(obj(ref).get("database_name") == "UniProt"
                      and obj(ref).get("database_accession") == accession for ref in refs)):
            mapped[key] = {
                "chains": text_list(ids.get("auth_asym_ids")),
                "struct_chains": items(ids.get("asym_ids")),
                "seq_len": poly.get("rcsb_sample_sequence_length"),
            }
        else:
            unresolved += 1
    return mapped, unresolved, excluded


def chunked(values, size=METADATA_BATCH):
    for i in range(0, len(values), size):
        yield values[i:i + size]


def load_catalog(grouped, accession):
    rows, missing, excluded, limited = [], 0, 0, None
    keys = sorted(grouped)
    for i, batch in enumerate(chunked(keys), 1):
        print(f"Verifying entry metadata: {i * METADATA_BATCH - METADATA_BATCH + 1}-"
              f"{min(i * METADATA_BATCH, len(keys))} of {len(keys)}...", end="\r", flush=True)
        try:
            metadata = fetch_batch(batch)
        except RateLimited as exc:
            limited = clean(str(exc))
            break
        except ApiError:
            metadata = {}
        for entry in batch:
            record = metadata.get(entry, {})
            matched, absent, disallowed = verify_match(entry, record, grouped[entry], accession)
            missing += absent
            excluded += disallowed
            if matched:
                rows.append((entry, record, matched))
    if keys:
        print(" " * 74, end="\r", flush=True)
    return rows, missing, excluded, limited


def inventory(entry, record, matched):
    """Compare only verified entries whose polymer chains are all human proteins."""
    all_ids, chains, target = set(), set(), {}
    for row in items(record.get("polymer_entities")):
        row = obj(row)
        raw_id = row.get("rcsb_id")
        parsed = ENTITY_ID.fullmatch(raw_id) if isinstance(raw_id, str) else None
        if not parsed or parsed.group(1).upper() != entry or parsed.group(2) in all_ids:
            return None
        entity = parsed.group(2)
        if (source_kind(row) != "human" or obj(row.get("entity_poly")).get("rcsb_entity_polymer_type") != "Protein"):
            return None
        ids = obj(row.get("rcsb_polymer_entity_container_identifiers"))
        asym = items(ids.get("asym_ids"))
        if (not asym or any(not isinstance(c, str) or not c for c in asym)
                or len(set(asym)) != len(asym) or chains.intersection(asym)):
            return None
        all_ids.add(entity)
        chains.update(asym)
        if entity in matched:
            target.update({c: (entity, matched[entity]["seq_len"]) for c in asym})
    reported = obj(record.get("rcsb_entry_info")).get("deposited_polymer_entity_instance_count")
    if not target or not set(matched).issubset(all_ids) or type(reported) is not int or reported != len(chains):
        return None
    return target, len(chains) - len(target)


def resolution_values(record):
    return [n for n in items(obj(record.get("rcsb_entry_info")).get("resolution_combined"))
            if type(n) in (int, float) and 0 < n < 10000]


def browsing_metric(entry, record, inv, mode, coverage):
    if not inv:
        return None, None, "polymer inventory not verified as human protein chains only"
    target, other = inv
    if mode == "other-chains":
        return other, None, f"{other} other deposited protein chain(s)"
    method = entry_method(record)
    if method not in COMPARABLE_METHODS:
        return None, None, "experiment type outside this rule"
    if mode == "more-protein":
        result = chain_coverage(entry, target, coverage)
        if result is None:
            return None, None, "matched-chain coverage missing or inconsistent"
        n, lengths = result
        if len(lengths) != 1:
            return None, None, "different deposited chain lengths within this entry"
        length = next(iter(lengths))
        return n, (method, length), f"{n}/{length} deposited residues modeled on one matched chain"
    nums = resolution_values(record)
    if len(nums) != 1:
        return None, None, "no single reported resolution"
    return -nums[0], method, f"{nums[0]:.2f} A ({method})"


def compare_catalog(rows, mode):
    invs = {entry: inventory(entry, record, matched) for entry, record, matched in rows}
    coverage = {}
    if mode == "more-protein":
        keys = [entry.lower() for entry, record, _ in rows
                if invs[entry] and entry_method(record) in COMPARABLE_METHODS]
        for i, batch in enumerate(chunked(keys), 1):
            print(f"Checking modeled coverage: batch {i} of {(len(keys) + METADATA_BATCH - 1) // METADATA_BATCH}...",
                  end="\r", flush=True)
            try:
                data = obj(post_data(COVERAGE_BATCH_URL, ",".join(batch).encode("ascii"), "text/plain"))
                coverage.update({key: data[key] for key in batch if key in data})
            except RateLimited:
                raise
            except ApiError:
                pass  # Entries missing coverage get an explicit reason below.
        if keys:
            print(" " * 74, end="\r", flush=True)
    groups, excluded = {}, Counter()
    for i, (entry, record, _) in enumerate(rows, 1):
        score, scope, note = browsing_metric(entry, record, invs[entry], mode, coverage)
        if score is None:
            excluded[note] += 1
        else:
            groups.setdefault(scope, []).append((i, entry, score, note))
    return groups, excluded


def print_suggestion(mode, comparison, count, complete):
    scope = "all catalog entries" if complete else "all available entries (partial catalog)"
    print(f"\nBROWSE SUGGESTION | {scope}, not the current page")
    rules = {
        None: "Finer reported resolution within one experiment type (within 0.10 A is close).",
        "more-protein": "More modeled residues on one matched chain (within 1 residue is close).",
        "other-chains": "More other deposited human protein chains.",
    }
    print("Rule: " + rules[mode])
    if mode == "more-protein":
        print("Compared only at the same deposited length and within the same method.")
        print("This is not full-protein sequence coverage; deposited chains can be fragments.")
    elif mode == "other-chains":
        print("Extra copies do not establish a biological assembly.")
    groups, excluded = comparison
    total = sum(map(len, groups.values()))
    print(f"Assessed {count} verified catalog entries: {total} compared, {count - total} excluded by this rule.")
    for reason, n in excluded.most_common():
        print(f"  {n}: {reason}")
    if not complete:
        print("No catalog-wide pick: retrieval or verification was incomplete.")
    if not groups:
        print("No comparable measurements for this rule.")
        return
    if len(groups) > 1:
        print("No single pick across incompatible groups. Results by group:")
    if complete and len(groups) == 1 and total < count:
        print("A suggestion applies only to entries with comparable metadata.")
    margin = 0.100000001 if mode is None else (1 if mode == "more-protein" else 0)
    for scope, group in sorted(groups.items(), key=lambda x: str(x[0])):
        best = max(row[2] for row in group)
        leaders = [row for row in group if best - row[2] <= margin]
        scope_text = f"{scope[0]}, {scope[1]} residues" if isinstance(scope, tuple) else (scope or "human protein chains")
        scope_label = f"{scope_text}, {len(group)} compared"
        if len(leaders) == 1:
            i, entry, _, why = leaders[0]
            if not complete:
                title = "Provisional leader"
            elif len(group) == 1:
                title = "Only comparable entry"
            elif len(groups) == 1:
                title = "Suggested first for browsing"
            else:
                title = "Group leader"
            print(f"{title}: #{i} {entry}, {why}.")
            print(f"  {scope_label}.")
        else:
            print(f"No single pick: {len(leaders)} tie or are close.")
            print(f"  {scope_label}.")
            for i, entry, _, note in leaders[:3]:
                print(f"  #{i} {entry}: {note}")
            if len(leaders) > 3:
                print(f"  + {len(leaders) - 3} more in this group.")


def shorten(value, width):
    return value if len(value) <= width else value[:width - 3] + "..."


def print_page(rows, page):
    start, total = page * DISPLAY_ROWS, len(rows)
    stop = min(start + DISPLAY_ROWS, total)
    pages = (total + DISPLAY_ROWS - 1) // DISPLAY_ROWS
    print(f"\nSTRUCTURES | page {page + 1}/{pages} | rows {start + 1}-{stop} of {total}")
    print(f"{'#':>5}  {'PDB ID':<12}  {'Method':<22}  {'Res. (A)':<12}  Released")
    print("-" * 70)
    for i, (entry, record, _) in enumerate(rows[start:stop], start + 1):
        values = resolution_values(record)
        resolution = ", ".join(f"{n:.2f}" for n in values) or "-"
        print(f"{i:>5}  {entry:<12}  {shorten(entry_method(record), 22):<22}  "
              f"{shorten(resolution, 12):<12}  {entry_date(record)}")


def show_details(rows, number, online):
    entry, metadata, matched = rows[number - 1]
    print(f"\nStructure #{number}")
    record = None
    if online:
        try:
            record = fetch_entry(entry)
        except RateLimited:
            raise
        except ApiError:
            pass
    if record is not None:
        show_entry_details(entry, record, list(matched.values()))
    else:
        print("Full details unavailable; showing saved catalog metadata only.")
        print(f"PDB {entry} | {entry_method(metadata)} | Released {entry_date(metadata)}")
        values = resolution_values(metadata)
        print("Reported resolution: " + (", ".join(f"{n:.2f} A" for n in values) or MISSING))
        chains = sorted({c for row in matched.values() for c in row['chains'].split(', ') if c != MISSING})
        print("Matched chain IDs: " + (", ".join(chains) or MISSING))


def browse(rows, detail_pick, mode, complete, limited, can_compare):
    if not rows:
        print("No verified structure rows to display.")
        return
    page, cache = 0, {}
    pages = (len(rows) + DISPLAY_ROWS - 1) // DISPLAY_ROWS
    if detail_pick is not None and not 1 <= detail_pick <= len(rows):
        print(f"--details {detail_pick} is out of range (1-{len(rows)}).")
        return
    if detail_pick is not None:
        page = (detail_pick - 1) // DISPLAY_ROWS
    show_comparison = True
    while True:
        if show_comparison and can_compare and not limited:
            try:
                if mode not in cache:
                    cache[mode] = compare_catalog(rows, mode)
                print_suggestion(mode, cache[mode], len(rows), complete)
            except RateLimited as exc:
                limited = True
                print(f"Comparison stopped: {exc}. The saved catalog is still available offline.")
        elif show_comparison and limited:
            print("Comparison skipped because a source rate-limited the run.")
        print_page(rows, page)
        show_comparison = False
        if detail_pick is not None:
            show_details(rows, detail_pick, not limited)
            return
        if not sys.stdin.isatty():
            print("Use an interactive prompt for every page, or add --details N for any structure number.")
            return
        print("\nN next  |  P previous  |  G go to page  |  # structure details  |  Q quit")
        if can_compare and not limited:
            print("R resolution  |  M more modeled protein  |  C more other chains")
        choice = input("Choose: ").strip().lower()
        if choice in ("", "q"):
            return
        if choice == "n":
            page = min(page + 1, pages - 1)
        elif choice == "p":
            page = max(page - 1, 0)
        elif choice == "g":
            text = input(f"Page (1-{pages}): ").strip()
            if re.fullmatch(r"[0-9]{1,6}", text) and 1 <= int(text) <= pages:
                page = int(text) - 1
            else:
                print("No such page.")
        elif choice in ("r", "m", "c") and can_compare and not limited:
            mode = {"r": None, "m": "more-protein", "c": "other-chains"}[choice]
            show_comparison = True
        elif re.fullmatch(r"[0-9]{1,6}", choice) and 1 <= int(choice) <= len(rows):
            detail = int(choice)
            page = (detail - 1) // DISPLAY_ROWS
            show_details(rows, detail, not limited)
            if input("\nEnter to return to the list, Q to quit: ").strip().lower() == "q":
                return
        else:
            print("Choose a command or a valid structure number.")


def show_protein(name, group, detail_pick, mode):
    desc, org = label(group)
    print(f"\nPROTEIN | {desc} ({org})")
    accession = group["uniprot"]
    if not accession or not ACCESSION.fullmatch(accession):
        print("No single supported UniProt accession. Showing verified name hits only, not a full catalog.")
        rows = []
        for entry in sorted(group["entries"]):
            try:
                record = fetch_entry(entry)
            except RateLimited:
                raise
            except ApiError:
                record = None
            rows.append((entry, record or {}, group["entities"][entry]))
        browse(rows, detail_pick, mode, False, False, False)
        return
    print(f"UniProt: {accession}. Fetching all exact experimental RCSB matches...", flush=True)
    hits, expected, issue, rate = collect_catalog(accession)
    entity_hits = sum(map(len, hits.values()))
    # A UniProt-only identity can legitimately have zero exact PDB hits.
    if not hits and not issue and group["entries"]:
        issue = "the exact-accession query returned no IDs despite the name-pass mapping"
    if not hits and not issue:
        print("No exact RCSB experimental protein hits under this accession. "
              "That does not rule out unmapped records.")
        return
    if issue:
        print(f"INCOMPLETE SEARCH: {issue}.")
    else:
        print(f"Search pagination finished: {entity_hits}/{expected} polymer-entity hits, "
              f"{len(hits)} unique PDB IDs before source verification.")
    if rate:
        print("Could not verify the partial IDs before the source asked us to slow down.")
        return
    rows, missing, excluded, limited = load_catalog(hits, accession)
    complete = not (issue or missing or limited)
    if limited:
        print(f"INCOMPLETE VERIFICATION: {limited}.")
    if missing:
        print(f"INCOMPLETE VERIFICATION: {missing} entity hit(s) could not be confirmed in the entry metadata.")
    if excluded:
        print(f"Excluded {excluded} nonhuman or mixed-origin entity hit(s).")
    print(f"{'Exact-accession catalog' if complete else 'Verified partial catalog'}: "
          f"{len(rows)} distinct structure(s). Unmapped entries are outside scope.")
    browse(rows, detail_pick, mode, complete, bool(limited), True)


def parse_args(argv):
    """Split protein-name words from the optional numbered choices."""
    selections = {}
    words = []
    i = 0
    while i < len(argv):
        if argv[i] in ("--pick", "--details"):
            flag = argv[i]
            if (flag in selections or i + 1 >= len(argv)
                    or not re.fullmatch(r"[0-9]{1,6}", argv[i + 1])):
                print(f"Usage of {flag}: a list number, e.g. {flag} 2")
                sys.exit(2)
            selections[flag] = int(argv[i + 1])
            i += 2
        elif argv[i] == "--prefer":
            if "--prefer" in selections or i + 1 >= len(argv) or argv[i + 1] not in PREF_CHOICES:
                sys.exit("Use --prefer more-protein or --prefer other-chains.")
            selections["--prefer"] = argv[i + 1]
            i += 2
        elif argv[i].startswith("--"):
            sys.exit("Unknown option. Run with --help for usage.")
        else:
            words.append(argv[i])
            i += 1
    return (" ".join(words).strip(), selections.get("--pick"),
            selections.get("--details"), selections.get("--prefer"))


def choose_interactively(matches, what="protein you mean", empty="cancel"):
    """Terminal prompt for the ambiguous list. Returns the chosen index or None.
    In a non-interactive run (piped stdin) it chooses nothing, safely."""
    if not sys.stdin.isatty():
        print("(Non-interactive run, so I am not choosing for you. Re-run in a")
        print(" terminal to pick by number, or add --pick N, e.g. --pick 1.)")
        return None
    try:
        raw = input(f"Type the number of the {what} (1-{len(matches)}), or Enter to {empty}: ").strip()
    except (EOFError, KeyboardInterrupt):
        print()
        return None
    if not raw:
        print("Cancelled; nothing selected.")
        return None
    if re.fullmatch(r"[0-9]{1,6}", raw) and 1 <= int(raw) <= len(matches):
        return int(raw) - 1
    print("That is not one of the numbers; nothing selected.")
    return None


def discover(name, post=None, page_size=SEARCH_ROWS, batch_size=IDENTITY_BATCH,
             max_total=NAME_MAX_HITS, progress=None):
    """Complete name-identity phase. Returns a dict; never claims completeness
    unless every name page and every identity batch was confirmed."""
    ordered, total, issue, rate = collect_name_hits(name, post, page_size, max_total)
    res = {"total": total, "fetched": len(ordered), "issue": issue, "rate": rate,
           "groups": {}, "loaded": 0, "unconfirmed": 0, "excluded": 0,
           "stopped": None, "ceiling": bool(issue and total and total > max_total)}
    if rate or res["ceiling"] or not ordered:
        return res
    fails = 0
    for i in range(0, len(ordered), batch_size):
        batch = [(e, n) for _, e, n in ordered[i:i + batch_size]]
        if progress:
            progress(min(i + batch_size, len(ordered)), len(ordered))
        try:
            infos = fetch_identities(batch, post)
            fails = 0
        except RateLimited as exc:
            res["rate"] = True
            res["stopped"] = clean(str(exc))
            return res
        except (ApiError, TypeError, AttributeError, KeyError):
            infos = {}
            fails += 1
            if fails >= 3:
                res["stopped"] = "the RCSB metadata service failed repeatedly"
                res["unconfirmed"] += len(ordered) - i
                return res
        for entry, entity in batch:
            info = infos.get(f"{entry}_{entity}")
            if info is None:
                res["unconfirmed"] += 1
                continue
            if info is False:
                res["excluded"] += 1
                continue
            res["loaded"] += 1
            key = info["uniprot"] or f"unmapped:{norm(info['desc'])}"
            g = res["groups"].setdefault(key, {
                "descs": Counter(), "organisms": Counter(), "entries": [],
                "best": 0.0, "genes": set(), "uniprot": info["uniprot"], "entities": {},
            })
            g["descs"][info["desc"]] += 1
            if info["organism"]:
                g["organisms"][info["organism"]] += 1
            if entry not in g["entries"]:
                g["entries"].append(entry)
            g["entities"].setdefault(entry, {})[entity] = info
            g["genes"].update(info["genes"])
    return res


def main():
    if len(sys.argv) < 2 or sys.argv[1:] == ["--help"]:
        print(__doc__)
        return
    name, pick, detail_pick, mode = parse_args(sys.argv[1:])
    if not name:
        print(__doc__)
        return
    print(f'Checking reviewed human UniProt protein and gene names for "{clean(name)}"...', flush=True)
    try:
        alias = resolve_uniprot_name(name)
    except RateLimited:
        raise
    except ApiError as exc:
        alias = {"candidates": [], "total": None, "issue": f"unavailable ({clean(str(exc))})"}
    count_alias = len(alias["candidates"])
    print(f"UniProt name/alias discovery: {count_alias} reviewed human record(s) verified.")
    if alias["issue"]:
        print(f"INCOMPLETE UNIPROT SEARCH: {alias['issue']}.")

    print(f'Searching RCSB PDB for: "{clean(name)}" (human experimental protein hits) ...', flush=True)

    def progress(done, of):
        print(f"Reading identities: {done}/{of}...", end="\r", flush=True)

    res = discover(name, progress=progress)
    print(" " * 60, end="\r")
    if res["rate"]:
        print(f"Lookup stopped: {res['issue'] or res['stopped']}. No conclusion about matches.")
        return
    total = res["total"] if res["total"] is not None else "unknown"
    print(f"RCSB name discovery: {res['fetched']} of {total} polymer-entity hits retrieved; "
          f"{res['loaded']} confirmed human protein records.")
    if res["excluded"]:
        print(f"Excluded {res['excluded']} record(s) without an exclusively human protein source.")
    issues = [i for i in (res["issue"], res["stopped"]) if i]
    if res["unconfirmed"]:
        issues.append(f"{res['unconfirmed']} retrieved hit(s) could not be confirmed from RCSB metadata")
    if issues:
        print("INCOMPLETE RCSB NAME SEARCH: " + "; ".join(issues) + ".")
    incomplete = bool(issues or alias["issue"])

    matches = {k: g for k, g in res["groups"].items()
               if name_matches(name, g["descs"].keys(), g["genes"])}
    for cand in alias["candidates"]:
        key = cand["accession"]
        # Reuse verified RCSB records even if their deposited name didn't match.
        group = res["groups"].get(key)
        if group is None:
            group = {"descs": Counter({cand["name"]: 1}),
                     "organisms": Counter({"Homo sapiens": 1}),
                     "entries": [], "uniprot": key, "entities": {}, "genes": set()}
        group["uniprot_name_match"] = True
        group["genes"].update(cand["genes"])
        matches[key] = group

    if not matches:
        if incomplete:
            print("No candidate verified in the available results. The search was incomplete; "
                  "no conclusion about matches.")
        else:
            print("No name match in the searched RCSB records or reviewed human UniProt name index. "
                  "This does not prove the protein has no PDB record.")
        print("Try a more specific protein or gene name, or check the spelling.")
        return

    ordered = sorted(matches.items(), key=lambda kv: (-len(kv[1]["entries"]), kv[0]))
    print(f"\n{len(ordered)} candidate(s) in the searched sources"
          f'{" (incomplete list; cannot infer uniqueness)" if incomplete else ""}:')
    for i, (_, group) in enumerate(ordered, 1):
        desc, org = label(group)
        mapping = group["uniprot"] or "no unique UniProt mapping"
        genes = ", ".join(sorted(group["genes"]))
        source = "; reviewed UniProt name/gene match" if group.get("uniprot_name_match") else ""
        print(f"  {i}. {desc} ({org}) [{mapping}{', gene(s) ' + genes if genes else ''}]{source}")

    if pick is not None:
        if not 1 <= pick <= len(ordered):
            print(f"--pick {pick} is out of range (1-{len(ordered)}); nothing selected.")
            return
        chosen = pick - 1
    elif len(ordered) == 1 and not incomplete and ordered[0][1]["uniprot"]:
        chosen = 0
    else:
        if incomplete:
            print("The name search was incomplete. Nothing is selected automatically.")
        chosen = choose_interactively(ordered)
        if chosen is None:
            return
    group = ordered[chosen][1]
    if group.get("uniprot_name_match"):
        print(f"Identity source: https://www.uniprot.org/uniprotkb/{group['uniprot']}/entry")
    show_protein(name, group, detail_pick, mode)


if __name__ == "__main__":
    try:
        main()
    except RateLimited as exc:
        print(f"\nStopped: {exc}. No further requests were made in this run.")
    except (EOFError, KeyboardInterrupt):
        print("\nFinished.")
