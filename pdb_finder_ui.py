#!/usr/bin/env python3
"""
pdb_finder_ui.py - local browser interface for pdb_lookup.py.

Windows (Miniforge Prompt, in Protein-Finder, beside pdb_lookup.py):
    python pdb_finder_ui.py

Then open the printed address (http://127.0.0.1:PORT) in your browser. The
page talks only to this local server; the server only accepts loopback
connections. Searching and browsing use exactly the discovery, verification
and comparison code of pdb_lookup.py - nothing here changes what v6
finds, verifies or suggests. Press Ctrl+C in the prompt to stop, or use the
Stop button in the page.
"""

import base64
import hashlib
import json
import secrets
import re
import sys
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

try:
    import pdb_lookup as v6
except ImportError:
    sys.exit("pdb_lookup.py must sit in the same folder as this file.")

HOST = "127.0.0.1"
MAX_NAME = 120
LOCK = threading.Lock()
STATE = {"search_id": None, "catalog_id": None, "ordered": None, "catalog": None}


class ApiFailure(Exception):
    def __init__(self, status, kind, message):
        super().__init__(message)
        self.status = status
        self.kind = kind
        self.message = message


def fail_rate(exc):
    raise ApiFailure(429, "rate_limited",
                     "A source asked us to slow down (" + v6.clean(str(exc)) + "). "
                     "Wait before starting a new search.")


def do_search(name):
    """Mirror v6.main() name discovery: UniProt names merged with RCSB hits."""
    name = " ".join(name.split())
    if not name or len(name) > MAX_NAME:
        raise ApiFailure(400, "bad_request", "Type a protein or gene name (up to 120 characters).")
    STATE.update(search_id=None, catalog_id=None, ordered=None, catalog=None)
    try:
        alias = v6.resolve_uniprot_name(name)
    except v6.RateLimited as exc:
        fail_rate(exc)
    except v6.ApiError as exc:
        alias = {"candidates": [], "total": None, "issue": "unavailable (" + v6.clean(str(exc)) + ")"}
    try:
        res = v6.discover(name)
    except v6.RateLimited as exc:
        fail_rate(exc)
    if res["rate"]:
        raise ApiFailure(429, "rate_limited",
                         "Lookup stopped: " + (res["issue"] or res["stopped"] or "rate limited")
                         + ". No conclusion about matches.")
    issues = [i for i in (res["issue"], res["stopped"]) if i]
    if res["unconfirmed"]:
        issues.append("%d retrieved hit(s) could not be confirmed from RCSB metadata" % res["unconfirmed"])
    incomplete = bool(issues or alias["issue"])
    matches = {k: g for k, g in res["groups"].items()
               if v6.name_matches(name, g["descs"].keys(), g["genes"])}
    for cand in alias["candidates"]:
        key = cand["accession"]
        group = res["groups"].get(key)
        if group is None:
            from collections import Counter
            group = {"descs": Counter({cand["name"]: 1}),
                     "organisms": Counter({"Homo sapiens": 1}),
                     "entries": [], "uniprot": key, "entities": {}, "genes": set()}
        group["uniprot_name_match"] = True
        group["genes"].update(cand["genes"])
        matches[key] = group
    ordered = sorted(matches.items(), key=lambda kv: (-len(kv[1]["entries"]), kv[0]))
    candidates = []
    for i, (_, group) in enumerate(ordered, 1):
        desc, org = v6.label(group)
        candidates.append({
            "n": i,
            "desc": desc,
            "org": org,
            "accession": group["uniprot"] or "",
            "genes": sorted(group["genes"]),
            "name_hits": len(group["entries"]),
            "uniprot_name_match": bool(group.get("uniprot_name_match")),
        })
    STATE["search_id"] = secrets.token_urlsafe(16)
    STATE["ordered"] = ordered
    STATE["group"] = None
    STATE["catalog"] = None
    auto = None
    if len(ordered) == 1 and not incomplete and ordered[0][1]["uniprot"]:
        auto = 1
    out = {
        "query": name,
        "search_id": STATE["search_id"],
        "candidates": candidates,
        "incomplete": incomplete,
        "uniprot_issue": alias["issue"],
        "rcsb_issues": issues,
        "rcsb_retrieved": res["fetched"],
        "rcsb_total": res["total"],
        "rcsb_confirmed": res["loaded"],
        "rcsb_excluded": res["excluded"],
        "alias_count": len(alias["candidates"]),
        "auto_select": auto,
    }
    if not candidates:
        out["empty_message"] = (
            "No candidate verified in the available results. The search was incomplete; "
            "no conclusion about matches." if incomplete else
            "No name match in the searched RCSB records or reviewed human UniProt name index. "
            "This does not prove the protein has no PDB record.")
    return out


def do_select(index):
    """Mirror v6.show_protein(): exact-accession catalog or name-hits only."""
    ordered = STATE.get("ordered")
    if not ordered:
        raise ApiFailure(400, "bad_request", "Search for a protein first.")
    if not 1 <= index <= len(ordered):
        raise ApiFailure(400, "bad_request",
                         "Candidate %d is out of range (1-%d); nothing selected." % (index, len(ordered)))
    group = ordered[index - 1][1]
    STATE.update(catalog=None, catalog_id=None)
    desc, org = v6.label(group)
    accession = group["uniprot"]
    protein = {"desc": desc, "org": org, "accession": accession or "",
               "uniprot_url": ("https://www.uniprot.org/uniprotkb/" + accession + "/entry")
               if accession and v6.ACCESSION.fullmatch(accession) else ""}
    if not accession or not v6.ACCESSION.fullmatch(accession):
        rows = []
        try:
            for entry in sorted(group["entries"]):
                try:
                    record = v6.fetch_entry(entry)
                except v6.RateLimited:
                    raise
                except v6.ApiError:
                    record = None
                rows.append((entry, record or {}, group["entities"][entry]))
        except v6.RateLimited as exc:
            fail_rate(exc)
        STATE["catalog"] = {"rows": rows, "complete": False, "limited": False,
                            "can_compare": False, "matched_only": True}
        return {"protein": protein, "name_hits_only": True,
                "note": "No single supported UniProt accession. Showing verified name hits "
                        "only, not a full catalog.",
                "catalog": {"rows": [row_view(i, r) for i, r in enumerate(rows, 1)],
                            "total": len(rows), "complete": False, "can_compare": False}}
    try:
        hits, expected, issue, rate = v6.collect_catalog(accession)
    except v6.RateLimited as exc:
        fail_rate(exc)
    entity_hits = sum(map(len, hits.values()))
    if not hits and not issue and group["entries"]:
        issue = "the exact-accession query returned no IDs despite the name-pass mapping"
    if not hits and not issue:
        STATE["catalog"] = {"rows": [], "complete": True, "limited": False,
                            "can_compare": True, "matched_only": False}
        return {"protein": protein, "name_hits_only": False,
                "note": "No exact RCSB experimental protein hits under this accession. "
                        "That does not rule out unmapped records.",
                "catalog": {"rows": [], "total": 0, "complete": True, "can_compare": True}}
    if rate:
        raise ApiFailure(429, "rate_limited",
                         "Could not verify the partial IDs before the source asked us to slow down.")
    try:
        rows, missing, excluded, limited = v6.load_catalog(hits, accession)
    except v6.RateLimited as exc:
        fail_rate(exc)
    complete = not (issue or missing or limited)
    STATE["catalog"] = {"rows": rows, "complete": complete, "limited": bool(limited),
                        "can_compare": True, "matched_only": False, "compare_cache": {}}
    return {
        "protein": protein,
        "name_hits_only": False,
        "identity_source": ("https://www.uniprot.org/uniprotkb/" + accession + "/entry")
        if group.get("uniprot_name_match") else "",
        "catalog": {
            "rows": [row_view(i, r) for i, r in enumerate(rows, 1)],
            "total": len(rows),
            "complete": complete,
            "entity_hits": entity_hits,
            "expected": expected,
            "issue": issue,
            "missing": missing,
            "excluded_nonhuman": excluded,
            "limited": limited,
            "can_compare": True,
        },
    }


def row_view(i, row):
    entry, record, _ = row
    values = v6.resolution_values(record)
    return {
        "n": i,
        "entry": entry,
        "method": v6.entry_method(record),
        "resolution": ", ".join("%.2f" % n for n in values) or "-",
        "released": v6.entry_date(record),
        "url": "https://www.rcsb.org/structure/" + entry,
    }


def do_compare(mode):
    """Mirror v6.compare_catalog + print_suggestion, as structured data."""
    cat = STATE.get("catalog")
    if not cat or not cat.get("can_compare"):
        raise ApiFailure(400, "bad_request", "Load a structure catalog first.")
    if cat.get("limited"):
        raise ApiFailure(429, "rate_limited",
                         "Comparison skipped because a source rate-limited the run. "
                         "The saved catalog is still available below.")
    mode_key = {"resolution": None, "more-protein": "more-protein", "other-chains": "other-chains"}.get(mode)
    if mode not in ("resolution", "more-protein", "other-chains"):
        raise ApiFailure(400, "bad_request", "Unknown comparison rule.")
    rows = cat["rows"]
    cache = cat.setdefault("compare_cache", {})
    try:
        if mode not in cache:
            cache[mode] = v6.compare_catalog(rows, mode_key)
        groups, excluded = cache[mode]
    except v6.RateLimited as exc:
        cat["limited"] = True
        fail_rate(exc)
    count = len(rows)
    complete = cat["complete"]
    rules = {
        "resolution": "Finer reported resolution within one experiment type (within 0.10 A is close).",
        "more-protein": "More modeled residues on one matched chain (within 1 residue is close).",
        "other-chains": "More other deposited human protein chains.",
    }
    notes = []
    if mode == "more-protein":
        notes.append("Compared only at the same deposited length and within the same method.")
        notes.append("This is not full-protein sequence coverage; deposited chains can be fragments.")
    elif mode == "other-chains":
        notes.append("Extra copies do not establish a biological assembly.")
    total = sum(map(len, groups.values()))
    out_groups = []
    margin = 0.100000001 if mode == "resolution" else (1 if mode == "more-protein" else 0)
    for scope, group in sorted(groups.items(), key=lambda x: str(x[0])):
        best = max(row[2] for row in group)
        leaders = [row for row in group if best - row[2] <= margin]
        scope_text = ("%s, %s residues" % scope) if isinstance(scope, tuple) else (scope or "human protein chains")
        scope_label = "%s, %d compared" % (scope_text, len(group))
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
            out_groups.append({"scope_label": scope_label, "tie": False, "title": title,
                               "leaders": [{"n": i, "entry": entry, "why": why}]})
        else:
            out_groups.append({"scope_label": scope_label, "tie": True,
                               "title": "No single pick: %d tie or are close." % len(leaders),
                               "leaders": [{"n": i, "entry": entry, "why": why}
                                           for i, entry, _, why in leaders[:3]],
                               "more": max(0, len(leaders) - 3)})
    if not complete:
        notes.append("No catalog-wide pick: retrieval or verification was incomplete.")
    if not groups:
        notes.append("No comparable measurements for this rule.")
    if len(groups) > 1:
        notes.append("No single pick across incompatible groups. Results by group:")
    if complete and len(groups) == 1 and total < count:
        notes.append("A suggestion applies only to entries with comparable metadata.")
    return {
        "mode": mode,
        "scope": "all catalog entries" if complete else "all available entries (partial catalog)",
        "rule": rules[mode],
        "notes": notes,
        "assessed": count,
        "compared": total,
        "excluded_count": count - total,
        "excluded_reasons": [{"reason": reason, "count": n} for reason, n in excluded.most_common()],
        "complete": complete,
        "groups": out_groups,
    }


def do_details(number):
    """Mirror v6.show_details + show_entry_details, as structured data."""
    cat = STATE.get("catalog")
    if not cat or not cat["rows"]:
        raise ApiFailure(400, "bad_request", "Load a structure catalog first.")
    rows = cat["rows"]
    if not 1 <= number <= len(rows):
        raise ApiFailure(400, "bad_request",
                         "Structure %d is out of range (1-%d)." % (number, len(rows)))
    entry, metadata, matched = rows[number - 1]
    record = None
    online = not cat.get("limited")
    if online:
        try:
            record = v6.fetch_entry(entry)
        except v6.RateLimited:
            cat["limited"] = True
        except v6.ApiError:
            record = None
    if record is None:
        values = v6.resolution_values(metadata)
        chains = sorted({c for row in matched.values() for c in row["chains"].split(", ") if c != v6.MISSING})
        return {"n": number, "entry": entry, "partial": True,
                "note": ("A source asked us to slow down. Showing saved catalog metadata only."
                         if cat.get("limited") else
                         "Full details unavailable; showing saved catalog metadata only."),
                "method": v6.entry_method(metadata), "released": v6.entry_date(metadata),
                "resolution": ", ".join("%.2f A" % n for n in values) or v6.MISSING,
                "chains": ", ".join(chains) or v6.MISSING,
                "url": "https://www.rcsb.org/structure/" + entry}
    info = v6.obj(record.get("rcsb_entry_info"))
    values = [format(n, ".2f") for n in v6.items(info.get("resolution_combined"))
              if type(n) in (int, float) and 0 < n < 10000]
    entities = list(matched.values())
    chains = sorted({c for e in entities for c in e["chains"].split(", ") if c != v6.MISSING})
    chain_text = ", ".join(chains) or v6.MISSING
    if chains and any(e["chains"] == v6.MISSING for e in entities):
        chain_text += " (some IDs not reported)"
    try:
        waters = v6.water_count(entry, record)
    except v6.RateLimited:
        cat["limited"] = True
        waters = "not checked: PDBe asked us to slow down"
    except v6.ApiError as e:
        waters = "could not verify from PDBe (%s)" % e
    growth = any(isinstance(row, dict) and bool(row)
                 for row in v6.items(record.get("exptl_crystal_grow")))
    return {
        "n": number, "entry": entry, "partial": False,
        "method": v6.entry_method(record),
        "released": v6.entry_date(record),
        "resolution": ", ".join(values) + " angstrom" if values else v6.MISSING,
        "chains": chain_text,
        "counts": [
            ["Polymer chains in whole entry", v6.count(info.get("deposited_polymer_entity_instance_count"))],
            ["Modeled polymer residues in whole entry", v6.count(info.get("deposited_modeled_polymer_monomer_count"))],
            ["Deposited polymer residues in whole entry", v6.count(info.get("deposited_polymer_monomer_count"))],
            ["Non-water non-polymer component types (RCSB)", v6.count(info.get("nonpolymer_entity_count"))],
            ["Non-water non-polymer component copies (RCSB)", v6.count(info.get("deposited_nonpolymer_entity_instance_count"))],
            ["Modeled water copies (PDBe)", waters],
        ],
        "disclaimers": ["Component counts do not establish binding or biological roles.",
                        "'Not reported' is a missing field, not proof of absence."],
        "crystal_growth": "reported by depositors" if growth else v6.MISSING,
        "url": "https://www.rcsb.org/structure/" + entry,
    }


def dispatch(path, payload):
    def field(key, kind):
        value = payload.get(key)
        if type(value) is not kind:
            raise ApiFailure(400, "bad_request", "Invalid request field.")
        return value

    def require_current(key):
        if not STATE.get(key) or field(key, str) != STATE[key]:
            raise ApiFailure(409, "stale", "Another search or selection replaced this view. Search again in this tab.")

    if path == "/api/search":
        return do_search(field("name", str))
    if path == "/api/select":
        require_current("search_id")
        result = do_select(field("index", int))
        STATE["catalog_id"] = secrets.token_urlsafe(16)
        result["catalog_id"] = STATE["catalog_id"]
        return result
    if path == "/api/compare":
        require_current("catalog_id")
        return do_compare(field("mode", str))
    if path == "/api/details":
        require_current("catalog_id")
        return do_details(field("n", int))
    raise ApiFailure(404, "bad_request", "Unknown request.")


PAGE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Protein Finder</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<style>
  :root { color-scheme: light; }
  * { box-sizing: border-box; }
  body { font-family: "Segoe UI", Arial, sans-serif; margin: 0; background: #f4f6f8; color: #1c2733; }
  header { background: #14324f; color: #fff; padding: 18px 24px; }
  header h1 { margin: 0; font-size: 20px; }
  header p { margin: 4px 0 0; font-size: 13px; color: #c7d6e5; }
  main { max-width: 980px; margin: 0 auto; padding: 20px 16px 60px; }
  .card { background: #fff; border: 1px solid #dde4ea; border-radius: 8px; padding: 16px 18px; margin-bottom: 16px; }
  .searchrow { display: flex; gap: 8px; flex-wrap: wrap; }
  input[type=text] { flex: 1; min-width: 220px; padding: 10px 12px; font-size: 15px; border: 1px solid #b9c6d2; border-radius: 6px; }
  button { background: #14324f; color: #fff; border: 0; border-radius: 6px; padding: 10px 16px; font-size: 14px; cursor: pointer; }
  button:disabled { background: #9fb0c0; cursor: default; }
  button.ghost { background: #eef2f6; color: #14324f; border: 1px solid #b9c6d2; }
  button.mode { background: #eef2f6; color: #14324f; border: 1px solid #b9c6d2; }
  button.mode.active { background: #14324f; color: #fff; }
  .hint { font-size: 13px; color: #5c6b7a; margin-top: 8px; }
  .banner { border-radius: 6px; padding: 10px 12px; font-size: 13px; margin: 10px 0; }
  .warn { background: #fff4e0; border: 1px solid #e8c477; color: #6b4e12; }
  .err { background: #fdeaea; border: 1px solid #e3a3a3; color: #7a2222; }
  .ok { background: #e9f6ec; border: 1px solid #a5d6b2; color: #1f5c31; }
  .cand { display:block; text-align:left; width:100%; background:white; color:#1c2733; border: 1px solid #cdd8e2; border-radius: 6px; padding: 10px 12px; margin: 8px 0; cursor: pointer; }
  .cand:hover { background: #f0f5fa; }
  .cand .t { font-weight: 600; }
  .cand .s { font-size: 13px; color: #5c6b7a; margin-top: 2px; }
  table { border-collapse: collapse; width: 100%; font-size: 14px; }
  th, td { text-align: left; padding: 7px 9px; border-bottom: 1px solid #e4eaef; }
  th { background: #f0f4f8; font-size: 12px; text-transform: uppercase; letter-spacing: .4px; color: #4c5c6c; }
  .scrolltable { overflow-x:auto; }
  .card .t { font-weight: 650; }
  .cellbutton { background:none; color:#14568f; padding:3px; text-decoration:underline; font-weight:600; }
  tr.row:hover { background: #f0f5fa; }
  .pager { display: flex; gap: 8px; align-items: center; margin-top: 12px; flex-wrap: wrap; font-size: 14px; }
  .pager input[type=text] { flex: 0 0 64px; min-width: 0; width: 64px; padding: 6px 8px; border: 1px solid #b9c6d2; border-radius: 6px; }
  .card, #details dd { overflow-wrap: anywhere; }
  .muted { color: #5c6b7a; font-size: 13px; }
  .leader { background: #e9f6ec; border: 1px solid #a5d6b2; border-radius: 6px; padding: 10px 12px; margin: 8px 0; }
  .leader .t { font-weight: 600; color: #1f5c31; }
  .reasons { margin: 6px 0 0 18px; font-size: 13px; color: #5c6b7a; }
  .modes { display: flex; gap: 8px; flex-wrap: wrap; margin: 10px 0 4px; }
  dl.det { display: grid; grid-template-columns: 1fr 1fr; gap: 4px 18px; font-size: 14px; margin: 10px 0; }
  dl.det dt { color: #5c6b7a; }
  dl.det dd { margin: 0; }
  .hidden { display: none; }
  a { color: #14568f; }
  .spinner { font-size: 14px; color: #14324f; padding: 8px 0; }
  footer { max-width: 980px; margin: 0 auto; padding: 0 16px 30px; font-size: 12px; color: #7b8a98; }
</style>
</head>
<body>
<header>
  <h1>Protein Finder</h1>
  <p>Local browser interface for pdb_lookup.py &middot; human experimental PDB metadata &middot; running on your own machine</p>
</header>
<main>
  <div class="card">
    <div class="searchrow">
      <input id="name" type="text" aria-label="Protein or gene name" maxlength="120" placeholder="Protein or gene name, e.g. hemoglobin or visfatin" autofocus>
      <button id="go">Search</button>
    </div>
    <div class="hint">Names are checked against reviewed human UniProt protein/gene names and RCSB human experimental protein records.</div>
  </div>

  <div id="status" role="status" aria-live="polite"></div>
  <div id="candidates" class="card hidden"></div>
  <div id="protein" class="card hidden"></div>
  <div id="suggest" class="card hidden"></div>
  <div id="tablewrap" class="card hidden"></div>
  <div id="details" class="card hidden"></div>
</main>
<footer>
  <p>Scope: experimental PDB entries with a human protein match. The name lookup includes the reviewed human UniProt index. This interface only rearranges what pdb_lookup.py verifies; it adds no ranking beyond the stated browsing rules, and it never sends your searches anywhere except the public RCSB, PDBe and UniProt APIs the command-line tool already uses.</p>
  <button id="stop" class="ghost">Stop server</button>
</footer>
<script>
"use strict";
const $ = id => document.getElementById(id);
const statusBox = $("status");

function el(tag, cls, text) {
  const node = document.createElement(tag);
  if (cls) node.className = cls;
  if (text !== undefined) node.textContent = text;
  return node;
}
function clear(node) { while (node.firstChild) node.removeChild(node.firstChild); }
function say(kind, text) {
  clear(statusBox);
  if (!text) return;
  statusBox.appendChild(el("div", "banner " + kind, text));
}
function busy(text) { say("", ""); clear(statusBox); statusBox.appendChild(el("div", "spinner", text)); }
function fail(err) { say("err", (err && err.message) || "Something went wrong."); }

async function api(path, payload) {
  const resp = await fetch(path, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(payload || {})
  });
  let data = null;
  try { data = await resp.json(); } catch (e) { /* fall through */ }
  if (!resp.ok) throw new Error((data && data.message) || ("Request failed (HTTP " + resp.status + ")."));
  return data;
}

let catalogRows = [];
let page = 0;
let searchId, catalogId, working = false;
function lock(on) {
  working = on;
  document.querySelectorAll("#go, .cand, .mode, .cellbutton").forEach(b => { b.disabled = on; });
}
const PER_PAGE = 10;

function linkOut(url, text) {
  const a = el("a", "", text || url);
  a.href = url;
  a.target = "_blank";
  a.rel = "noopener noreferrer";
  return a;
}

async function search() {
  if (working) return;
  const name = $("name").value.trim();
  if (!name) { say("err", "Type a protein or gene name first."); return; }
  ["candidates", "protein", "suggest", "tablewrap", "details"].forEach(id => $(id).classList.add("hidden"));
  busy('Checking reviewed human UniProt names and RCSB records for "' + name + '"... this can take a minute.');
  let res;
  lock(true);
  try { res = await api("/api/search", { name }); } catch (e) { fail(e); }
  finally { lock(false); }
  if (res) showSearch(res);
}

function showSearch(res) {
  searchId = res.search_id;
  clear(statusBox);
  if (res.uniprot_issue) statusBox.appendChild(el("div", "banner warn", "INCOMPLETE UNIPROT SEARCH: " + res.uniprot_issue + "."));
  if (res.rcsb_issues && res.rcsb_issues.length)
    statusBox.appendChild(el("div", "banner warn", "INCOMPLETE RCSB NAME SEARCH: " + res.rcsb_issues.join("; ") + "."));
  const summary = "UniProt: " + res.alias_count + " reviewed human record(s). RCSB: " + res.rcsb_retrieved + " of " +
    (res.rcsb_total === null ? "unknown" : res.rcsb_total) + " name hits retrieved, " + res.rcsb_confirmed +
    " confirmed human protein records" + (res.rcsb_excluded ? ", " + res.rcsb_excluded + " excluded (not exclusively human)" : "") + ".";
  statusBox.appendChild(el("div", "banner ok", summary));
  if (!res.candidates.length) {
    statusBox.appendChild(el("div", "banner " + (res.incomplete ? "warn" : "err"), res.empty_message +
      (res.incomplete ? " Try again when the sources are available." : " Try a more specific protein or gene name, or check the spelling.")));
    return;
  }
  const box = $("candidates");
  clear(box);
  box.classList.remove("hidden");
  box.appendChild(el("div", "t", res.candidates.length + " candidate(s) in the searched sources" +
    (res.incomplete ? " (incomplete list; cannot infer uniqueness)" : "") + ":"));
  if (!res.incomplete && res.candidates.length > 1) box.appendChild(el("div", "hint", "Choose the protein you mean. Nothing is selected automatically."));
  if (res.incomplete) box.appendChild(el("div", "hint", "The name search was incomplete. Nothing is selected automatically - pick the protein you mean."));
  box.classList.toggle("hidden", Boolean(res.auto_select));
  res.candidates.forEach(c => {
    const card = el("button", "cand");
    card.appendChild(el("span", "t", c.n + ". " + c.desc + (c.org ? " (" + c.org + ")" : "")));
    const bits = [];
    bits.push(c.accession ? "UniProt " + c.accession : "no unique UniProt mapping");
    if (c.genes && c.genes.length) bits.push("gene(s) " + c.genes.join(", "));
    if (c.name_hits) bits.push(c.name_hits + " RCSB name hit(s)");
    if (c.uniprot_name_match) bits.push("reviewed UniProt name/gene match");
    card.appendChild(el("br"));
    card.appendChild(el("span", "s", bits.join(" | ")));
    card.addEventListener("click", () => selectCandidate(c.n));
    box.appendChild(card);
  });
  if (res.auto_select) selectCandidate(res.auto_select);
}

async function selectCandidate(index) {
  if (working) return;
  ["protein", "suggest", "tablewrap", "details"].forEach(id => $(id).classList.add("hidden"));
  busy("Verifying the exact-accession catalog... this can take a few minutes for large proteins.");
  let res;
  lock(true);
  try { res = await api("/api/select", { index, search_id: searchId }); } catch (e) { fail(e); }
  finally { lock(false); }
  if (!res) $("candidates").classList.remove("hidden");
  if (res) {
    catalogId = res.catalog_id;
    showCatalog(res);
    if ($("sugbody") && !$("suggest").classList.contains("hidden") && !res.catalog.limited) compare("resolution");
  }
}

function showCatalog(res) {
  clear(statusBox);
  const p = $("protein");
  clear(p);
  p.classList.remove("hidden");
  p.appendChild(el("div", "t", res.protein.desc + (res.protein.org ? " (" + res.protein.org + ")" : "")));
  const line = el("div", "s");
  if (res.protein.uniprot_url) {
    line.appendChild(document.createTextNode("UniProt: " + res.protein.accession + " "));
    line.appendChild(linkOut(res.protein.uniprot_url, "UniProt record"));
  } else {
    line.textContent = "No single supported UniProt accession.";
  }
  p.appendChild(line);
  if (res.identity_source) p.appendChild(el("div", "hint", "Matched by a reviewed UniProt protein or gene name."));
  if (res.note) p.appendChild(el("div", "banner warn", res.note));
  else if (!res.catalog.total) p.appendChild(el("div", "banner warn", "No verified structure rows to display."));

  const cat = res.catalog || { rows: [] };
  catalogRows = cat.rows || [];
  page = 0;

  if (!res.name_hits_only) {
    const c = $("suggest");
    clear(c);
    const summaryBits = [];
    if (cat.issue) summaryBits.push("INCOMPLETE SEARCH: " + cat.issue + ".");
    if (cat.limited) summaryBits.push("INCOMPLETE VERIFICATION: " + cat.limited + ".");
    if (cat.missing) summaryBits.push("INCOMPLETE VERIFICATION: " + cat.missing + " entity hit(s) could not be confirmed in the entry metadata.");
    if (cat.excluded_nonhuman) summaryBits.push("Excluded " + cat.excluded_nonhuman + " nonhuman or mixed-origin entity hit(s).");
    summaryBits.forEach(t => statusBox.appendChild(el("div", "banner warn", t)));
    if (cat.entity_hits !== undefined) {
      statusBox.appendChild(el("div", "banner ok",
        "Search: " + cat.entity_hits + "/" + (cat.expected ?? "unknown") + " polymer-entity hits. " +
        (cat.complete ? "Exact-accession catalog" : "Verified partial catalog") + ": " + cat.total +
        " distinct structure(s). Unmapped entries are outside scope."));
    }
    if (cat.total > 0 && cat.can_compare && !cat.limited) {
      c.classList.remove("hidden");
      c.appendChild(el("div", "t", "Browse suggestion"));
      c.appendChild(el("div", "hint", "The comparison checks the complete retrieved catalog, not the visible page. Pick a rule:"));
      const modes = el("div", "modes");
      [["resolution", "Finer resolution"], ["more-protein", "More modeled protein"], ["other-chains", "More other chains"]].forEach(pair => {
        const b = el("button", "mode", pair[1]);
        b.dataset.mode = pair[0];
        b.addEventListener("click", () => compare(pair[0]));
        modes.appendChild(b);
      });
      c.appendChild(modes);
      c.appendChild(el("div", "", ""));
      c.lastChild.id = "sugbody";
      c.lastChild.setAttribute("aria-live", "polite");
    } else {
      c.classList.add("hidden");
    }
  }
  renderTable();
}

async function compare(mode) {
  if (working) return;
  lock(true);
  document.querySelectorAll("button.mode").forEach(b => {
    b.classList.toggle("active", b.dataset.mode === mode);
    b.setAttribute("aria-pressed", String(b.dataset.mode === mode));
  });
  const body = $("sugbody");
  clear(body);
  body.appendChild(el("div", "spinner", "Comparing the catalog..."));
  try {
    const res = await api("/api/compare", { mode, catalog_id: catalogId });
    showCompare(res);
  } catch (e) {
    clear(body);
    body.appendChild(el("div", "banner err", e.message || "Comparison failed."));
  } finally { lock(false); }
}

function showCompare(res) {
  const body = $("sugbody");
  clear(body);
  body.appendChild(el("div", "muted", "BROWSE SUGGESTION | " + res.scope + ", not the current page"));
  body.appendChild(el("div", "", "Rule: " + res.rule));
  body.appendChild(el("div", "", "Assessed " + res.assessed + " verified catalog entries: " + res.compared +
    " compared, " + res.excluded_count + " excluded by this rule."));
  if (res.excluded_reasons.length) {
    const ul = el("ul", "reasons");
    res.excluded_reasons.forEach(r => ul.appendChild(el("li", "", r.count + ": " + r.reason)));
    body.appendChild(ul);
  }
  res.notes.forEach(n => body.appendChild(el("div", "muted", n)));
  res.groups.forEach(g => {
    const box = el("div", "leader");
    box.appendChild(el("div", "t", g.title));
    g.leaders.forEach(L => {
      const row = el("div");
      const lead = el("button", "cellbutton", "#" + L.n + " " + L.entry);
      lead.addEventListener("click", () => { page = Math.floor((L.n - 1) / PER_PAGE); renderTable(); details(L.n); });
      row.append(lead, " · " + L.why);
      box.appendChild(row);
    });
    if (g.more) box.appendChild(el("div", "muted", "+ " + g.more + " more in this group."));
    box.appendChild(el("div", "muted", g.scope_label));
    body.appendChild(box);
  });
}

function renderTable() {
  const wrap = $("tablewrap");
  clear(wrap);
  if (!catalogRows.length) { wrap.classList.add("hidden"); return; }
  wrap.classList.remove("hidden");
  const pages = Math.ceil(catalogRows.length / PER_PAGE);
  page = Math.min(page, pages - 1);
  const start = page * PER_PAGE;
  const rows = catalogRows.slice(start, start + PER_PAGE);
  wrap.appendChild(el("div", "t", "Structures | page " + (page + 1) + "/" + pages + " | rows " + (start + 1) + "-" + (start + rows.length) + " of " + catalogRows.length));
  const tbl = el("table");
  const head = el("tr");
  ["#", "PDB ID", "Method", "Res. (A)", "Released", "Record"].forEach(h => head.appendChild(el("th", "", h)));
  tbl.appendChild(head);
  rows.forEach(r => {
    const tr = el("tr", "row");
    tr.appendChild(el("td", "", String(r.n)));
    const idCell = el("td");
    const idButton = el("button", "cellbutton", r.entry);
    idButton.disabled = working;
    idButton.addEventListener("click", () => details(r.n));
    idCell.appendChild(idButton);
    tr.appendChild(idCell);
    [r.method, r.resolution, r.released].forEach(v => tr.appendChild(el("td", "", String(v))));
    const td = el("td");
    const record = linkOut(r.url, "PDB");
    record.setAttribute("aria-label", "Open PDB record for " + r.entry + " (new tab)");
    td.appendChild(record);
    tr.appendChild(td);
    tbl.appendChild(tr);
  });
  const scrolltable = el("div", "scrolltable");
  scrolltable.appendChild(tbl);
  wrap.appendChild(scrolltable);
  const pager = el("div", "pager");
  const prev = el("button", "ghost", "Previous");
  prev.disabled = page === 0;
  prev.addEventListener("click", () => { page--; renderTable(); });
  const next = el("button", "ghost", "Next");
  next.disabled = page >= pages - 1;
  next.addEventListener("click", () => { page++; renderTable(); });
  pager.appendChild(prev);
  pager.appendChild(next);
  pager.appendChild(el("span", "", "Page"));
  const jump = document.createElement("input");
  jump.type = "text";
  jump.value = String(page + 1);
  jump.inputMode = "numeric";
  jump.setAttribute("aria-label", "Go to page");
  jump.addEventListener("keydown", ev => {
    if (ev.key === "Enter") {
      const n = Number(jump.value);
      if (/^\d+$/.test(jump.value) && n >= 1 && n <= pages) { page = n - 1; renderTable(); }
      else { jump.setCustomValidity("Enter a page from 1 to " + pages + "."); jump.reportValidity(); }
    }
  });
  jump.addEventListener("input", () => jump.setCustomValidity(""));
  pager.appendChild(jump);
  pager.appendChild(el("span", "", "of " + pages + " · Select a PDB ID for details"));
  wrap.appendChild(pager);
}

async function details(n) {
  if (working) return;
  lock(true);
  const box = $("details");
  box.classList.remove("hidden");
  clear(box);
  box.appendChild(el("div", "spinner", "Loading deposited metadata for structure #" + n + "..."));
  box.scrollIntoView({ behavior: "smooth", block: "nearest" });
  try {
    const d = await api("/api/details", { n, catalog_id: catalogId });
    clear(box);
    box.appendChild(el("div", "t", "Structure #" + d.n + " | PDB " + d.entry + (d.partial ? " | saved catalog metadata only" : " | deposited metadata")));
    if (d.note) box.appendChild(el("div", "banner warn", d.note));
    const dl = el("dl", "det");
    const add = (k, v) => { dl.appendChild(el("dt", "", k)); dl.appendChild(el("dd", "", v)); };
    add("Experiment", d.method);
    add("Released", d.released);
    add("Reported resolution", d.resolution);
    add("Selected protein's chain IDs", d.chains);
    (d.counts || []).forEach(pair => add(pair[0], String(pair[1])));
    if (!d.partial) add("Crystal growth record", d.crystal_growth);
    box.appendChild(dl);
    (d.disclaimers || []).forEach(t => box.appendChild(el("div", "muted", t)));
    const p = el("div");
    p.appendChild(document.createTextNode("PDB record: "));
    p.appendChild(linkOut(d.url));
    box.appendChild(p);
    box.scrollIntoView({ block: "nearest" });
  } catch (e) {
    clear(box);
    box.appendChild(el("div", "banner err", e.message || "Details failed."));
  } finally { lock(false); }
}

$("go").addEventListener("click", search);
$("name").addEventListener("keydown", ev => { if (ev.key === "Enter") search(); });
$("stop").addEventListener("click", async () => {
  try { await api("/api/shutdown", {}); } catch (e) { fail(e); return; }
  clear(document.body);
  const p = document.createElement("p");
  p.textContent = "Server stopped. You can close this tab.";
  document.body.appendChild(p);
});
</script>
</body>
</html>
"""


def inline_hash(tag):
    data = PAGE.split(f"<{tag}>", 1)[1].split(f"</{tag}>", 1)[0].encode("utf-8")
    return base64.b64encode(hashlib.sha256(data).digest()).decode("ascii")


SCRIPT_HASH, STYLE_HASH = inline_hash("script"), inline_hash("style")


class Handler(BaseHTTPRequestHandler):
    server_version = "ProteinFinderUI/1.0"
    protocol_version = "HTTP/1.0"

    def log_message(self, fmt, *args):
        sys.stderr.write("%s - %s\n" % (self.address_string(), fmt % args))

    def setup(self):
        super().setup()
        self.connection.settimeout(10)

    @property
    def authority(self):
        return f"{HOST}:{self.server.server_address[1]}"

    def _loopback_ok(self):
        return self.client_address[0] == HOST and self.headers.get_all("Host") == [self.authority]

    def _same_origin_ok(self):
        return (self.headers.get_all("Origin") == ["http://" + self.authority]
                and self.headers.get("Sec-Fetch-Site", "same-origin") == "same-origin")

    def _head(self, status, ctype, length):
        self.send_response(status)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(length))
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Cache-Control", "no-store")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("Cross-Origin-Resource-Policy", "same-origin")
        self.send_header("Content-Security-Policy",
                         f"default-src 'none'; script-src 'sha256-{SCRIPT_HASH}'; style-src 'sha256-{STYLE_HASH}'; "
                         "connect-src 'self'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'")
        self.end_headers()

    def _json(self, status, payload):
        body = json.dumps(payload).encode("utf-8")
        self._head(status, "application/json; charset=utf-8", len(body))
        self.wfile.write(body)

    def do_GET(self):
        if not self._loopback_ok():
            self._json(403, {"error": "forbidden", "message": "Loopback only."})
            return
        if self.path in ("/", "/index.html"):
            body = PAGE.encode("utf-8")
            self._head(200, "text/html; charset=utf-8", len(body))
            self.wfile.write(body)
            return
        self._json(404, {"error": "not_found", "message": "Unknown page."})

    def do_POST(self):
        if not self._loopback_ok() or not self._same_origin_ok():
            self._json(403, {"error": "forbidden", "message": "Loopback, same-origin requests only."})
            return
        if (self.headers.get_all("Content-Type") != ["application/json"]
                or self.headers.get("Transfer-Encoding") is not None
                or len(self.headers.get_all("Content-Length", [])) != 1):
            self._json(415, {"error": "format", "message": "Expected a JSON request."})
            return
        try:
            length = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            length = 0
        if not 0 < length <= 4096:
            self._json(400, {"error": "bad_request", "message": "Bad request body."})
            return
        try:
            payload = json.loads(self.rfile.read(length).decode("utf-8"))
            if not isinstance(payload, dict):
                raise ValueError
        except (ValueError, UnicodeDecodeError):
            self._json(400, {"error": "bad_request", "message": "Bad request body."})
            return
        if self.path == "/api/shutdown":
            self._json(200, {"ok": True})
            threading.Thread(target=self.server.shutdown, daemon=True).start()
            return
        try:
            with LOCK:
                result = dispatch(self.path, payload)
            self._json(200, result)
        except ApiFailure as exc:
            self._json(exc.status, {"error": exc.kind, "message": exc.message})
        except v6.RateLimited as exc:
            self._json(429, {"error": "rate_limited",
                             "message": "A source asked us to slow down (%s). Try again later."
                                        % v6.clean(str(exc))})
        except v6.ApiError as exc:
            self._json(502, {"error": "source_error",
                             "message": "A data source failed: %s" % v6.clean(str(exc))})
        except Exception:
            self._json(500, {"error": "internal", "message": "Unexpected local error. The command-line tool is unaffected."})

    do_PUT = do_DELETE = do_PATCH = lambda self: self._json(405, {"error": "method", "message": "Unsupported method."})


def main():
    port = 8765
    server = None
    for candidate in (8765, 8766, 8767, 8768, 0):
        try:
            server = ThreadingHTTPServer((HOST, candidate), Handler)
            port = server.server_address[1]
            break
        except OSError:
            continue
    if server is None:
        sys.exit("Could not start the local server.")
    url = "http://127.0.0.1:%d/" % port
    print("Protein Finder UI")
    print("Open this address in your browser: " + url, flush=True)
    print("Keep this prompt open; press Ctrl+C to stop.")
    try:
        webbrowser.open(url)
    except Exception:
        pass
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
    print("Stopped.")


if __name__ == "__main__":
    main()
