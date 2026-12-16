"""Build the table under an assistant answer from the lookups the turn made.

Same division of labour as derive.py: the model chooses lookups and writes two
to four sentences; the rows come from the records the backend already holds.
The model used to type the table itself, which was often half the output of
the final call and a place to slip in facts it had not looked up.

One table per turn (the wire format is `data.table = {columns, rows}`), built
from ONE kind of lookup:

  variants       count_variants          -> the matching variant records
  modifications  count_modifications     -> a per-type breakdown, or the records when few
  structures     find_structures         -> the sample of matching structures
  interface      get_partner_binding_site-> the footprint, a row per position with its entry count
  binding_site   get_binding_site        -> the site, a row per position with its entry count
                 get_binding_contacts    -> the pocket as contiguous segments
  residue_contacts get_residue_contacts  -> the entries in contact, or the compounds
  chains         get_structure_chains    -> chain / family / isotype / ligands

Running the same lookup for two organisms or families yields a side-by-side
table (one row per lookup) instead of one lookup's detail. Several
find_structures calls yield a count per filter set.

Which lookup? The model names it by result id (`RespondArgs.table = "L2"`): it
knows which of its lookups the answer is about, and a model that explores
sideways makes any rule over the trace guess wrong sometimes. It can also say
"none". Left on "auto": variants, then PTMs (what a question is about outranks
what it was scoped by: "variants near the taxol site" is about the variants),
then whichever of structures / interface / binding site was looked up FIRST,
then chains; among several variant or PTM counts, the last non-empty one (the
most refined).
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional, Tuple

from api.nl_translator.derive import _filter_summary, _ok, binding_chem, family_label, kind_words
from api.nl_translator.grounding import ground_master_positions
from api.nl_translator.regions import assign_region
from api.nl_translator.resolve import pretty_organism

# The vocabulary of RespondArgs.table (plus "auto" and "none").
TABLE_KINDS = ("variants", "modifications", "structures", "interface", "binding_site", "residue_contacts", "chains")
# Auto-pick: annotations first, then these in the order the model first looked
# them up (as for cards: what it asked for first is what the question was about).
_BY_FIRST_LOOKUP = ("structures", "interface", "binding_site", "residue_contacts")

_MAX_ROWS = 12
_MAX_CELL = 90
# Master positions closer than this are one segment of a site.
_SEGMENT_GAP = 8
# Above this many positions a PTM lookup is summarized per type, not listed.
_RECORDS_MAX_POSITIONS = 12

Table = Dict[str, List[Any]]
Lookup = Tuple[Dict[str, Any], Dict[str, Any]]  # (args, result)

_KIND_OF_TOOL = {
    "count_variants": "variants",
    "count_modifications": "modifications",
    "find_structures": "structures",
    "get_partner_binding_site": "interface",
    "get_binding_site": "binding_site",
    "get_binding_contacts": "binding_site",
    "get_residue_contacts": "residue_contacts",
    "get_structure_chains": "chains",
}

_METHOD_LABELS = {
    "ELECTRON MICROSCOPY": "cryo-EM",
    "X-RAY DIFFRACTION": "X-ray",
    "ELECTRON CRYSTALLOGRAPHY": "electron cryst.",
    "SOLUTION NMR": "NMR",
}


def _cell(v: Any) -> Any:
    """A table cell: numbers as they are, everything else as bounded text."""
    if v is None:
        return ""
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        return v
    s = str(v).strip()
    return s if len(s) <= _MAX_CELL else s[:_MAX_CELL - 1].rstrip() + "…"


def _table(columns: List[str], rows: List[List[Any]]) -> Optional[Table]:
    """Assemble a table, dropping columns that are empty in every row."""
    rows = [[_cell(c) for c in r] for r in rows[:_MAX_ROWS]]
    if not rows:
        return None
    keep = [i for i in range(len(columns)) if any(r[i] != "" for r in rows)]
    if len(keep) < 2:
        return None
    return {"columns": [columns[i] for i in keep], "rows": [[r[i] for i in keep] for r in rows]}


def _run(lo: int, hi: int) -> str:
    return str(lo) if lo == hi else f"{lo}–{hi}"


def _organisms(args: Dict[str, Any], organism_names: Dict[int, str]) -> str:
    names = [pretty_organism(organism_names.get(t)) or f"tax {t}" for t in args.get("species_tax_ids") or []]
    names += [str(n) for n in args.get("species_names") or []]
    return ", ".join(names)


# ---------------------------------------------------------------------------
# Variants and PTMs
# ---------------------------------------------------------------------------

# Arguments that say WHOSE annotations were counted. Lookups that differ only in
# these are the arms of a comparison; lookups that differ in anything else are
# the model refining one question, and only the last one is tabulated.
_SCOPE_ARGS = ("family", "species_tax_ids", "species_names")


def _comparison_group(anchor: Lookup, lookups: List[Lookup]) -> List[Lookup]:
    """The lookups that are arms of one comparison with `anchor`: same filters,
    different scope. Just [anchor] when it stands alone."""
    def rest(args: Dict[str, Any]) -> str:
        return repr(sorted((k, repr(v)) for k, v in args.items() if k not in _SCOPE_ARGS and v not in (None, [], "")))

    def scope(args: Dict[str, Any]) -> str:
        return repr([args.get(k) for k in _SCOPE_ARGS])

    group: List[Lookup] = []
    scopes = set()
    for args, res in lookups:
        if rest(args) == rest(anchor[0]) and scope(args) not in scopes:
            scopes.add(scope(args))
            group.append((args, res))
    return group if len(group) > 1 else [anchor]


def _comparison_table(lookups: List[Lookup], organism_names: Dict[int, str]) -> Optional[Table]:
    one_family = len({a.get("family") for a, _r in lookups}) == 1
    rows = []
    for args, res in lookups:
        # A tax id outside the common-organism table: the records name the species.
        org = _organisms(args, organism_names)
        if org.startswith("tax ") and res.get("records"):
            org = res["records"][0].get("species") or org
        fam = family_label(args.get("family"))
        by_type = res.get("by_type") or {}
        rows.append([
            (org or fam) if one_family else (f"{fam}, {org}" if org else fam),
            res.get("distinct_positions") or 0,
            res.get("total_records") or 0,
            ", ".join(f"{_type_label(t)} {n}" for t, n in list(by_type.items())[:4]),
        ])
    return _table(["Scope", "Positions", "Records", "Most frequent types"], rows)


_TYPE_LABELS = {"olg": "O-glycosylation", "mar": "mono-ADP-ribosylation"}


def _type_label(t: Any) -> str:
    return _TYPE_LABELS.get(str(t).lower(), str(t))


def _variant_records_table(res: Dict[str, Any]) -> Optional[Table]:
    rows = []
    for r in res.get("records") or []:
        wt, obs = r.get("wild_type"), r.get("observed")
        change = f"{wt}→{obs}" if wt and obs else (r.get("type") or "")
        rows.append([r.get("master_index"), change, r.get("phenotype"), r.get("species"), r.get("rcsb_id")])
    return _table(["Position", "Change", "Phenotype", "Species", "PDB"], rows)


def _modification_records_table(res: Dict[str, Any]) -> Optional[Table]:
    rows = [
        [r.get("master_index"), r.get("amino_acid"), _type_label(r.get("modification_type") or ""),
         r.get("phenotype"), r.get("database_source")]
        for r in res.get("records") or []
    ]
    return _table(["Position", "Residue", "Modification", "Note", "Source"], rows)


def _modification_types_table(res: Dict[str, Any]) -> Optional[Table]:
    positions = res.get("positions_by_type") or {}
    rows = [[_type_label(t), n, positions.get(t, "")] for t, n in (res.get("by_type") or {}).items()]
    return _table(["Modification", "Records", "Positions"], rows)


def _annotation_table(
    kind: str, lookups: List[Lookup], organism_names: Dict[int, str], anchor: Optional[Lookup] = None
) -> Optional[Table]:
    """The table for `anchor` (default: the last lookup that found anything, i.e.
    the most refined one, as for cards and highlights): side by side with its
    comparison arms if it has any, else its own records."""
    if anchor is None:
        found = [l for l in lookups if l[1].get("distinct_positions")]
        if not found:
            return None
        anchor = found[-1]
    group = _comparison_group(anchor, lookups)
    if len(group) > 1:
        return _comparison_table(group, organism_names)
    res = anchor[1]
    if kind == "variants":
        return _variant_records_table(res)
    if (res.get("distinct_positions") or 0) > _RECORDS_MAX_POSITIONS and len(res.get("by_type") or {}) > 1:
        return _modification_types_table(res)
    return _modification_records_table(res)


# ---------------------------------------------------------------------------
# Structures
# ---------------------------------------------------------------------------

def _structures_table(lookups: List[Lookup], organism_names: Dict[int, str]) -> Optional[Table]:
    distinct: List[Tuple[Dict[str, Any], Dict[str, Any]]] = []
    seen = set()
    for args, res in lookups:
        filters = {k: v for k, v in args.items() if v not in (None, "", [], False)}
        key = repr(sorted(filters.items(), key=lambda kv: kv[0]))
        if filters and key not in seen:
            seen.add(key)
            distinct.append((filters, res))
    found = [d for d in distinct if d[1].get("total_count")]
    if not found:
        return None
    if len(found) == 1:
        distinct = found  # the other filter sets matched nothing: show what was found

    if len(distinct) > 1:  # several filter sets: a count per set
        rows = [
            [_filter_summary(f, organism_names), res.get("total_count") or 0,
             ((res.get("sample") or [{}])[0]).get("rcsb_id")]
            for f, res in distinct
        ]
        return _table(["Filter", "Structures", "Example"], rows)

    filters, res = distinct[0]
    sample = sorted(res.get("sample") or [], key=lambda s: (s.get("resolution") is None, s.get("resolution") or 0))
    rows = []
    for s in sample:
        method = s.get("exp_method") or ""
        rows.append([
            s.get("rcsb_id"),
            s.get("resolution"),
            "" if filters.get("exp_method") else _METHOD_LABELS.get(method, method.title()),
            s.get("year"),
            ", ".join(s.get("organisms") or []),
            ", ".join(sorted(s.get("ligand_ids") or [])[:5]),
            ", ".join(family_label(f) for f in s.get("families") or [] if str(f).startswith("map_")),
        ])
    return _table(["PDB", "Resolution (Å)", "Method", "Year", "Organisms", "Ligands", "MAPs"], rows)


# ---------------------------------------------------------------------------
# Binding sites and interfaces
# ---------------------------------------------------------------------------

def _segments(positions: List[int]) -> List[List[int]]:
    out: List[List[int]] = []
    for p in sorted(set(positions)):
        if out and p - out[-1][-1] <= _SEGMENT_GAP:
            out[-1].append(p)
        else:
            out.append([p])
    return out


def _site_name(tool: str, args: Dict[str, Any], res: Dict[str, Any]) -> str:
    fam = family_label(res.get("family") or args.get("family"))
    if tool == "get_partner_binding_site":
        return f"{family_label(args.get('map_family') or res.get('map_family'))} on {fam}"
    name = f"{binding_chem(tool, args, res) or 'ligand'} on {fam}"
    pinned = args.get("structure_ids") or []
    return f"{name} ({', '.join(str(s).upper() for s in pinned)})" if pinned else name


def _site_table(
    lookups: List[Tuple[str, Dict[str, Any], Dict[str, Any]]],
    view: Optional[Tuple[str, Dict[str, Optional[str]], Optional[str]]],
) -> Optional[Table]:
    """One site: a row per contiguous segment of master positions; with a
    structure in view that shows the family, each segment also gets its residue
    numbers there, and a segment inside a named region gets the region's name.
    Several sites: one row per site, side by side."""
    sites: List[Tuple[str, Optional[str], List[int]]] = []
    seen = set()
    for tool, args, res in lookups:
        name, positions = _site_name(tool, args, res), res.get("positions") or []
        if positions and name not in seen:
            seen.add(name)
            sites.append((name, res.get("family") or args.get("family"), list(positions)))
    if not sites:
        return None

    if len(sites) > 1:
        return _table(["Site", "Positions", "Segments (master positions)"], [
            [name, len(positions), ", ".join(_run(seg[0], seg[-1]) for seg in _segments(positions))]
            for name, _fam, positions in sites
        ])

    _name, fam, positions = sites[0]
    rcsb, chains, prefer = view or (None, {}, None)
    chain = None
    if rcsb and fam:
        chain = prefer if chains.get(prefer or "") == fam else next((a for a, f in chains.items() if f == fam), None)
    auth = ground_master_positions(rcsb.upper(), chain, fam, positions) if (rcsb and chain) else {}
    on_col = f"Residue in {rcsb.upper()} chain {chain}" if (rcsb and chain) else "Residue"

    # A consensus site: a row per position, commonest first, with the number of
    # entries it is in contact in and the kinds of contact it makes.
    res0 = next(res for _t, _a, res in lookups if res.get("positions"))
    entries_at: Dict[Any, int] = res0.get("_position_entries") or {}
    if entries_at:
        kinds_at: Dict[Any, Dict[str, int]] = res0.get("_position_kinds") or {}
        total = res0.get("entries")
        ranked = sorted(positions, key=lambda p: (-entries_at.get(p, 0), p))
        rows = [[
            p,
            auth.get(p) if auth.get(p) not in (None, p) else "",
            entries_at.get(p, 0),
            ", ".join(f"{kind_words(k)} {n}" for k, n in sorted((kinds_at.get(p) or {}).items(), key=lambda kv: -kv[1])),
            assign_region(fam, p) or "",
        ] for p in ranked]
        return _table(["Master position", on_col, f"Entries in contact (of {total})", "Kinds of contact (entries)", "Region"], rows)

    rows = []
    for seg in _segments(positions):
        here = sorted(a for a in (auth.get(p) for p in seg) if a is not None)
        regions = [r for r in (assign_region(fam, p) for p in seg) if r]
        rows.append([
            _run(seg[0], seg[-1]),
            len(seg),
            _run(here[0], here[-1]) if here else "",
            max(set(regions), key=regions.count) if regions else "",
        ])
    if all(r[2] in ("", r[0]) for r in rows):
        for r in rows:  # this structure is numbered like the master alignment: nothing to add
            r[2] = ""
    on_col = f"Residues in {rcsb.upper()} chain {chain}" if (rcsb and chain) else "Residues"
    return _table(["Master positions", "Positions", on_col, "Region"], rows)


def _residue_contacts_table(res: Dict[str, Any]) -> Optional[Table]:
    """One compound at one position: the entries in contact, with the residue as
    each entry numbers it. No compound named: the compounds that contact it."""
    if res.get("_entries"):
        return _table(["Entry", "Chain", "Residue", "Kinds of contact"], [
            [e["rcsb_id"], e["auth_asym_id"], f"{e['comp_id']} {e['auth_seq_id']}",
             ", ".join(kind_words(k) for k in e["interactions"])]
            for e in res["_entries"]
        ])
    return _table(["Compound", "Name", "Entries in contact", "Entries with the compound", "Kinds of contact (entries)"], [
        [c["chemical_id"], c.get("chemical_name") or "", c["entries_in_contact"], c["entries_with_compound"],
         ", ".join(f"{kind_words(k)} {n}" for k, n in c["contacts"].items())]
        for c in res.get("compounds") or []
    ])


# ---------------------------------------------------------------------------
# Chains
# ---------------------------------------------------------------------------

def _chains_table(res: Dict[str, Any], organism_names: Dict[int, str]) -> Optional[Table]:
    """Chains with identical facts share a row (a 40-chain lattice stays short)."""
    groups: Dict[Tuple[Any, ...], List[str]] = {}
    for c in res.get("chains") or []:
        key = (c.get("family"), c.get("isotype") or "", c.get("tax_id"),
               tuple(sorted(c.get("bound_ligand_chem_ids") or [])))
        groups.setdefault(key, []).append(str(c.get("auth_asym_id")))
    rows = [
        [", ".join(chains), family_label(fam) if fam else "unclassified", iso,
         (pretty_organism(organism_names.get(tax)) or f"tax {tax}") if tax else "", ", ".join(ligs)]
        for (fam, iso, tax, ligs), chains in groups.items()
    ]
    return _table(["Chains", "Family", "Isotype", "Organism", "Ligands"], rows)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def derive_table(
    tool_results: List[Dict[str, Any]],
    want: Optional[str] = None,
    organism_names: Optional[Dict[int, str]] = None,
    view: Optional[Tuple[Optional[str], Dict[str, Optional[str]], Optional[str]]] = None,
    n_prefetched: int = 0,
) -> Optional[Table]:
    """The table for a turn, or None.

    `want` is the model's choice: a result id ("L2"), a kind from TABLE_KINDS,
    "none", or anything else for the automatic pick. `view` is the structure in
    view as (rcsb_id, {chain: family}, preferred chain). The first `n_prefetched`
    entries of `tool_results` were made by the backend, not the model: they are
    tabulated only on request (a view command should not come back with a chain
    table attached).
    """
    want = str(want or "").strip()
    if want.lower() == "none":
        return None
    organism_names = organism_names or {}
    site_view = view if view and view[0] else None
    Entry = Tuple[str, Dict[str, Any], Dict[str, Any]]
    asked: Dict[str, List[Entry]] = {}
    everything: Dict[str, List[Entry]] = {}
    named: Optional[Entry] = None
    for i, tr in enumerate(tool_results):
        tool, args, res = _ok(tr)
        kind = _KIND_OF_TOOL.get(tool)
        if not kind or not res:
            continue
        everything.setdefault(kind, []).append((tool, args, res))
        if i >= n_prefetched:
            asked.setdefault(kind, []).append((tool, args, res))
        if want and str(res.get("id") or "").upper() == want.upper():
            named = (tool, args, res)

    def build(kind: str, entries: List[Entry], anchor: Optional[Entry] = None) -> Optional[Table]:
        if kind in ("variants", "modifications"):
            return _annotation_table(
                kind, [(a, r) for _t, a, r in entries], organism_names,
                anchor=(anchor[1], anchor[2]) if anchor else None,
            )
        if anchor:
            entries = [anchor]
        if kind == "structures":
            return _structures_table([(a, r) for _t, a, r in entries], organism_names)
        if kind in ("interface", "binding_site"):
            return _site_table(entries, site_view)
        if kind == "residue_contacts":
            return _residue_contacts_table(entries[-1][2])
        return _chains_table(entries[-1][2], organism_names)

    table = None
    if named:
        kind = _KIND_OF_TOOL[named[0]]
        table = build(kind, everything[kind], anchor=named)
    elif want.lower() in TABLE_KINDS and everything.get(want.lower()):
        table = build(want.lower(), everything[want.lower()])
    if table:
        return table
    by_first = [k for k in asked if k in _BY_FIRST_LOOKUP]  # dicts keep first-insertion order
    for kind in ["variants", "modifications", *by_first, "chains"]:
        if asked.get(kind):
            table = build(kind, asked[kind])
            if table:
                return table
    return None


__all__ = ["derive_table", "TABLE_KINDS"]
