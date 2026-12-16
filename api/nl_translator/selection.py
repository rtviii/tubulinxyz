"""
Residue sets for the StyleResidues and IsolateResidues viewer verbs.

The model says WHAT to draw in words the data understands: the positions of a
lookup it made (`result`), the residues that contact a ligand (`site_of`), a
range in the structure's own numbering (`start`/`end`), residue types
(`residue_names`). This module turns the positional parts into explicit
(chain, author residue number) sets for the loaded structure, intersecting them
when several are given. Residue types narrow a positional set here too, from the
structure's Mol* extraction file, so that an empty set ("the lysines of the taxol
site" when the site has none) is known before the answer goes out. Residue types
alone, or a chain that file does not cover, are left to the viewer, which filters
by residue name itself.

Sources, all existing data:
  - a lookup's master-alignment positions, grounded onto each loaded chain of
    that family through the profile's master -> author map (grounding.py);
  - the profile's `ligand_binding_sites` for a ligand bound in this structure;
  - for a ligand that is NOT bound here, the contacts of one structure that has
    it (resolve_structure + get_binding_contacts), grounded the same way.
"""
from __future__ import annotations

import json
import re
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

from lib.etl.assets import TubulinStructureAssets

from api.nl_translator.grounding import ground_auth_seq_ids, ground_master_positions
from api.nl_translator.retrieval import run_retrieval_tool


# ---------------------------------------------------------------------------
# Residue types
# ---------------------------------------------------------------------------

_AA3 = {
    "ALA": ("alanine", "A"), "ARG": ("arginine", "R"), "ASN": ("asparagine", "N"),
    "ASP": ("aspartate", "D"), "CYS": ("cysteine", "C"), "GLN": ("glutamine", "Q"),
    "GLU": ("glutamate", "E"), "GLY": ("glycine", "G"), "HIS": ("histidine", "H"),
    "ILE": ("isoleucine", "I"), "LEU": ("leucine", "L"), "LYS": ("lysine", "K"),
    "MET": ("methionine", "M"), "PHE": ("phenylalanine", "F"), "PRO": ("proline", "P"),
    "SER": ("serine", "S"), "THR": ("threonine", "T"), "TRP": ("tryptophan", "W"),
    "TYR": ("tyrosine", "Y"), "VAL": ("valine", "V"),
}
_BY_WORD: Dict[str, str] = {}
for _code, (_name, _letter) in _AA3.items():
    _BY_WORD[_code.lower()] = _code
    _BY_WORD[_name] = _code
_BY_WORD.update({"aspartic acid": "ASP", "glutamic acid": "GLU", "aspartic": "ASP", "glutamic": "GLU"})
_BY_LETTER = {letter: code for code, (_n, letter) in _AA3.items()}

_CLASSES: Dict[str, List[str]] = {
    "acidic": ["ASP", "GLU"], "negative": ["ASP", "GLU"],
    "basic": ["LYS", "ARG", "HIS"], "positive": ["LYS", "ARG", "HIS"],
    "charged": ["ASP", "GLU", "LYS", "ARG", "HIS"],
    "aromatic": ["PHE", "TYR", "TRP", "HIS"],
    "hydrophobic": ["ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO"],
    "polar": ["SER", "THR", "ASN", "GLN", "TYR", "CYS"],
}


def residue_codes(raw: Any) -> List[str]:
    """Three-letter codes for what the model wrote: codes, names (plural or not),
    one-letter codes (upper case only) and a few classes. Raises ValueError on a
    word it does not know, so a typo is never a silent "everything"."""
    if raw is None or raw == "" or raw == []:
        return []
    items = raw if isinstance(raw, list) else re.split(r"[,;/+]+|\s+and\s+", str(raw))
    out: List[str] = []
    for item in items:
        tok = str(item).strip()
        if not tok:
            continue
        if len(tok) == 1 and tok in _BY_LETTER:
            out.append(_BY_LETTER[tok])
            continue
        low = re.sub(r"\s+residues?$", "", tok.lower()).strip()
        if low.endswith("ly charged"):
            low = low[: -len("ly charged")]  # "positively charged" -> "positive"
        candidates = [low, low.rstrip("s"), low[:-1] if low.endswith("s") else low]
        hit = next((c for c in candidates if c in _CLASSES or c in _BY_WORD), None)
        if hit is None:
            raise ValueError(f"unknown residue type {tok!r}")
        out.extend(_CLASSES[hit] if hit in _CLASSES else [_BY_WORD[hit]])
    return list(dict.fromkeys(out))


# ---------------------------------------------------------------------------
# Data access
# ---------------------------------------------------------------------------

_JSON_CACHE: Dict[str, Tuple[float, Any]] = {}


def _json_file(path: str, shape=None) -> Any:
    """A JSON file of the structure, cached until it changes on disk; None when it
    is absent. `shape` reduces it once, so a large file is not kept whole."""
    try:
        mtime = Path(path).stat().st_mtime
    except Exception:
        return None
    hit = _JSON_CACHE.get(path)
    if hit and hit[0] == mtime:
        return hit[1]
    try:
        with open(path, "r") as f:
            data = json.load(f)
    except Exception:
        return None
    if shape is not None:
        data = shape(data)
    _JSON_CACHE[path] = (mtime, data)
    return data


def _profile(rcsb_id: str) -> Optional[Dict[str, Any]]:
    """The structure's profile JSON, or None when it is not on disk."""
    return _json_file(TubulinStructureAssets(rcsb_id.upper()).paths.profile)


def _types_by_chain(raw: Dict[str, Any]) -> Dict[str, Dict[int, str]]:
    out: Dict[str, Dict[int, str]] = {}
    for seq in raw.get("sequences") or []:
        cid = seq.get("auth_asym_id")
        if cid:
            out[str(cid)] = {
                r["auth_seq_id"]: str(r.get("comp_id") or "").upper()
                for r in seq.get("residues") or [] if isinstance(r.get("auth_seq_id"), int)
            }
    return out


def residue_types(rcsb_id: str) -> Dict[str, Dict[int, str]]:
    """{chain -> {author residue number -> three-letter code}} for the residues
    that are modelled, from the Mol* extraction file the ETL writes next to the
    profile. {} when that file is absent."""
    path = TubulinStructureAssets(rcsb_id.upper()).paths.molstar_raw_extraction
    return _json_file(path, _types_by_chain) or {}


def site_here(rcsb_id: str, chem: str, interacting: bool = False) -> Dict[str, Set[int]]:
    """{chain -> author residue numbers} that contact `chem` in this structure,
    every bound copy of it together. Empty when it is not bound (or no profile).
    With `interacting`, only the residues that make a typed contact with it."""
    out: Dict[str, Set[int]] = {}
    for site in (_profile(rcsb_id) or {}).get("ligand_binding_sites") or []:
        if str(site.get("ligand_comp_id") or "").upper() != chem:
            continue
        for r in site.get("residues") or []:
            if interacting and not r.get("interactions"):
                continue
            cid, num = r.get("auth_asym_id"), r.get("auth_seq_id")
            if cid and isinstance(num, int):
                out.setdefault(str(cid), set()).add(num)
    return out


def site_is_typed(rcsb_id: str, chem: str) -> bool:
    """Whether this structure's site for `chem` carries typed contacts (entries
    extracted before they existed know only "within 5 A")."""
    return any(
        "interactions" in r
        for site in (_profile(rcsb_id) or {}).get("ligand_binding_sites") or []
        if str(site.get("ligand_comp_id") or "").upper() == chem
        for r in site.get("residues") or []
    )


def _full_positions(res: Dict[str, Any]) -> List[int]:
    return [int(p) for p in (res.get("_positions") or res.get("positions") or [])]


def site_elsewhere(
    rcsb_id: str, chem: str, chain_fams: Dict[str, Optional[str]], interacting: bool = False
) -> Tuple[Dict[str, Set[int]], Optional[str]]:
    """Where `chem` would bind on the loaded chains: the contacts of ONE structure
    that has it bound, mapped onto each loaded chain of the same family.
    Returns ({chain -> author residue numbers}, the source structure id)."""
    fams = [f for f in dict.fromkeys(chain_fams.values()) if f and f.startswith("tubulin_")]
    fams.sort(key=lambda f: (f != "tubulin_beta", f != "tubulin_alpha", f))
    source: Optional[str] = None
    for fam in fams:
        rep = run_retrieval_tool("resolve_structure", {"family": fam, "ligand": chem})
        if isinstance(rep, dict) and rep.get("found") and rep.get("rcsb_id"):
            source = str(rep["rcsb_id"]).upper()
            break
    if not source:
        return {}, None
    out: Dict[str, Set[int]] = {}
    for fam in fams:
        res = run_retrieval_tool(
            "get_binding_contacts", {"family": fam, "chemical_ids": [chem], "structure_ids": [source],
                                     "contact": "interacting" if interacting else "shell"})
        positions = _full_positions(res) if isinstance(res, dict) else []
        if not positions:
            continue
        for cid, cfam in chain_fams.items():
            if cfam == fam:
                nums = ground_auth_seq_ids(rcsb_id, cid, fam, positions)
                if nums:
                    out[cid] = set(nums)
    return out, source


_RESULT_NOUN = {
    "count_variants": "variant positions",
    "count_modifications": "PTM sites",
}


def _result_set(
    ref: str, rcsb_id: str, chain_fams: Dict[str, Optional[str]], tool_results: List[Dict[str, Any]]
) -> Tuple[Dict[str, Set[int]], str]:
    """A lookup's positions on the loaded chains of its family, and what to call them."""
    want = str(ref).strip().upper()
    hit = next((tr for tr in tool_results
                if str((tr.get("result") or {}).get("id") or "").upper() == want), None)
    if hit is None:
        raise ValueError(f"result {ref!r} is not the id of a lookup this turn ran")
    tool, args, res = hit.get("tool") or "", hit.get("args") or {}, hit.get("result") or {}
    positions = _full_positions(res)
    fam = res.get("family") or args.get("family") or args.get("tubulin_family")
    if not positions or not fam:
        raise ValueError(f"result {ref!r} carries no positions to draw")
    out: Dict[str, Set[int]] = {}
    for cid, cfam in chain_fams.items():
        if cfam == fam:
            nums = ground_auth_seq_ids(rcsb_id, cid, fam, positions)
            if nums:
                out[cid] = set(nums)
    if not out:
        raise ValueError(f"none of the positions of {ref!r} exist on a {fam} chain loaded here")
    if tool in ("get_binding_site", "get_binding_contacts"):
        chem = args.get("chemical_id") or (args.get("chemical_ids") or [None])[0] or res.get("chemical_id")
        noun = f"{str(chem).upper()} site" if chem else "binding site"
    elif tool == "get_partner_binding_site":
        noun = f"{str(res.get('map_family') or args.get('map_family') or 'partner').replace('map_', '')} interface"
    else:
        noun = _RESULT_NOUN.get(tool, "looked-up positions")
    return out, noun


# ---------------------------------------------------------------------------
# Colour by a value of a lookup
# ---------------------------------------------------------------------------

# Pale to dark: the fewest records to the most.
_RAMP = ["#FDCC8A", "#FC8D59", "#E34A33", "#B30000"]
_COUNT_NOUN = {"count_variants": "variants", "count_modifications": "modifications"}


def _result_counts(
    ref: str, rcsb_id: str, chain_fams: Dict[str, Optional[str]], tool_results: List[Dict[str, Any]]
) -> Tuple[Dict[str, Dict[int, int]], str]:
    """{chain -> {author residue number -> records at that position}} for a count
    lookup, and what the records are called."""
    want = str(ref).strip().upper()
    hit = next((tr for tr in tool_results
                if str((tr.get("result") or {}).get("id") or "").upper() == want), None)
    tool = (hit or {}).get("tool") or ""
    res = (hit or {}).get("result") or {}
    raw = res.get("_position_counts")
    if tool not in _COUNT_NOUN or not raw:
        raise ValueError("only a variant or PTM count carries a number per position (contact frequency is not available for colouring)")
    counts = {int(k): int(v) for k, v in raw.items()}
    fam = res.get("family") or (hit.get("args") or {}).get("family")
    out: Dict[str, Dict[int, int]] = {}
    for cid, cfam in chain_fams.items():
        if cfam == fam:
            grounded = ground_master_positions(rcsb_id, cid, fam, list(counts))
            out[cid] = {auth: counts[m] for m, auth in grounded.items() if auth is not None}
    return out, _COUNT_NOUN[tool]


def _shades(values: List[int]) -> Dict[int, str]:
    """A colour of the ramp for each distinct value (one entry of `values` per
    residue): evenly spread when there are few distinct values, by quartile of
    the residues when there are many (counts are skewed by hotspots, and equal
    steps would leave nearly everything in the palest shade)."""
    ordered = sorted(values)
    distinct = sorted(set(ordered))
    if len(distinct) == 1:
        return {distinct[0]: _RAMP[2]}
    last = len(_RAMP) - 1
    if len(distinct) <= len(_RAMP):
        return {v: _RAMP[round(i * last / (len(distinct) - 1))] for i, v in enumerate(distinct)}
    return {v: _RAMP[min(last, ordered.index(v) * len(_RAMP) // len(ordered))] for v in distinct}


# ---------------------------------------------------------------------------
# The resolver
# ---------------------------------------------------------------------------

_MAX_RANGE = 2000
_MAX_NAME_ONLY_CHAINS = 24


def resolve_style_residues(
    a: Dict[str, Any],
    rcsb_id: str,
    chain_fams: Dict[str, Optional[str]],
    chains: Optional[List[str]],
    tool_results: List[Dict[str, Any]],
) -> Dict[str, Any]:
    """The viewer's form of a StyleResidues call: explicit targets per chain plus
    a label for the confirmation. `chains` is the already-resolved chain filter
    (None = every chain the set applies to). Raises ValueError with a reason the
    model and the log can read when nothing can be drawn."""
    cand = {c: chain_fams.get(c) for c in (chains or list(chain_fams))}
    names = residue_codes(a.get("residue_names") or a.get("residue_name"))
    sets: Optional[Dict[str, Set[int]]] = None   # None = no positional constraint yet
    parts: List[str] = []
    note: Optional[str] = None

    def narrow(new: Dict[str, Set[int]]) -> None:
        nonlocal sets
        new = {c: s for c, s in new.items() if c in cand}
        sets = new if sets is None else {c: sets[c] & s for c, s in new.items() if c in sets}

    contact_mode: Optional[str] = None   # "interacting" when the set is a site's typed contacts
    chem = str(a.get("site_of") or "").strip().upper()
    if (a.get("result") or chem) and _profile(rcsb_id) is None:
        # Looked-up positions and ligand sites are mapped onto a chain through the
        # entry's profile. Without it the honest answer is that, not "no such residues".
        raise ValueError(f"there is no profile for {rcsb_id.upper()} on this server, so looked-up positions and ligand sites cannot be mapped onto it")

    if a.get("result"):
        found, noun = _result_set(str(a["result"]), rcsb_id, cand, tool_results)
        narrow(found)
        parts.append(noun)

    if chem:
        interacting = str(a.get("contact") or "").strip().lower() == "interacting"
        shell = site_here(rcsb_id, chem)
        if shell:
            if interacting and not site_is_typed(rcsb_id, chem):
                interacting = False
                note = f"the kinds of contact are not indexed for {rcsb_id.upper()} yet: these are all residues within 5 A of {chem}"
            here = site_here(rcsb_id, chem, interacting) if interacting else shell
            if not here:
                raise ValueError(f"no residue makes a typed contact with {chem} in {rcsb_id}; {sum(len(s) for s in shell.values())} are within 5 A of it")
            narrow(here)
        else:
            elsewhere, source = site_elsewhere(rcsb_id, chem, cand, interacting)
            if not elsewhere:
                raise ValueError(f"{chem} is not bound in {rcsb_id} and no binding site for it could be mapped onto these chains")
            narrow(elsewhere)
            note = f"{chem} is not bound in {rcsb_id}: this is where it would sit, taken from PDB {source}"
        parts.append(f"residues in contact with {chem}" if interacting else f"{chem} site")
        contact_mode = "interacting" if interacting else None

    start, end = a.get("start"), a.get("end", a.get("start"))
    if start is not None:
        lo, hi = sorted((int(start), int(end)))
        if hi - lo > _MAX_RANGE:
            raise ValueError("that residue range is too long")
        narrow({c: set(range(lo, hi + 1)) for c in cand})
        parts.append(f"residues {lo}-{hi}" if hi > lo else f"residue {lo}")

    names_txt = "/".join(names) if 0 < len(names) <= 5 else (f"{len(names)} residue types" if names else "")
    where = " in the ".join(parts)

    # Residue types narrow a positional set here when the residue types of the
    # chain are on disk, so an empty set is said instead of sent to the viewer.
    counted = not names
    if sets is not None and names:
        types = residue_types(rcsb_id)
        held = [c for c in cand if sets.get(c)]
        if held and all(c in types for c in held):
            pool = Counter(types[c][n] for c in held for n in sets[c] if n in types[c])
            for c in held:
                sets[c] = {n for n in sets[c] if types[c].get(n) in names}
            if not any(sets[c] for c in held):
                total = sum(pool.values())
                has = ", ".join(f"{k} {code}" for code, k in pool.most_common(8))
                if len(pool) > 8:
                    has += ", and others"
                what = names_txt if len(names) <= 5 else "residue of those types"
                raise ValueError(
                    f"there is no {what} in the {where} on chain{'s' if len(held) > 1 else ''} {', '.join(held[:4])}; "
                    f"the {total} residue{'s' if total != 1 else ''} there: {has}")
            counted = True

    # Colour by a value: the set is split by shade, one target per chain and shade.
    # When the value is not there the set is still drawn, plainly, and the note says why.
    shade_of: Dict[Tuple[str, int], str] = {}
    if a.get("color_by"):
        try:
            if not a.get("result") or sets is None:
                raise ValueError("there is no count to take the numbers from")
            counts, noun = _result_counts(str(a["result"]), rcsb_id, cand, tool_results)
            seen = {(c, n): counts[c][n] for c in sets for n in sets[c] if n in counts.get(c, {})}
            if not seen:
                raise ValueError("none of these residues carries a count")
            shades = _shades(list(seen.values()))
            shade_of = {key: shades[v] for key, v in seen.items()}
            lo, hi = min(seen.values()), max(seen.values())
            by = (f"every position has {lo} of the {noun}" if lo == hi
                  else f"coloured by the number of {noun} at each position, from {lo} (palest) to {hi} (darkest)")
        except ValueError as e:
            by = f"not coloured by value: {e}"
        note = f"{note}; {by}" if note else by[0].upper() + by[1:]

    if sets is None:
        if not names:
            raise ValueError("say which residues: result, site_of, residue_names, or start/end")
        chain_ids = list(cand)[:_MAX_NAME_ONLY_CHAINS]
        targets = [{"auth_asym_id": c, "residue_names": names} for c in chain_ids]
    else:
        chain_ids = [c for c in cand if sets.get(c)]
        if not chain_ids:
            raise ValueError("no residue here satisfies all of that")
        targets = []
        for c in chain_ids:
            groups: Dict[Optional[str], List[int]] = {}
            for n in sorted(sets[c]):
                groups.setdefault(shade_of.get((c, n)), []).append(n)
            for shade in sorted(groups, key=lambda h: _RAMP.index(h) if h in _RAMP else -1):
                targets.append({
                    "auth_asym_id": c, "auth_seq_ids": groups[shade],
                    **({"residue_names": names} if names else {}),
                    **({"color": shade} if shade else {}),
                })

    if names_txt and where:
        label = f"{names_txt} in the {where}"
    else:
        label = where or f"{names_txt} residues"
    if sets is not None and counted:
        n = sum(len(sets[c]) for c in chain_ids)
        label += f" ({n} residue{'s' if n != 1 else ''})"
    if len(chain_ids) <= 4:
        label += f", chain{'s' if len(chain_ids) > 1 else ''} {', '.join(chain_ids)}"

    return {
        "targets": targets,
        "representation": a.get("representation") or "ball_and_stick",
        "color": a.get("color"),
        "color_by": "count" if shade_of else None,
        "contact": contact_mode,
        "label": label,
        "note": note,
    }


__all__ = ["resolve_style_residues", "residue_codes", "residue_types", "site_here", "site_elsewhere"]
