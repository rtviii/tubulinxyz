"""Build the UI artifacts of an assistant turn from the lookups it made.

The model's job is to choose lookups and write a short answer. Everything the
user can click or hover -- navigation cards, catalogue queries, residue
highlights -- is built HERE, deterministically, from the tool trace
(`tool_results`: a list of {tool, args, result}). The model never authors an
id, a filter set, or a card, so there is nothing to repair afterwards:

  find_structures(filters)            -> "browse" card + a QuerySpec with those filters
  resolve_structure(...)              -> a card that opens that structure
  2+ resolve_structure on one family  -> one comparison card (opened aligned)
  get_binding_site / _contacts        -> the card lands with the pocket painted + focused
  count_variants / _modifications     -> the card lands with that exact track painted
                                         (expert view already on that family: a chip instead)
  get_partner_binding_site            -> a card to a real structure containing the MAP
  get_residue_contacts                -> a "browse" card listing exactly the entries in contact
  any position-returning lookup       -> hover highlights on the structure in view

One card per family per turn: a "variants near the taxol site" turn yields ONE
card that opens a taxol-bound structure with both the pocket and the variant
track on it, not two competing cards.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Set, Tuple

from neo4j_tubxz.models import StructureFilters

from api.nl_translator.global_actions import ActionCard, AlignedRef, EntityRef, QuerySpec
from api.nl_translator.grounding import ground_master_positions
from api.nl_translator.regions import assign_region
from api.nl_translator.resolve import (
    chain_organism_name,
    pretty_organism,
    resolve_contacting_chain,
    resolve_representative,
)

MAX_DERIVED_CARDS = 5
_MAX_CATALOGUE_CARDS = 2
_MAX_ALIGNED = 3

_FAMILY_LABELS = {
    "tubulin_alpha": "alpha-tubulin",
    "tubulin_beta": "beta-tubulin",
    "tubulin_gamma": "gamma-tubulin",
    "tubulin_delta": "delta-tubulin",
    "tubulin_epsilon": "epsilon-tubulin",
}


def family_label(fam: Optional[str]) -> str:
    if not fam:
        return "tubulin"
    if fam.startswith("map_"):
        return fam[len("map_"):].replace("_", " ")
    return _FAMILY_LABELS.get(fam, fam)


def _ok(tr: Dict[str, Any]) -> Tuple[str, Dict[str, Any], Dict[str, Any]]:
    """(tool, args, result) of a trace entry; a failed lookup yields an empty result."""
    res = tr.get("result") or {}
    if not isinstance(res, dict) or "error" in res:
        res = {}
    return tr.get("tool") or "", tr.get("args") or {}, res


# ---------------------------------------------------------------------------
# What a lookup was about
# ---------------------------------------------------------------------------

def binding_chem(tool: str, args: Dict[str, Any], res: Dict[str, Any]) -> Optional[str]:
    """The ligand a binding lookup was about (single chem id), or None."""
    if tool == "get_binding_site":
        return args.get("chemical_id") or res.get("chemical_id")
    if tool == "get_binding_contacts":
        cids = args.get("chemical_ids") or res.get("chemical_ids") or []
        return cids[0] if cids else None
    return None


# count_* tool args that carry over verbatim into the AddAnnotationTrack spec.
_VARIANT_SPEC_FIELDS = (
    "sources", "species_tax_ids", "species_names", "position_range",
    "positions", "wild_type_aas", "observed_aas", "phenotype_contains",
)
_MODIFICATION_SPEC_FIELDS = (
    "modification_types", "species_tax_ids", "species_names",
    "position_range", "positions", "phenotype_contains",
)
_ANNOTATION_TOOLS = {"count_variants": "variants", "count_modifications": "modifications"}


def annotation_spec(tool: str, args: Dict[str, Any], res: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """The AddAnnotationTrack `spec` equivalent to a count_* lookup (same family,
    same scoping), or None if it isn't one or it found nothing (never offer an
    empty track)."""
    kind = _ANNOTATION_TOOLS.get(tool)
    fam = args.get("family") or res.get("family")
    if not kind or not fam or not res.get("distinct_positions"):
        return None
    spec: Dict[str, Any] = {"kind": kind, "family": fam}
    for k in (_VARIANT_SPEC_FIELDS if kind == "variants" else _MODIFICATION_SPEC_FIELDS):
        if args.get(k):
            spec[k] = args[k]
    return spec


# ---------------------------------------------------------------------------
# Arrival actions: what a card paints once its page has loaded
# ---------------------------------------------------------------------------

# Track colors match the inline tints the assistant UI uses: amber for a pocket,
# orange for variants, indigo for modifications.
_BINDING_TRACK_COLOR = "#F59E0B"
_VARIANT_TRACK_COLOR = "#F97316"
_MODIFICATION_TRACK_COLOR = "#6366F1"
# Distinct per-structure colors for a comparison's binding tracks.
_COMPARE_PALETTE = ("#E74C3C", "#3498DB", "#2ECC71", "#9B59B6")


def _binding_track(chem: str, fam: str, rcsb: str, label: str, color: str) -> Dict[str, Any]:
    """A binding-contacts track pinned to ONE structure (its real pocket), not the
    diffuse family-wide union."""
    return {
        "type": "AddAnnotationTrack",
        "args": {
            "label": label, "color": color,
            "spec": {"kind": "binding_contacts", "family": fam,
                     "chemical_ids": [chem.upper()], "structure_ids": [rcsb.upper()]},
        },
    }


def _focus_site(chem: str, chain: Optional[str]) -> Dict[str, Any]:
    args: Dict[str, Any] = {"chemical_id": chem.upper()}
    if chain:  # omitted -> the frontend uses the active monomer chain
        args["auth_asym_id"] = chain
    return {"type": "FocusBindingSite", "args": args}


def _annotation_track_label(spec: Dict[str, Any]) -> str:
    noun = "variants" if spec.get("kind") == "variants" else "PTMs"
    qual = ""
    if spec.get("phenotype_contains"):
        qual = f" · {spec['phenotype_contains'][0]}"
    elif spec.get("modification_types"):
        qual = f" · {spec['modification_types'][0]}"
    return f"{family_label(spec.get('family'))} {noun}{qual}"


def _annotation_track(spec: Dict[str, Any]) -> Dict[str, Any]:
    color = _VARIANT_TRACK_COLOR if spec.get("kind") == "variants" else _MODIFICATION_TRACK_COLOR
    return {"type": "AddAnnotationTrack",
            "args": {"label": _annotation_track_label(spec), "color": color, "spec": dict(spec)}}


def track_for_lookup(tr: Dict[str, Any], trace: Optional[List[Dict[str, Any]]] = None) -> Optional[Dict[str, Any]]:
    """AddAnnotationTrack args ({label, color, spec}) that paint what one lookup
    found: a variant/PTM count, or a ligand's binding site. None for any other
    lookup (a MAP interface has no track kind) or one that found nothing.

    A get_binding_site result is the cross-structure site. When the same turn
    (`trace`) also resolved a structure that binds that ligand, the track is
    pinned to it: one real pocket, which is what the prompt asks for when the
    ligand is not bound in the loaded structure."""
    tool, args, res = _ok(tr)
    spec = annotation_spec(tool, args, res)
    if spec:
        return _annotation_track(spec)["args"]
    fam = args.get("family") or res.get("family")
    chem = binding_chem(tool, args, res)
    if not (chem and fam):
        return None
    chem = str(chem).upper()
    if tool == "get_binding_site" and res.get("found"):
        rcsb = next((r.get("rcsb_id") for t, a, r in map(_ok, trace or [])
                     if t == "resolve_structure" and r.get("found")
                     and str(a.get("ligand") or "").upper() == chem), None)
        if rcsb:
            return _binding_track(chem, fam, rcsb, f"{chem} binding site", _BINDING_TRACK_COLOR)["args"]
        return {"label": f"{chem} binding site", "color": _BINDING_TRACK_COLOR,
                "spec": {"kind": "binding_contacts", "family": fam, "chemical_ids": [chem]}}
    if tool == "get_binding_contacts" and res.get("distinct_positions"):
        chems = [str(c).upper() for c in (args.get("chemical_ids") or res.get("chemical_ids") or [])]
        spec = {"kind": "binding_contacts", "family": fam, "chemical_ids": chems}
        if args.get("structure_ids"):
            spec["structure_ids"] = [str(x).upper() for x in args["structure_ids"]]
        return {"label": f"{'+'.join(chems)} binding site", "color": _BINDING_TRACK_COLOR, "spec": spec}
    return None


# ---------------------------------------------------------------------------
# Cards
# ---------------------------------------------------------------------------

@dataclass
class Here:
    """The structure the user has open (structure page). Cards default to it: a
    lookup about a family or ligand that is present HERE should open this
    structure in the right mode, not send the user to an unrelated one."""
    rcsb: str
    chains: Dict[str, Optional[str]]                             # auth_asym_id -> family
    bound: Dict[str, List[str]] = field(default_factory=dict)    # auth_asym_id -> ligand chem ids on it
    monomer: bool = False                                        # expert (MSA) view is open
    active_chain: Optional[str] = None

    def chain_for(self, fam: str, chem: Optional[str]) -> Optional[str]:
        """A loaded chain of `fam` (one that binds `chem`, when a ligand is involved)."""
        ok = [a for a, f in self.chains.items()
              if f == fam and (chem is None or chem in (self.bound.get(a) or []))]
        if not ok:
            return None
        return self.active_chain if self.active_chain in ok else ok[0]

    def showing(self, fam: str) -> bool:
        """True when the expert view is already open on a chain of `fam`: tracks
        and pockets of that family can be painted in place, no card needed."""
        return self.monomer and self.chains.get(self.active_chain or "") == fam


class _Struct:
    def __init__(self, rcsb: str, chain: Optional[str], organism_id: Optional[int] = None):
        self.rcsb = str(rcsb).upper()
        self.chain = chain
        self.organism_id = organism_id
        self.binds = False  # set by _bind: does this structure really bind the turn's ligand?


class _FamilyTurn:
    """Everything one turn looked up about one family."""
    def __init__(self) -> None:
        self.structs: List[_Struct] = []
        self.chems: List[str] = []
        self.specs: Dict[str, Dict[str, Any]] = {}  # kind -> spec; the last (most refined) lookup wins

    def add_chem(self, chem: Any) -> None:
        c = str(chem).upper()
        if c and c not in self.chems:
            self.chems.append(c)

    def add_struct(self, s: _Struct) -> None:
        if all(x.rcsb != s.rcsb for x in self.structs):
            self.structs.append(s)


def _bind(s: _Struct, fam: Optional[str], chem: str) -> _Struct:
    """Make `s` a structure that really binds `chem` on a chain of `fam`: keep it
    if it does (taking the contacting chain), else swap in the best bound
    structure of the same organism. If neither exists, return it with binds=False."""
    cc = resolve_contacting_chain(s.rcsb, chem, fam)
    if cc:
        s.chain, s.binds = cc, True
        return s
    if s.organism_id is not None:
        rep = resolve_representative(organism_id=s.organism_id, family=fam, ligand=chem)
        if rep:
            alt = _Struct(rep[0], rep[1], s.organism_id)
            alt.binds = True
            return alt
    return s


def _family_card(
    fam: Optional[str], ft: _FamilyTurn, organism_names: Dict[int, str], here: Optional[Here] = None
) -> Optional[ActionCard]:
    """The one card for what this turn looked up about `fam`."""
    chem = ft.chems[0] if ft.chems else None
    specs = list(ft.specs.values())
    structs = list(ft.structs)

    from_here = False
    if not structs and here is not None and fam:
        local = here.chain_for(fam, chem)
        if local:
            if here.showing(fam):
                return None  # paintable where the user already is; the model's actions/chips cover it
            s = _Struct(here.rcsb, local)
            s.binds = bool(chem)
            structs, from_here = [s], True

    if chem and not from_here:
        structs = [_bind(s, fam, chem) for s in structs]
        if not any(s.binds for s in structs):
            # Nothing the model resolved binds it (or it resolved nothing): open
            # the best bound structure of the family instead.
            rep = resolve_representative(family=fam, ligand=chem)
            if rep:
                s = _Struct(rep[0], rep[1])
                s.binds = True
                structs = [s]
    if not structs and specs:
        # Variant/PTM tracks are master-indexed family annotations, so any chain of
        # the family displays them: prefer the scoped organism, else any.
        org = (specs[0].get("species_tax_ids") or [None])[0]
        rep = resolve_representative(family=fam, organism_id=org) or (
            resolve_representative(family=fam) if org else None)
        if rep:
            structs = [_Struct(rep[0], rep[1], org)]
    if not structs:
        return None

    uniq: List[_Struct] = []
    for s in structs:  # _bind may have swapped two organisms onto the same structure
        if all(x.rcsb != s.rcsb for x in uniq):
            uniq.append(s)
    primary, rest = uniq[0], uniq[1:1 + _MAX_ALIGNED]
    flabel = family_label(fam)
    tracks = [_annotation_track(sp) for sp in specs]

    def org(s: _Struct) -> str:
        return (chain_organism_name(s.rcsb, s.chain)
                or pretty_organism(organism_names.get(s.organism_id))  # type: ignore[arg-type]
                or s.rcsb)

    if rest:  # comparison: several structures of one family, opened aligned
        arrival: List[Dict[str, Any]] = []
        if chem and fam:
            arrival += [
                _binding_track(chem, fam, s.rcsb, f"{org(s)} {chem} site", _COMPARE_PALETTE[i % len(_COMPARE_PALETTE)])
                for i, s in enumerate([primary] + rest) if s.binds
            ]
            if primary.binds:
                arrival.append(_focus_site(chem, None))
        what = f"{chem} site" if chem else flabel
        names = " vs ".join(org(s) for s in [primary] + rest)
        return ActionCard(
            action="open_expert", rcsb_id=primary.rcsb, primary_chain=primary.chain, family=fam,
            aligned=[AlignedRef(rcsb_id=s.rcsb, auth_asym_id=s.chain) for s in rest if s.chain],
            label=f"Compare {what}: {names}"[:80],
            description=f"Open {', '.join(s.rcsb for s in [primary] + rest)} aligned on {flabel} in expert mode."[:160],
            arrival_actions=arrival + tracks,
        )

    if chem and primary.binds:
        arrival = ([_binding_track(chem, fam, primary.rcsb, f"{chem} binding site", _BINDING_TRACK_COLOR)] if fam else [])
        arrival.append(_focus_site(chem, primary.chain))
        return ActionCard(
            action="inspect_ligand", rcsb_id=primary.rcsb, chemical_id=chem,
            suggested_chain=primary.chain, family=fam,
            label=f"{chem} site on {flabel} · {primary.rcsb}"[:80],
            description=f"Open {primary.rcsb} in expert mode with the {chem} pocket on chain {primary.chain} highlighted."[:160],
            arrival_actions=arrival + tracks,
        )

    if specs:
        nouns = " and ".join("variants" if sp["kind"] == "variants" else "PTMs" for sp in specs)
        return ActionCard(
            action="open_expert", rcsb_id=primary.rcsb, primary_chain=primary.chain, family=fam,
            label=f"{flabel} {nouns} in {primary.rcsb}"[:80],
            description=f"Open {primary.rcsb} in expert mode with the {nouns} painted on {flabel}."[:160],
            arrival_actions=tracks,
        )

    is_map = bool(fam and fam.startswith("map_"))
    return ActionCard(
        action="open_structure", rcsb_id=primary.rcsb,
        focus_chains=[primary.chain] if primary.chain else None,
        label=(f"Open {primary.rcsb} with {flabel} bound" if is_map else f"Open {primary.rcsb}")[:80],
        description=(f"A structure containing {flabel} (chain {primary.chain})." if is_map
                     else f"A representative {flabel} structure ({primary.rcsb})."),
    )


def _filter_summary(f: Dict[str, Any], organism_names: Dict[int, str]) -> str:
    parts: List[str] = []
    if f.get("search"):
        parts.append(f'"{f["search"]}"')
    if f.get("has_ligand_ids"):
        parts.append("ligand " + "+".join(f["has_ligand_ids"]))
    if f.get("has_any_map"):
        parts.append("any MAP")
    if f.get("has_polymer_family"):
        parts.append(" + ".join(family_label(x) for x in f["has_polymer_family"]))
    if f.get("has_isotype"):
        parts.append("/".join(f["has_isotype"]))
    if f.get("source_organism_ids"):
        parts.append(", ".join(pretty_organism(organism_names.get(t)) or f"tax {t}" for t in f["source_organism_ids"]))
    if f.get("exp_method"):
        parts.append("/".join(str(m).lower() for m in f["exp_method"]))
    if f.get("resolution_max") is not None:
        parts.append(f"≤ {f['resolution_max']:g} Å")
    if f.get("resolution_min") is not None:
        parts.append(f"≥ {f['resolution_min']:g} Å")
    if f.get("year_min"):
        parts.append(f"since {f['year_min']}")
    if f.get("year_max"):
        parts.append(f"up to {f['year_max']}")
    if f.get("has_variants"):
        parts.append("with variants")
    return " · ".join(parts)


def _catalogue_cards(
    finds: List[Tuple[int, Dict[str, Any], int]], organism_names: Dict[int, str]
) -> Tuple[List[Tuple[int, ActionCard]], List[QuerySpec]]:
    """A browse card per distinct non-empty find_structures call, carrying EXACTLY
    the filters the count was computed with. With more calls than card slots, keep
    the first (the direct reading of the question) and the last (the most refined);
    the ones in between were the model feeling its way."""
    distinct: List[Tuple[int, Dict[str, Any], int]] = []
    seen: Set[str] = set()
    for idx, args, total in finds:
        filters = {k: v for k, v in args.items() if v not in (None, "", [], False)}
        key = repr(sorted(filters.items(), key=lambda kv: kv[0]))
        if filters and key not in seen:
            seen.add(key)
            distinct.append((idx, filters, total))
    if len(distinct) > _MAX_CATALOGUE_CARDS:
        distinct = [distinct[0], distinct[-1]]

    cards: List[Tuple[int, ActionCard]] = []
    queries: List[QuerySpec] = []
    for idx, filters, total in distinct:
        try:
            spec = StructureFilters(**filters)
        except Exception:
            continue  # a filter value the catalogue can't represent: no card rather than a wrong one
        qid = f"q{len(queries) + 1}"
        queries.append(QuerySpec(id=qid, target="structures", filters_structures=spec))
        cards.append((idx, ActionCard(
            action="open_catalogue", query_ref=qid,
            label=f"Browse {total} structure{'s' if total != 1 else ''}",
            description=_filter_summary(filters, organism_names)[:160] or None,
        )))
    return cards, queries


_KIND_WORDS = {
    "hydrogen_bond": "hydrogen bond", "weak_hydrogen_bond": "weak hydrogen bond", "ionic": "ionic",
    "cation_pi": "cation-pi", "pi_stacking": "pi stacking", "halogen_bond": "halogen bond",
    "hydrophobic": "hydrophobic", "metal_coordination": "metal coordination",
    "water_bridge": "water bridge", "covalent": "covalent",
}


def kind_words(kind: str) -> str:
    return _KIND_WORDS.get(kind, kind.replace("_", " "))


def _residue_contact_cards(
    lookups: List[Tuple[int, Dict[str, Any]]], n_queries: int
) -> Tuple[List[Tuple[int, ActionCard]], List[QuerySpec]]:
    """A browse card per get_residue_contacts lookup that found entries: the
    catalogue opened on exactly those entries."""
    cards: List[Tuple[int, ActionCard]] = []
    queries: List[QuerySpec] = []
    seen: Set[Tuple[str, ...]] = set()
    for idx, res in lookups:
        ids = [str(i).upper() for i in res.get("_entry_ids") or []]
        if not ids or tuple(ids) in seen:
            continue
        seen.add(tuple(ids))
        qid = f"q{n_queries + len(queries) + 1}"
        queries.append(QuerySpec(id=qid, target="structures", filters_structures=StructureFilters(rcsb_ids=ids)))
        who = res.get("chemical_id") or "ligands"
        kinds = ", ".join(kind_words(k) for k in res.get("kinds") or [])
        cards.append((idx, ActionCard(
            action="open_catalogue", query_ref=qid,
            label=f"Browse {len(ids)} structure{'s' if len(ids) != 1 else ''}",
            description=(f"{who} in contact with {family_label(res.get('family'))} position {res.get('master_index')}"
                         + (f" · {kinds}" if kinds else ""))[:160],
        )))
        if len(cards) == _MAX_CATALOGUE_CARDS:
            break
    return cards, queries


def derive_cards(
    tool_results: List[Dict[str, Any]],
    organism_names: Optional[Dict[int, str]] = None,
    here: Optional[Here] = None,
) -> Tuple[List[ActionCard], List[QuerySpec]]:
    """Navigation cards (+ the catalogue queries they reference) for a turn, in
    the order the model first looked each thing up: what it asked for first is
    what the question was mainly about."""
    organism_names = organism_names or {}
    fams: Dict[Optional[str], _FamilyTurn] = {}
    first: Dict[Optional[str], int] = {}          # family -> index of its first lookup
    partners: List[Tuple[int, str]] = []
    finds: List[Tuple[int, Dict[str, Any], int]] = []
    residue_lookups: List[Tuple[int, Dict[str, Any]]] = []

    def turn(fam: Optional[str], idx: int) -> _FamilyTurn:
        first.setdefault(fam or None, idx)
        return fams.setdefault(fam or None, _FamilyTurn())

    for idx, tr in enumerate(tool_results):
        tool, args, res = _ok(tr)
        if tool == "resolve_structure":
            if res.get("found") and res.get("rcsb_id"):
                ft = turn(args.get("family"), idx)
                ft.add_struct(_Struct(res["rcsb_id"], res.get("auth_asym_id"), args.get("organism_id")))
                if args.get("ligand"):
                    ft.add_chem(args["ligand"])
        elif tool in ("get_binding_site", "get_binding_contacts"):
            found = res.get("found") if tool == "get_binding_site" else bool(res.get("distinct_positions"))
            chem = binding_chem(tool, args, res)
            if found and chem:
                turn(args.get("family") or res.get("family"), idx).add_chem(chem)
        elif tool in _ANNOTATION_TOOLS:
            spec = annotation_spec(tool, args, res)
            if spec:
                turn(spec["family"], idx).specs[spec["kind"]] = spec
        elif tool == "get_partner_binding_site":
            mf = args.get("map_family") or res.get("map_family")
            if res.get("found") and mf and all(m != mf for _i, m in partners):
                partners.append((idx, mf))
        elif tool == "find_structures":
            if res.get("total_count"):
                finds.append((idx, args, int(res["total_count"])))
        elif tool == "get_residue_contacts":
            residue_lookups.append((idx, res))

    ranked: List[Tuple[int, ActionCard]] = []
    for fam, ft in fams.items():
        card = _family_card(fam, ft, organism_names, here)
        if card:
            ranked.append((first[fam], card))
    for idx, mf in partners:
        if mf in fams:
            continue  # the model already resolved a structure of this MAP
        rep = resolve_representative(family=mf)
        if rep:
            ft = _FamilyTurn()
            ft.add_struct(_Struct(rep[0], rep[1]))
            card = _family_card(mf, ft, organism_names)
            if card:
                ranked.append((idx, card))
    browse, queries = _catalogue_cards(finds, organism_names)
    ranked += browse
    in_contact, contact_queries = _residue_contact_cards(residue_lookups, len(queries))
    ranked += in_contact
    queries += contact_queries

    cards = [c for _i, c in sorted(ranked, key=lambda ic: ic[0])][:MAX_DERIVED_CARDS]
    used = {c.query_ref for c in cards if c.query_ref}
    return cards, [q for q in queries if q.id in used]


# ---------------------------------------------------------------------------
# Entities: looked-up positions grounded onto the structure in view
# ---------------------------------------------------------------------------

# Tools whose results carry master positions, and the category each one's
# residues belong to (the frontend tints binding / interface / PTM / variant
# residues distinctly).
_POSITION_TOOLS = {
    "get_binding_site": "binding",
    "get_partner_binding_site": "interface",
    "get_binding_contacts": "binding",
    "get_residue_contacts": "binding",
    "count_modifications": "modification",
    "count_variants": "variant",
}
_POSITION_CAP = 40


def _collapse_runs(pairs: List[Tuple[int, int]]) -> List[Tuple[int, int, int]]:
    """Collapse contiguous auth_seq_id runs so a span like 423-444 becomes one
    range, not 22 isolated numbers. `pairs` are (master, auth); returns
    (start_auth, end_auth, master_of_start) per run, sorted by auth."""
    runs: List[Tuple[int, int, int]] = []
    for master, auth in sorted(pairs, key=lambda p: p[1]):
        if runs and auth == runs[-1][1] + 1:
            s, _e, m0 = runs[-1]
            runs[-1] = (s, auth, m0)
        else:
            runs.append((auth, auth, master))
    return runs


def derive_entities(
    tool_results: List[Dict[str, Any]],
    rcsb_id: Optional[str],
    chains: Dict[str, Optional[str]],
    prefer_chain: Optional[str] = None,
    residue_runs: bool = True,
) -> List[EntityRef]:
    """Ground every master position the turn looked up onto the structure in view
    (`rcsb_id`, with `chains` = {auth_asym_id: family}) and return it as entities
    the frontend can highlight. Positions with no residue on that chain (gap /
    unmodeled) are dropped, never invented.

    Per position-returning lookup whose family the structure shows:
      - residue_range entities, contiguous runs collapsed (skipped when
        `residue_runs` is False -- the structure page renders every entity as a
        pill, and one pill per residue is noise there);
      - a `region` entity per NAMED structural region with >= 2 of the residues;
      - for a ligand or MAP-partner lookup, one `residue_set` for the whole site.
    """
    rcsb = (rcsb_id or "").upper()
    if not rcsb or not chains:
        return []
    # family -> the chain that shows it: the active chain if it matches, else the first.
    fam_to_chain: Dict[str, str] = {}
    ordered = ([prefer_chain] if prefer_chain in chains else []) + [a for a in chains if a != prefer_chain]
    for aid in ordered:
        fam = chains.get(aid)
        if fam and fam not in fam_to_chain:
            fam_to_chain[fam] = aid

    # A turn often counts variants/PTMs broadly and then again with the filter the
    # question was really about. Only the last non-empty count per (tool, family)
    # is highlighted -- the same "most refined wins" rule the cards use.
    last_count: Dict[Tuple[str, Any], int] = {}
    for i, tr in enumerate(tool_results):
        tool, _args, res = _ok(tr)
        if tool in _ANNOTATION_TOOLS and res.get("positions"):
            last_count[(tool, res.get("family"))] = i

    out: List[EntityRef] = []
    seen: Set[Tuple[str, int]] = set()
    site_seen: Set[Tuple[str, str]] = set()
    region_seen: Set[Tuple[str, str]] = set()
    for i, tr in enumerate(tool_results):
        tool, args, res = _ok(tr)
        if tool in _ANNOTATION_TOOLS and last_count.get((tool, res.get("family"))) != i:
            continue
        category = _POSITION_TOOLS.get(tool)
        fam = res.get("family")
        positions = res.get("positions") or []
        aid = fam_to_chain.get(fam) if fam else None
        if not category or not aid or not positions:
            continue
        grounded = ground_master_positions(rcsb, aid, fam, list(positions)[:_POSITION_CAP])
        pairs = [(m, a) for m, a in grounded.items() if a is not None]
        if not pairs:
            continue
        auth_positions = sorted({a for _, a in pairs})

        if residue_runs:
            new_pairs = [(m, a) for m, a in pairs if (aid, a) not in seen]  # first lookup wins a residue
            seen.update((aid, a) for _m, a in new_pairs)
            for start, end, m0 in _collapse_runs(new_pairs):
                out.append(EntityRef(
                    kind="residue_range", auth_asym_id=aid, family=fam,
                    master_index=m0, start=start, end=end, category=category,
                ))

        by_region: Dict[str, List[int]] = {}
        for m, a in pairs:
            lab = assign_region(fam, m)
            if lab:
                by_region.setdefault(lab, []).append(a)
        for lab, auths in by_region.items():
            uniq = sorted(set(auths))
            if len(uniq) < 2 or (aid, lab) in region_seen:
                continue
            region_seen.add((aid, lab))
            out.append(EntityRef(
                kind="region", auth_asym_id=aid, family=fam,
                label=lab, positions=uniq, category=category,
            ))

        chem = binding_chem(tool, args, res)
        if chem and (aid, chem.upper()) not in site_seen:
            site_seen.add((aid, chem.upper()))
            out.append(EntityRef(
                kind="residue_set", auth_asym_id=aid, family=fam,
                chemical_id=chem.upper(), positions=auth_positions, category="binding",
            ))
        map_fam = (args.get("map_family") or res.get("map_family")) if tool == "get_partner_binding_site" else None
        if map_fam and (aid, map_fam) not in site_seen:
            site_seen.add((aid, map_fam))
            out.append(EntityRef(
                kind="residue_set", auth_asym_id=aid, family=fam,
                positions=auth_positions, category="interface", label=family_label(map_fam),
            ))
    return out


# ---------------------------------------------------------------------------
# Chips: tracks offered in place, when the user is already where a card would go
# ---------------------------------------------------------------------------

def derive_chips(tool_results: List[Dict[str, Any]], here: Optional[Here]) -> List[Tuple[str, Dict[str, Any]]]:
    """(label, action) chips for the structure page. When the expert view is
    already open on the family a variant/PTM count was about, _family_card makes
    no card (there is nowhere to navigate to); the same track is offered here
    instead, with exactly the scoping the count ran with. Last count per kind
    wins, as for cards."""
    if here is None:
        return []
    specs: Dict[Tuple[str, str], Dict[str, Any]] = {}
    for tr in tool_results:
        spec = annotation_spec(*_ok(tr))
        if spec and here.showing(spec["family"]):
            specs[(spec["family"], spec["kind"])] = spec
    return [(f"Show {_annotation_track_label(sp)} on the alignment", _annotation_track(sp)) for sp in specs.values()]


# ---------------------------------------------------------------------------
# Chain pills
# ---------------------------------------------------------------------------

_MAX_CHAIN_PILLS = 6
# "chain A", "chains **B** and **D**", "chains A/B, C": the word, then a list of ids.
_CHAIN_ID = r"\**[A-Za-z0-9]{1,4}\**"
_CHAIN_MENTION = re.compile(
    rf"\bchains?\s+(?:(?:are|is)\s+)?({_CHAIN_ID}(?:\s*(?:,|/|&|\band\b)\s*{_CHAIN_ID})*)", re.IGNORECASE)
_CHAIN_LIST_SEP = re.compile(r"\s*(?:,|/|&|\band\b)\s*")


def _mentioned_chains(text: str) -> List[str]:
    """Chain ids named after the word "chain(s)". In a list, an unbolded all-lowercase
    item after the first is taken for prose ("chain B and a second copy"), not an id."""
    out: List[str] = []
    for m in _CHAIN_MENTION.finditer(text or ""):
        for i, raw in enumerate(_CHAIN_LIST_SEP.split(m.group(1))):
            tok = raw.strip("*")
            if i > 0 and tok.islower() and tok.isalpha() and not raw.startswith("*"):
                break
            out.append(tok)
    return out


def derive_chain_entities(
    answer: Optional[str],
    actions: List[Dict[str, Any]],
    chains: Dict[str, Optional[str]],
) -> List[EntityRef]:
    """A hoverable chain entity for every chain of the structure in view that the
    turn pointed at: chains its viewer actions (applied or offered) act on, then
    chains the answer names ("alpha-tubulin is chain A"). `chains` is the real
    {auth_asym_id: family} map, so a pill can only ever point at a chain that
    exists, and its family comes from the database, not from the prose."""
    if not chains:
        return []
    picked: List[str] = []

    def pick(cid: Any) -> None:
        if isinstance(cid, str) and cid in chains and cid not in picked:
            picked.append(cid)

    for a in actions:
        args = a.get("args") or {}
        pick(args.get("auth_asym_id"))
        for p in args.get("partner_auth_asym_ids") or []:
            pick(p)
    for tok in _mentioned_chains(answer or ""):
        pick(tok)
    return [EntityRef(kind="chain", auth_asym_id=c, family=chains.get(c)) for c in picked[:_MAX_CHAIN_PILLS]]


__all__ = [
    "derive_cards", "derive_chain_entities", "derive_chips", "derive_entities", "family_label",
    "track_for_lookup", "Here", "MAX_DERIVED_CARDS",
]
