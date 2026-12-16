"""Pydantic models for molstar viewer actions.

Each class is one tool the LLM can call. The translator walks the list in
`VIEWER_ACTION_MODELS`, renders each as a tool spec, and lets the model emit
ONE OR MORE tool calls per user turn (so "hide B and zoom to A" becomes two
actions). The frontend executes them in order against its `MolstarInstance`.

Field names mirror the frontend method arguments verbatim, so the frontend
dispatcher is a dumb switch on `type`.
"""
from __future__ import annotations

import json as _json
import re
from typing import Annotated, Any, List, Literal, Optional, Tuple, Type, Union

from pydantic import BaseModel, Field, field_validator

from api.nl_translator.global_actions import EntityRef, ActionCard


# ---------------------------------------------------------------------------
# Small field normalizers shared across action models. Kept permissive: they
# repair common case/format slips (lowercase ligand ids, bare family names,
# malformed hex) instead of rejecting, so a cosmetic mistake never drops an
# otherwise-valid action. Genuinely unrecognizable families still raise (the
# action is dropped with a reason rather than silently querying nothing).
# ---------------------------------------------------------------------------

def _normalize_family(v: Any) -> Any:
    if not isinstance(v, str):
        return v
    s = v.strip().lower().replace("-", "_").replace(" ", "_")
    if s.startswith("tubulin_"):
        core = s[len("tubulin_"):]
    elif s.endswith("_tubulin"):
        core = s[: -len("_tubulin")]
    else:
        core = s
    if re.fullmatch(r"[a-z0-9]+", core):
        return "tubulin_" + core
    raise ValueError(f"unrecognized tubulin family: {v!r}")


def _normalize_chem(v: Any) -> Any:
    return v.strip().upper() if isinstance(v, str) else v


def _normalize_hex_color(v: Any) -> str:
    if not isinstance(v, str):
        return "#888888"
    s = v.strip()
    if not s.startswith("#"):
        s = "#" + s
    body = s[1:]
    if re.fullmatch(r"[0-9A-Fa-f]{3}", body):  # #RGB -> #RRGGBB
        s = "#" + "".join(c * 2 for c in body)
    return s.upper() if re.fullmatch(r"#[0-9A-Fa-f]{6}", s) else "#888888"


class _FamilyValidatedSpec(BaseModel):
    """Mixin: normalize the `family` field of any track spec that has one."""

    @field_validator("family", mode="before", check_fields=False)
    @classmethod
    def _vf_family(cls, v: Any) -> Any:
        return _normalize_family(v)


# ---------------------------------------------------------------------------
# Camera / focus
# ---------------------------------------------------------------------------

class FocusChain(BaseModel):
    """Zoom the camera to a polymer chain."""
    auth_asym_id: str = Field(..., description="Author asym id, e.g. 'A'.")


class FocusResidue(BaseModel):
    """Zoom the camera to a single residue on a chain."""
    auth_asym_id: str
    auth_seq_id: int = Field(..., description="Author sequence id of the residue.")


class FocusResidueRange(BaseModel):
    """Zoom the camera to a contiguous residue range (inclusive)."""
    auth_asym_id: str
    start: int
    end: int


class ClearFocus(BaseModel):
    """Reset the camera to the default full-structure view."""
    pass


# ---------------------------------------------------------------------------
# Visibility
# ---------------------------------------------------------------------------

class SetChainVisibility(BaseModel):
    """Show or hide a single polymer chain."""
    auth_asym_id: str
    visible: bool
    # The assistant's orchestrator may send two more keys, which it fills itself
    # from the model's `on` (a structure number on stage in expert view): `view`,
    # that number, and `rcsb_id` when the chain belongs to ANOTHER entry aligned
    # onto the reference (auth_asym_id is then that entry's own chain). They are
    # not declared here because this class is also rendered as a tool for the
    # older translators; the action's args are passed on as written.


class IsolateChain(BaseModel):
    """Hide every chain except the one named. Ligands kept by default."""
    auth_asym_id: str
    keep_ligands: bool = True


# ---------------------------------------------------------------------------
# Highlight (transient glow, non-mutating)
# ---------------------------------------------------------------------------

class HighlightChain(BaseModel):
    """Glow-highlight an entire chain. Pair with ClearHighlight to remove."""
    auth_asym_id: str


class HighlightResidueRange(BaseModel):
    """Glow-highlight a contiguous residue range."""
    auth_asym_id: str
    start: int
    end: int


class ClearHighlight(BaseModel):
    """Remove all transient highlights."""
    pass


# ---------------------------------------------------------------------------
# Alignment — add another organism's chain to the current expert-mode view.
# ---------------------------------------------------------------------------

class AlignChain(BaseModel):
    """Add another organism's chain to the CURRENT expert-mode alignment — a new
    aligned row in the MSA plus a ghost overlay in 3D, keeping everything already
    loaded. Use when the user asks to add / load / include another organism's
    sequence or structure while in expert (monomer) mode (e.g. "add a bovine
    sequence", "also show human alpha", "compare with yeast tubulin"). Do NOT
    navigate away and do NOT ask for clarification — this adds in place.

    Express the organism as an NCBI tax id; the backend resolves it to a real
    structure + chain of the active family. Leave rcsb_id / auth_asym_id null.
    """
    organism_id: Optional[int] = Field(
        default=None,
        description="NCBI tax id of the organism to add (e.g. 9606 human, 9913 cattle/bovine, 4932 yeast). Backend resolves it to a real structure+chain of the active family.",
    )
    family: Optional[str] = Field(
        default=None,
        description="Tubulin family; leave null to use the active chain's family from view_context.",
    )
    # Server-filled after resolution; the model leaves these null.
    rcsb_id: Optional[str] = None
    auth_asym_id: Optional[str] = None


# ---------------------------------------------------------------------------
# Annotation tracks — chain-independent aux rows painted on MSA master columns.
#
# TrackSpec mirrors api/routers/router_annotations.py:VariantFilterSpec /
# ModificationFilterSpec / BindingContactFilterSpec. We re-declare here (rather
# than import) to keep viewer_actions.py independent of routers, matching the
# pattern used for EntityRef/ActionCard. Kept narrow on purpose — the LLM
# should not need to think about every filter; the truly load-bearing fields
# are family + (modification_types | chemical_ids | species_tax_ids | etc.).
# ---------------------------------------------------------------------------

class VariantSpec(_FamilyValidatedSpec):
    kind: Literal['variants'] = 'variants'
    family: str = Field(..., description="e.g. 'tubulin_alpha', 'tubulin_beta'")
    wild_type_aas: Optional[List[str]] = None
    observed_aas: Optional[List[str]] = None
    substitution_pairs: Optional[List[Tuple[str, str]]] = None
    indel_present: Optional[bool] = None
    sources: Optional[List[Literal['structural', 'literature']]] = None
    uniprot_ids: Optional[List[str]] = None
    species_names: Optional[List[str]] = Field(
        None, description="Text species match (e.g. 'H. sapiens'). Prefer species_tax_ids for structural variants."
    )
    species_tax_ids: Optional[List[int]] = Field(
        None, description="NCBI tax ids; restricts structural variants by entity src_organism_ids (e.g. [9606])."
    )
    position_range: Optional[Tuple[int, int]] = None
    positions: Optional[List[int]] = Field(
        None, description="Restrict to specific master indices (e.g. residues of a binding site)."
    )
    co_occurs_with_mod_type: Optional[List[str]] = None
    phenotype_contains: Optional[List[str]] = Field(
        None, description="Case-insensitive substring search; OR within array. Useful with literature variants."
    )


class ModificationSpec(_FamilyValidatedSpec):
    kind: Literal['modifications'] = 'modifications'
    family: str
    modification_types: Optional[List[str]] = Field(
        None, description="e.g. ['phosphorylation', 'acetylation', 'polyglutamylation']"
    )
    uniprot_ids: Optional[List[str]] = None
    species_tax_ids: Optional[List[int]] = Field(
        None, description="NCBI tax ids; modifications carry tax_id directly."
    )
    species_names: Optional[List[str]] = None
    position_range: Optional[Tuple[int, int]] = None
    positions: Optional[List[int]] = None
    co_occurs_with_variant: Optional[bool] = None
    evidence_source: Optional[List[str]] = None
    phenotype_contains: Optional[List[str]] = None


class BindingContactSpec(_FamilyValidatedSpec):
    kind: Literal['binding_contacts'] = 'binding_contacts'
    family: str
    chemical_ids: List[str] = Field(..., description="Ligand chem comp ids (e.g. ['TA1', 'GTP', 'TXL']).")
    structure_ids: Optional[List[str]] = None
    positions: Optional[List[int]] = None

    @field_validator("chemical_ids", mode="before")
    @classmethod
    def _upper_chems(cls, v: Any) -> Any:
        return [_normalize_chem(x) for x in v] if isinstance(v, list) else v


class StageChainRef(BaseModel):
    """One chain on stage in expert view: the reference chain of the loaded
    entry, or a chain of another entry aligned onto it."""
    rcsb_id: str
    auth_asym_id: str


TrackSpec = Annotated[
    Union[VariantSpec, ModificationSpec, BindingContactSpec],
    Field(discriminator='kind'),
]


class AddAnnotationTrack(BaseModel):
    """Add a chain-independent annotation row to the MSA aux panel. The track
    paints master columns matching `spec` (variants / PTMs / ligand contacts)
    on every displayed chain of `spec.family` and colors the corresponding 3D
    residues on the primary chain. Expert (monomer) view only.

    Use for organism-scoped, family-scoped, or site-scoped annotation overlays:
    "Show PTMs in human alpha tubulin associated with fibrosis", "Where does GTP
    bind on alpha tubulin?", "Compare the GTP site in human vs Toxoplasma" (emit
    two tracks with distinct colors).

    Do NOT navigate away. Do NOT ask for clarification when the request is a
    direct annotation overlay request — emit the track. Multiple AddAnnotationTrack
    calls in a single response are encouraged for comparative queries (one per
    organism / one per ligand / etc.) — pick distinct colors.

    Pick a short human-readable label (e.g. "PTMs · human · fibrosis", "GTP site"
    "GTP site · Toxoplasma"). The user sees this in the MSA labels.
    """
    label: str = Field(..., description="Short label shown in the MSA aux panel (<= 40 chars).")
    spec: TrackSpec = Field(..., description="The typed filter spec; discriminated by 'kind'.")
    color: str = Field(
        ..., description="Hex color (e.g. '#E74C3C'). For comparative tracks, pick visually distinct colors."
    )
    description: Optional[str] = Field(
        None, description="One-sentence rationale for grounding (not shown in UI)."
    )
    # Server-filled, never written by the model: limits the track's 3D paint to
    # these chains on stage (the model writes `on`, a structure number). Without
    # it the track paints every visible chain of its family.
    chains: Optional[List[StageChainRef]] = None
    # "count": shade each position by how many records the track has there
    # (pale = few, dark = many) instead of the one flat `color`. Variant and
    # PTM tracks only.
    color_by: Optional[Literal["count"]] = None

    @field_validator("spec", mode="before")
    @classmethod
    def _parse_spec_if_string(cls, v: Any) -> Any:
        # Some LLM/tool runtimes hand nested-object tool args back as escaped
        # JSON strings instead of dicts. Decode here so the discriminated
        # union still picks the right variant.
        if isinstance(v, str):
            try:
                return _json.loads(v)
            except (ValueError, TypeError):
                pass
        return v

    @field_validator("color", mode="before")
    @classmethod
    def _norm_color(cls, v: Any) -> str:
        # Color is cosmetic — normalize a malformed hex (or fall back to grey)
        # rather than drop the whole track over it.
        return _normalize_hex_color(v)


class RemoveAnnotationTrack(BaseModel):
    """Remove an existing annotation track from the MSA. Substring-matches
    against existing track labels (case-insensitive). Use when the user asks to
    'hide', 'remove', 'drop', or 'clear' a specific track."""
    label_match: str = Field(
        ...,
        description=(
            "Substring of the track label to remove (case-insensitive). E.g. 'GTP site' "
            "matches both 'GTP site' and 'GTP site · Toxoplasma'."
        ),
    )


class FocusBindingSite(BaseModel):
    """Focus the camera + draw the binding-site representation for a named
    ligand on a loaded chain, using contact data already fetched per chain
    (no extra round trip). Also jumps the MSA viewport to the contact range.

    Use whenever the user asks to:
      - "focus / show / highlight the <ligand> binding site"
      - "compare X site in human vs Y" (after AlignChain, focus the site on the
        primary/active chain so the alignment context is visually anchored)
      - "where does <ligand> bind" — when the ligand IS bound on the loaded
        structure (if it isn't, use the highlight + nav-card pattern instead).

    Required: chemical_id (e.g. 'GTP', 'TA1', 'LOC'). Optional auth_asym_id —
    defaults to the active monomer chain from view_context.
    """
    chemical_id: str = Field(..., description="Ligand chem comp id, e.g. 'GTP', 'TA1', 'LOC'.")
    auth_asym_id: Optional[str] = Field(
        default=None,
        description="Chain to focus the binding site on. Defaults to active_monomer_chain.",
    )

    @field_validator("chemical_id", mode="before")
    @classmethod
    def _upper_chem(cls, v: Any) -> Any:
        return _normalize_chem(v)


class ShowChainInterface(BaseModel):
    """Draw the REAL non-covalent contacts between a chain and the chains around
    it, computed live from the loaded structure. Unlike AddAnnotationTrack this
    needs NO MSA / master-index track, so it works in BOTH easy and expert mode.

    Use for "where does <X> bind / show the interface / show the contacts" when
    X is a chain that is ACTUALLY PRESENT in the loaded structure — most
    importantly a MAP/partner protein (EB, stathmin, kinesin, a motor, etc.)
    sitting on the tubulin lattice, but also a tubulin chain's contacts with its
    neighbours. Find the chain with get_structure_chains first (match the
    partner family), then pass its auth_asym_id. Optionally pass
    partner_auth_asym_ids (the chains it contacts, e.g. the tubulin chains) to
    scope the drawing; omit to use every other chain.

    Do NOT use this for a small-molecule LIGAND — use FocusBindingSite for that.
    If the partner is NOT in the loaded structure, do not fake it here; fall back
    to a card / honest text.
    """
    auth_asym_id: str = Field(..., description="Chain whose interface to draw, e.g. the MAP/partner chain.")
    partner_auth_asym_ids: Optional[List[str]] = Field(
        default=None,
        description="Restrict contacts to these chains (e.g. the tubulin chains). Omit = every other chain.",
    )


# ---------------------------------------------------------------------------
# View verbs: how things are drawn, the camera, undo. Each one is a patch: it
# changes what it names and leaves the rest of the view alone. They are kept in
# their own registry (VIEW_VERB_MODELS) so the legacy /nl_query translators,
# which render VIEWER_ACTION_MODELS as tools, do not pick them up.
#
# `auth_asym_ids` is always an explicit list on the wire. The model may write
# "all", a family or a list under `chains`; the orchestrator resolves that
# against the chain map before validation (see _resolve_chain_targets).
# ---------------------------------------------------------------------------

ChainReprName = Literal["cartoon", "surface", "ball_and_stick", "spacefill"]

_REPR_SYNONYMS = {
    "cartoon": "cartoon", "ribbon": "cartoon", "ribbons": "cartoon", "default": "cartoon",
    "surface": "surface", "molecular_surface": "surface", "gaussian_surface": "surface",
    "ball_and_stick": "ball_and_stick", "ballandstick": "ball_and_stick", "ball_stick": "ball_and_stick",
    "sticks": "ball_and_stick", "stick": "ball_and_stick", "licorice": "ball_and_stick",
    "spacefill": "spacefill", "space_filling": "spacefill", "spheres": "spacefill",
    "sphere": "spacefill", "cpk": "spacefill", "vdw": "spacefill",
}

_COLOR_NAMES = {
    "red": "#E53935", "blue": "#1E88E5", "green": "#43A047", "yellow": "#FDD835",
    "orange": "#FB8C00", "purple": "#8E24AA", "violet": "#8E24AA", "pink": "#EC407A",
    "magenta": "#D81B60", "cyan": "#00ACC1", "teal": "#00897B", "lime": "#C0CA33",
    "gold": "#FFB300", "brown": "#6D4C41", "salmon": "#FF8A65", "navy": "#283593",
    "white": "#FFFFFF", "black": "#212121", "grey": "#9E9E9E", "gray": "#9E9E9E",
}
_DEFAULT_COLOR_WORDS = {"default", "reset", "original", "none", "family", "auto"}


def _normalize_repr(v: Any) -> Any:
    if not isinstance(v, str):
        return v
    key = re.sub(r"[\s\-]+", "_", v.strip().lower())
    return _REPR_SYNONYMS.get(key, key)


def _normalize_color_or_default(v: Any) -> Optional[str]:
    """'#RRGGBB' for a hex or a plain colour name; None for the family default.
    Unlike a track colour this is the whole point of the action, so an
    unrecognized colour is an error rather than a silent grey."""
    if v is None:
        return None
    if not isinstance(v, str):
        raise ValueError("color must be a string")
    s = v.strip().lower()
    if s in _DEFAULT_COLOR_WORDS or not s:
        return None
    if s in _COLOR_NAMES:
        return _COLOR_NAMES[s]
    body = s[1:] if s.startswith("#") else s
    if re.fullmatch(r"[0-9a-f]{3}", body):
        body = "".join(c * 2 for c in body)
    if re.fullmatch(r"[0-9a-f]{6}", body):
        return "#" + body.upper()
    raise ValueError(f"unrecognized color: {v!r}")


class SetChainRepresentation(BaseModel):
    """Change how one or more chains are drawn; colour and visibility are kept."""
    auth_asym_ids: List[str] = Field(..., min_length=1)
    representation: ChainReprName

    @field_validator("representation", mode="before")
    @classmethod
    def _v_repr(cls, v: Any) -> Any:
        return _normalize_repr(v)


class SetChainColor(BaseModel):
    """Colour one or more chains. color=None restores the family colour."""
    auth_asym_ids: List[str] = Field(..., min_length=1)
    color: Optional[str] = None

    @field_validator("color", mode="before")
    @classmethod
    def _v_color(cls, v: Any) -> Optional[str]:
        return _normalize_color_or_default(v)


class SetLigandVisibility(BaseModel):
    """Show or hide every copy of a ligand; chemical_id 'ALL' means every ligand."""
    chemical_id: str
    visible: bool

    @field_validator("chemical_id", mode="before")
    @classmethod
    def _v_chem(cls, v: Any) -> Any:
        return _normalize_chem(v)


class ShowResidues(BaseModel):
    """Draw a residue range of a chain on top of the current view and keep it
    until ClearShownResidues. Author numbering, as the user gave it."""
    auth_asym_id: str
    start: int
    end: int
    representation: ChainReprName = "ball_and_stick"

    @field_validator("representation", mode="before")
    @classmethod
    def _v_repr(cls, v: Any) -> Any:
        return _normalize_repr(v)


class ResidueTarget(BaseModel):
    """Residues of one chain: a list of the structure's own residue numbers,
    residue types (three-letter codes), or both (then both must hold)."""
    auth_asym_id: str
    auth_seq_ids: Optional[List[int]] = None
    residue_names: Optional[List[str]] = None
    color: Optional[str] = None  # "#RRGGBB" for this target alone (colour by value); else the action's colour
    # Set on a target that is a chain of ANOTHER entry on stage (aligned onto the
    # reference): auth_asym_id and auth_seq_ids are then that entry's own. Absent
    # for the loaded structure. `view` is the structure's number on stage.
    rcsb_id: Optional[str] = None
    view: Optional[int] = None


class StyleResidues(BaseModel):
    """Draw residue SETS on top of the current view and keep them until
    ClearShownResidues. This is the resolved form the viewer takes; the model
    writes {result, site_of, residue_names, start, end, chains} and
    selection.resolve_style_residues turns that into `targets`."""
    targets: List[ResidueTarget] = Field(..., min_length=1)
    representation: ChainReprName = "ball_and_stick"
    color: Optional[str] = None
    color_by: Optional[str] = None  # set when the targets carry their own colours ("count")
    contact: Optional[str] = None   # "interacting" when a site_of set holds only the typed contacts
    label: Optional[str] = None
    note: Optional[str] = None

    @field_validator("representation", mode="before")
    @classmethod
    def _v_repr(cls, v: Any) -> Any:
        r = _normalize_repr(v)
        return "ball_and_stick" if r == "cartoon" else r  # a cartoon fragment would sit inside the chain's own

    @field_validator("color", mode="before")
    @classmethod
    def _v_color(cls, v: Any) -> Optional[str]:
        return _normalize_color_or_default(v)


class IsolateResidues(StyleResidues):
    """Show ONLY these residue sets: they are drawn as StyleResidues draws them,
    and every chain is hidden, with every ligand that is not in `keep_ligands`
    ("all", or chemical ids). Same resolved form as StyleResidues. A cartoon is
    allowed here, since the chain's own is hidden."""
    keep_ligands: Union[Literal["all"], List[str]] = Field(default_factory=list)

    @field_validator("representation", mode="before")
    @classmethod
    def _v_repr(cls, v: Any) -> Any:
        return _normalize_repr(v)


class ClearShownResidues(BaseModel):
    """Remove everything ShowResidues and StyleResidues drew."""
    pass


class RotateCamera(BaseModel):
    """Turn the view about a screen axis. y: left/right (positive = to the right),
    x: up/down (positive = top toward the viewer), z: roll."""
    axis: Literal["x", "y", "z"] = "y"
    degrees: float = Field(90, ge=-360, le=360)


class ZoomCamera(BaseModel):
    """factor > 1 zooms in, < 1 zooms out."""
    factor: float = Field(..., gt=0.1, le=10)


class SetSpin(BaseModel):
    """Start or stop a slow continuous rotation."""
    enabled: bool = True


class ResetView(BaseModel):
    """Back to the default view: default styles and colours, nothing extra drawn,
    everything visible, no spin, camera reset."""
    pass


class UndoLastChange(BaseModel):
    """Undo the previous view change."""
    pass


VIEW_VERB_MODELS: List[Type[BaseModel]] = [
    SetChainRepresentation,
    SetChainColor,
    SetLigandVisibility,
    ShowResidues,
    StyleResidues,
    IsolateResidues,
    ClearShownResidues,
    RotateCamera,
    ZoomCamera,
    SetSpin,
    ResetView,
    UndoLastChange,
]

# Verbs whose chain argument is resolved from "all" / a family / a list.
CHAIN_TARGET_VERBS = {"SetChainRepresentation", "SetChainColor"}


# ---------------------------------------------------------------------------
# Clarification — no-op action, frontend renders the question.
# ---------------------------------------------------------------------------

class RequestClarification(BaseModel):
    """Ask the user a clarifying question instead of taking any action."""
    question: str = Field(..., description="One-sentence question for the user.")


# ---------------------------------------------------------------------------
# Entity surfacing — companion tool that names the things the LLM acted on.
# Not a viewer action (it changes nothing in molstar). The frontend renders
# these as interactive pills with bidirectional sync to the viewer.
# ---------------------------------------------------------------------------

class MentionEntities(BaseModel):
    """Surface the chains / residues / ranges / ligands the user should see as
    interactive pills. Call ONCE per response, alongside your viewer-action
    tool calls. Do not duplicate entities already implied by actions — just
    list the things you want surfaced for hover/click in the side panel.
    """
    entities: List[EntityRef] = Field(
        default_factory=list,
        description="Up to 6 entities to render as pills.",
    )


class EmitNavigationCard(BaseModel):
    """Use INSTEAD of viewer actions when the user's intent is navigation —
    they're asking about other structures, want to browse the catalogue, or
    want to switch to a different PDB entry. The card uses the same vocabulary
    as the global front-page endpoint and routes the user away from this
    structure page. Pick ONE card and skip all action tools.
    """
    card: ActionCard = Field(
        ...,
        description=(
            "A single ActionCard. Typical choices on a structure page: "
            "open_catalogue (browse), open_structure (different PDB), or "
            "open_expert (different chain or alignment). Pick the most "
            "specific that fits the user's intent."
        ),
    )


# ---------------------------------------------------------------------------
# Registry — drives tool generation in both translator impls.
# ---------------------------------------------------------------------------

VIEWER_ACTION_MODELS: List[Type[BaseModel]] = [
    FocusChain,
    FocusResidue,
    FocusResidueRange,
    ClearFocus,
    SetChainVisibility,
    IsolateChain,
    HighlightChain,
    HighlightResidueRange,
    ClearHighlight,
    AlignChain,
    AddAnnotationTrack,
    RemoveAnnotationTrack,
    FocusBindingSite,
    ShowChainInterface,
    MentionEntities,
    EmitNavigationCard,
    RequestClarification,
]

# Description shown to the LLM for each tool. Kept terse — the field docstrings
# already carry most of the semantics.
VIEWER_ACTION_DESCRIPTIONS: dict[str, str] = {
    "FocusChain": "Zoom the camera to a polymer chain.",
    "FocusResidue": "Zoom the camera to one residue on a chain.",
    "FocusResidueRange": "Zoom the camera to a residue range on a chain (inclusive).",
    "ClearFocus": "Reset the camera to the default full-structure view.",
    "SetChainVisibility": "Show or hide a single polymer chain.",
    "IsolateChain": "Hide every chain except the named one; ligands kept by default.",
    "HighlightChain": "Glow-highlight an entire chain.",
    "HighlightResidueRange": "Glow-highlight a residue range.",
    "ClearHighlight": "Remove all transient highlights.",
    "AlignChain": (
        "Expert mode only. Add another organism's chain to the CURRENT alignment "
        "(new MSA row + 3D ghost overlay) without navigating away. Use for 'add a "
        "<organism> sequence/structure'. Set organism_id (NCBI tax id); backend "
        "resolves it to a real structure+chain of the active family."
    ),
    "AddAnnotationTrack": (
        "Expert mode only. Add a chain-independent MSA aux row painted at master "
        "columns matching a typed FilterSpec (variants / modifications / "
        "binding_contacts). Use for annotation overlays scoped by organism, family, "
        "or site (e.g. 'PTMs in human alpha tubulin', 'GTP binding site', 'variants "
        "in the taxol pocket'). Emit MULTIPLE calls for comparative queries (one "
        "per organism / per ligand) with distinct colors."
    ),
    "RemoveAnnotationTrack": (
        "Remove an existing annotation track by case-insensitive label substring "
        "match. Use when the user asks to hide/clear/drop a track."
    ),
    "FocusBindingSite": (
        "Focus the camera on the binding site of a named ligand on a loaded chain "
        "(uses already-fetched per-chain contact data; no extra round trip). Also "
        "jumps the MSA to the contact span. Pair with AlignChain for comparative "
        "queries so the binding-site context is anchored on the primary chain "
        "after the alignment is loaded."
    ),
    "MentionEntities": (
        "Surface the entities (chains, residues, ranges, ligands) the user "
        "should see as interactive pills in the side panel. Call ONCE per "
        "response if any entities are worth pinning."
    ),
    "EmitNavigationCard": (
        "Use INSTEAD of viewer actions when the user's intent is navigation "
        "(browse catalogue, switch to another structure, open a different "
        "chain in expert mode). Emits a single ActionCard the frontend turns "
        "into a clickable chip. Skip all action tools when using this."
    ),
    "RequestClarification": (
        "Ask the user a clarifying question. Use when the required chain/ligand "
        "is not present in view_context, or when the request is ambiguous."
    ),
}

CLARIFY_ACTION_NAME = "RequestClarification"
MENTION_ENTITIES_NAME = "MentionEntities"
EMIT_NAV_CARD_NAME = "EmitNavigationCard"
