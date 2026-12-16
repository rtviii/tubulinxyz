# api/routers/router_partners.py
from typing import List, Literal, Optional
from fastapi import APIRouter, HTTPException, Query
from neo4j_tubxz.db_lib_reader import db_reader, CONTACT_KINDS
from neo4j_tubxz.models import CanonicalPartnerSite

router_partners = APIRouter()


@router_partners.get(
    "/canonical-site/{map_family}/{tubulin_family}",
    response_model=CanonicalPartnerSite,
    operation_id="get_partner_canonical_site",
)
def get_partner_canonical_site(
    map_family: str,
    tubulin_family: str,
    contact: Literal["shell", "interacting"] = Query(
        "shell",
        description="shell: tubulin positions within 5A of the MAP. interacting: only "
        "positions that make a typed contact with it.",
    ),
    kinds: Optional[List[str]] = Query(
        None,
        description="With contact=interacting, the kinds of contact that count "
        f"(default: any). One or more of: {', '.join(CONTACT_KINDS)}.",
    ),
):
    """
    Aggregate the tubulin interface contacted by a MAP family across all structures.

    Returns per-master-alignment-position frequencies for the residues of
    `tubulin_family` that the `map_family` MAP contacts, across every structure in
    the database. Use it to paint a "canonical" MAP footprint onto any tubulin
    structure, even one where that MAP is not bound.

    Master positions are scoped to `tubulin_family` (alpha and beta have separate
    alignments). 404 if there is no data or too few structures to be canonical.
    """
    if kinds and (bad := sorted(set(kinds) - set(CONTACT_KINDS))):
        raise HTTPException(400, f"Unknown contact kind(s): {', '.join(bad)}. Known: {', '.join(CONTACT_KINDS)}.")
    result = db_reader.get_canonical_partner_site(map_family, tubulin_family, contact=contact, kinds=kinds)
    if result is None:
        raise HTTPException(
            404,
            f"No canonical interface data for {map_family} on {tubulin_family}. "
            f"Either the MAP has never been observed contacting a {tubulin_family} "
            f"polymer, or too few structures contain the interface to aggregate.",
        )
    return result
