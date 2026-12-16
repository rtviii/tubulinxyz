# api/routers/router_partners.py
from typing import List, Optional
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
    kinds: Optional[List[str]] = Query(
        None,
        description=f"Count only these kinds of contact (default: any). One or more of: {', '.join(CONTACT_KINDS)}.",
    ),
):
    """
    Consensus footprint of a MAP family on a tubulin family.

    For each master-alignment position of `tubulin_family`: the number of entries in
    which the MAP makes a typed contact with it, over the entries in which it
    contacts that tubulin family at all, and the kinds of contact with counts.

    Master positions are scoped to `tubulin_family` (alpha and beta have separate
    alignments). 404 if there is no data or too few structures to be canonical.
    """
    if kinds and (bad := sorted(set(kinds) - set(CONTACT_KINDS))):
        raise HTTPException(400, f"Unknown contact kind(s): {', '.join(bad)}. Known: {', '.join(CONTACT_KINDS)}.")
    result = db_reader.get_canonical_partner_site(map_family, tubulin_family, kinds=kinds)
    if result is None:
        raise HTTPException(
            404,
            f"No consensus footprint for {map_family} on {tubulin_family}: no contacts "
            f"recorded, or too few structures to aggregate.",
        )
    return result
