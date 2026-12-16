# api/routers/router_ligands.py
from fastapi import APIRouter, Query, HTTPException
from typing import Optional, List
from neo4j_tubxz.db_lib_reader import db_reader, CONTACT_KINDS
from neo4j_tubxz.models import (
    LigandFilters,
    LigandListResponse,
    PolymerNeighborhoodsResponse,
    CanonicalBindingSite,
    PositionContacts,
)

router_ligands = APIRouter()


@router_ligands.get("", response_model=LigandListResponse, operation_id="list_ligands")
def list_ligands(
    cursor: Optional[str] = Query(None),
    limit: int = Query(25, ge=1, le=500),
    search: Optional[str] = Query(None),
    chemical_ids: Optional[List[str]] = Query(None, alias="ids"),
    has_drugbank: Optional[bool] = Query(None, alias="hasDrugbank"),
    in_structures: Optional[List[str]] = Query(None, alias="inStructures"),
):
    """List chemicals/ligands with filters and pagination."""
    filters = LigandFilters(
        cursor=cursor,
        limit=limit,
        search=search,
        chemical_ids=chemical_ids,
        has_drugbank=has_drugbank,
        in_structures=in_structures,
    )
    return db_reader.list_ligands(filters)


@router_ligands.get(
    "/options",
    response_model=LigandListResponse,
    operation_id="list_ligand_options",
)
def ligand_options(
    search: Optional[str] = Query(None, description="Search by ID or name"),
    limit: int = Query(30, ge=1, le=100),
):
    """
    Get ligands for filter dropdown/autocomplete.
    Lightweight endpoint optimized for UI selects.
    """
    filters = LigandFilters(search=search, limit=limit)
    return db_reader.list_ligands(filters)


def _check_kinds(kinds: Optional[List[str]]) -> None:
    if kinds and (bad := sorted(set(kinds) - set(CONTACT_KINDS))):
        raise HTTPException(400, f"Unknown contact kind(s): {', '.join(bad)}. Known: {', '.join(CONTACT_KINDS)}.")


_KINDS_QUERY = Query(
    None,
    description=f"Count only these kinds of contact (default: any). One or more of: {', '.join(CONTACT_KINDS)}.",
)


@router_ligands.get(
    "/canonical-site/{chemical_id}/{family}",
    response_model=CanonicalBindingSite,
    operation_id="get_canonical_binding_site",
)
def get_canonical_binding_site(
    chemical_id: str,
    family: str,
    kinds: Optional[List[str]] = _KINDS_QUERY,
):
    """
    Consensus binding site of a ligand on a family.

    For each master-alignment position: the number of entries in which the ligand
    makes a typed contact with it (`count`), that number over the entries in which
    the ligand contacts the family at all (`frequency`, `structure_count`), and the
    kinds of contact with their entry counts (`interactions`). A position that is
    merely near the ligand is not part of the site.
    """
    _check_kinds(kinds)
    result = db_reader.get_canonical_binding_site(chemical_id, family, kinds=kinds)
    if result is None:
        raise HTTPException(
            404,
            f"No contacts recorded between {chemical_id.upper()} and {family}.",
        )
    return result


@router_ligands.get(
    "/contacts/{family}/{master_index}",
    response_model=PositionContacts,
    operation_id="get_position_contacts",
)
def get_position_contacts(
    family: str,
    master_index: int,
    chemical_id: Optional[str] = Query(None, description="Only this compound; returned even when it never contacts the position."),
    kinds: Optional[List[str]] = _KINDS_QUERY,
):
    """
    The ligands that make a typed contact with one master position of a family:
    per compound, the entries in which it contacts the position out of the entries
    in which it contacts the family, the kinds of contact with counts, and the
    entries themselves with the residue as each one numbers it.
    """
    _check_kinds(kinds)
    return db_reader.get_position_contacts(family, master_index, chemical_id=chemical_id, kinds=kinds)


@router_ligands.get(
    "/neighborhoods/{rcsb_id}/{auth_asym_id}",
    response_model=PolymerNeighborhoodsResponse,
    operation_id="get_polymer_ligand_neighborhoods",
)
def get_ligand_neighborhoods(rcsb_id: str, auth_asym_id: str):
    """
    The ligands bound to a polymer chain (at least one typed contact with it), each
    with the residues of the chain it contacts and the kinds of contact.
    """
    result = db_reader.get_ligand_neighborhoods_for_polymer(rcsb_id, auth_asym_id)
    if result.total_ligands == 0:
        # Check if the polymer exists at all
        exists_query = """
        MATCH (pi:PolypeptideInstance {parent_rcsb_id: $rcsb_id, auth_asym_id: $auth_asym_id})
        RETURN count(pi) > 0 AS exists
        """
        with db_reader.adapter.driver.session() as session:
            exists = session.run(
                exists_query,
                {"rcsb_id": rcsb_id.upper(), "auth_asym_id": auth_asym_id},
            ).single()["exists"]
        if not exists:
            raise HTTPException(
                404,
                f"Polymer chain {auth_asym_id} not found in structure {rcsb_id}",
            )
    return result
