# neo4j_tubxz/node_binding_site.py
"""
Binding site relationship creation.
Creates NEAR_POLYMER edges between NonpolymerInstance and PolypeptideInstance
with residue data stored on the relationship.
"""
import json
from typing import Callable, List, Dict
from neo4j import ManagedTransaction, Transaction

from lib.types import LigandBindingSite, BindingSiteResidue


def contact_count(residues: List[BindingSiteResidue]) -> int:
    """Residues on an edge that make at least one typed contact. The edge is created
    for everything within 5 A; a ligand (or partner) BINDS the chain only when this
    is above zero, and every reader filters on it."""
    return sum(1 for r in residues if r.interactions)


def create_binding_site_relationships(
    tx: Transaction | ManagedTransaction,
    binding_site: LigandBindingSite,
    parent_rcsb_id: str,
) -> int:
    residues_by_chain: Dict[str, List[BindingSiteResidue]] = {}
    for residue in binding_site.residues:
        chain = residue.auth_asym_id
        if chain not in residues_by_chain:
            residues_by_chain[chain] = []
        residues_by_chain[chain].append(residue)

    count = 0
    for chain_id, residues in residues_by_chain.items():
        residues_json = json.dumps([r.to_dict() for r in residues])

        tx.run("""
            MATCH (li:NonpolymerInstance {
                parent_rcsb_id: $rcsb_id,
                auth_asym_id:   $lig_auth_id,
                auth_seq_id:    $lig_auth_seq_id
            })-[:INSTANCE_OF]->(e:NonpolymerEntity {chemical_id: $lig_comp_id})

            MATCH (pi:PolypeptideInstance {
                parent_rcsb_id: $rcsb_id,
                auth_asym_id:   $poly_auth_id
            })

            MERGE (li)-[r:NEAR_POLYMER]->(pi)
            SET r.residues_json = $residues_json,
                r.residue_count = $residue_count,
                r.contact_count = $contact_count
        """, {
            "rcsb_id": parent_rcsb_id,
            "lig_auth_id": binding_site.ligand_auth_asym_id,
            "lig_auth_seq_id": binding_site.ligand_auth_seq_id,
            "lig_comp_id": binding_site.ligand_comp_id,
            "poly_auth_id": chain_id,
            "residues_json": residues_json,
            "residue_count": len(residues),
            "contact_count": contact_count(residues),
        })
        count += 1
    return count


def process_all_binding_sites(
    rcsb_id: str,
    binding_sites: List[LigandBindingSite],
) -> Callable[[Transaction | ManagedTransaction], int]:
    """
    Process all binding sites for a structure.
    Returns a transaction function that creates all relationships.
    """
    def _(tx: Transaction | ManagedTransaction) -> int:
        total = 0
        for site in binding_sites:
            total += create_binding_site_relationships(tx, site, rcsb_id)
        return total

    return _