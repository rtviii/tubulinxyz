# neo4j_tubxz/db_lib_reader.py
"""
Database reader with typed query methods.
Uses the query builders for filter logic.
"""

import json
import sys
from typing import Optional, List, Dict, Any, Tuple
from neo4j import ManagedTransaction, Transaction

# Add this import at the top of db_lib_builder.py
from neo4j_tubxz.node_binding_site import process_all_binding_sites
from neo4j_tubxz.db_lib_builder import Neo4jAdapter
from neo4j_tubxz.models import (
    StructureFilters,
    PolypeptideEntityFilters,
    LigandFilters,
    StructureListResponse,
    PolypeptideListResponse,
    LigandListResponse,
    StructureSummary,
    PolypeptideEntitySummary,
    LigandSummary,
    FilterFacets,
    FacetValue,
    LigandFacet,
    RangeValue,
    VariantsByFamily,
    CommonVariant,
    VariantPositionRange,
    LigandNeighborhood,
    BindingSiteResidue,
    PolymerNeighborhoodsResponse,
)
from neo4j_tubxz.structure_query_builder import (
    StructureQueryBuilder,
    PolypeptideEntityQueryBuilder,
    LigandQueryBuilder,
)
from lib.etl.constants import NEO4J_CURRENTDB, NEO4J_PASSWORD, NEO4J_URI, NEO4J_USER

from neo4j_tubxz.models import (
    CanonicalBindingSite, CanonicalBindingSiteResidue, CanonicalPartnerSite,
    PositionContacts, CompoundPositionContacts, PositionContactEntry,
)
from collections import Counter

# Minimum number of distinct structures that must contribute a master-mapped
# MAP->tubulin contact before a canonical partner site is considered meaningful.
# Below this, get_canonical_partner_site returns None and the assistant falls back
# to the honest "only seen in N structures, here's how to browse" path.
MIN_PARTNER_STRUCTURES = 5

# Kinds of typed contact a residue can make with a ligand or a partner chain
# (see BindingSiteResidue.interactions). "Binds" means: makes at least one of these.
# Distance alone (the 5 A shell the edges are built from) defines nothing here.
CONTACT_KINDS = (
    "hydrogen_bond", "weak_hydrogen_bond", "ionic", "cation_pi", "pi_stacking",
    "halogen_bond", "hydrophobic", "metal_coordination", "water_bridge", "covalent",
)

# A consensus position in contact in less than this share of the entries is "rare":
# still returned, with its count, but callers leave it out of the default view.
RARE_CONTACT_FLOOR = 0.10


def _contacts_by_entry(
    records: List[Tuple[str, Optional[str]]],
) -> Dict[str, Dict[int, set]]:
    """entry -> master position -> kinds of contact made there, over (rcsb_id,
    residues_json) records, one per edge. Residues that make no typed contact and
    residues without a master position are skipped, so an entry appears only when
    the ligand or partner really contacts the family in it."""
    by_entry: Dict[str, Dict[int, set]] = {}
    for rcsb_id, residues_json in records:
        if not residues_json:
            continue
        for res in json.loads(residues_json):
            mi = res.get("master_index")
            ixs = res.get("interactions")
            if mi is None or not ixs:
                continue
            by_entry.setdefault(rcsb_id, {}).setdefault(mi, set()).update(ixs)
    return by_entry


def _aggregate_site(
    records: List[Tuple[str, Optional[str]]],
    kinds: Optional[List[str]] = None,
) -> Tuple[int, List[CanonicalBindingSiteResidue]]:
    """Per-entry aggregation shared by the ligand and the partner consensus site.

    A position counts in an entry when it makes at least one typed contact there
    (one of `kinds` when given, any kind otherwise), once per entry however many
    copies of the ligand or partner touch it. The denominator is the number of
    entries in which the ligand or partner makes any typed contact with the family;
    `kinds` narrows the positions, not the denominator.

    Returns (structure_count, residues). Each residue carries `interactions`:
    kind -> number of entries in which the position makes it.
    """
    wanted = set(kinds) if kinds else None
    by_entry = _contacts_by_entry(records)
    structure_count = len(by_entry)
    if structure_count == 0:
        return 0, []

    position_counter: Counter = Counter()
    kind_counter: Dict[int, Counter] = {}
    for positions in by_entry.values():
        for mi, ks in positions.items():
            if wanted is not None:
                ks = ks & wanted
            if ks:
                position_counter[mi] += 1
                kind_counter.setdefault(mi, Counter()).update(ks)

    residues = [
        CanonicalBindingSiteResidue(
            master_index=mi,
            count=cnt,
            frequency=cnt / structure_count,
            interactions=dict(sorted(kind_counter[mi].items())),
        )
        for mi, cnt in sorted(position_counter.items())
    ]
    return structure_count, residues


sys.dont_write_bytecode = True

class Neo4jReader:
    """
    Read-only database operations with typed filters and responses.
    """

    def __init__(self, adapter: Optional[Neo4jAdapter] = None) -> None:
        self.adapter = adapter or Neo4jAdapter(
            NEO4J_URI, NEO4J_USER, NEO4J_CURRENTDB, NEO4J_PASSWORD
        )

    # -------------------------------------------------------------------------
    # Structure Queries
    # -------------------------------------------------------------------------

    def list_structures(self, filters: StructureFilters) -> StructureListResponse:
        """
        List structures with filtering and keyset pagination.
        """
        builder = StructureQueryBuilder(filters)
        query, params = builder.build()

        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                result = tx.run(query, params)
                records = list(result)

                if not records:
                    return StructureListResponse(
                        data=[], total_count=0, next_cursor=None, has_more=False
                    )

                total_count = records[0]["total_count"]
                next_cursor = records[0]["next_cursor"]

                structures = [
                    StructureSummary(
                        rcsb_id               = r["rcsb_id"],
                        resolution            = r["resolution"],
                        exp_method            = r["exp_method"],
                        citation_title        = r["citation_title"],
                        citation_year         = r["citation_year"],
                        deposition_date       = r["deposition_date"],
                        src_organism_names    = r["src_organism_names"] or [],
                        citation_rcsb_authors = r["citation_rcsb_authors"] or [],
                        pdbx_keywords         = r["pdbx_keywords"],
                        ligand_count          = r["ligand_count"],
                        ligand_ids            = r["ligand_ids"] or [],
                        polymer_families      = r["polymer_families"] or [],
                    )
                    for r in records
                ]

                return StructureListResponse(
                    data=structures,
                    total_count=total_count,
                    next_cursor=next_cursor,
                    has_more=next_cursor is not None,
                )

            return session.execute_read(run_query)

    def get_structure(self, rcsb_id: str) -> Optional[Dict[str, Any]]:
        """Get full structure details by ID"""
        query = """
        MATCH (s:Structure {rcsb_id: $rcsb_id})
        OPTIONAL MATCH (s)-[:DEFINES_ENTITY]->(pe:PolypeptideEntity)
        OPTIONAL MATCH (s)-[:DEFINES_ENTITY]->(ne:NonpolymerEntity)-[:DEFINED_BY_CHEMICAL]->(c:Chemical)
        OPTIONAL MATCH (s)-[:HAS_INSTANCE]->(pi:PolypeptideInstance)
        OPTIONAL MATCH (s)-[:HAS_INSTANCE]->(ni:NonpolymerInstance)
        WITH s,
             collect(DISTINCT properties(pe)) AS polypeptide_entities,
             collect(DISTINCT {entity: properties(ne), chemical: properties(c)}) AS ligand_entities,
             collect(DISTINCT properties(pi)) AS polypeptide_instances,
             collect(DISTINCT properties(ni)) AS ligand_instances
        RETURN properties(s) AS structure,
               polypeptide_entities,
               ligand_entities,
               polypeptide_instances,
               ligand_instances
        """

        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                result = tx.run(query, {"rcsb_id": rcsb_id.upper()}).single()
                if not result:
                    return None
                return {
                    "structure": result["structure"],
                    "polypeptide_entities": [
                        e for e in result["polypeptide_entities"] if e
                    ],
                    "ligand_entities": [
                        e for e in result["ligand_entities"] if e.get("entity")
                    ],
                    "polypeptide_instances": [
                        i for i in result["polypeptide_instances"] if i
                    ],
                    "ligand_instances": [i for i in result["ligand_instances"] if i],
                }

            return session.execute_read(run_query)

    # -------------------------------------------------------------------------
    # Polypeptide Entity Queries
    # -------------------------------------------------------------------------

    def list_polypeptide_entities(
        self, filters: PolypeptideEntityFilters
    ) -> PolypeptideListResponse:
        """
        List polypeptide entities with filtering and pagination.
        """
        builder = PolypeptideEntityQueryBuilder(filters)
        query, params = builder.build()

        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                result = tx.run(query, params)
                records = list(result)

                if not records:
                    return PolypeptideListResponse(
                        data=[], total_count=0, next_cursor=None, has_more=False
                    )

                total_count = records[0]["total_count"]
                next_cursor = records[0]["next_cursor"]

                entities = [
                    PolypeptideEntitySummary(
                        parent_rcsb_id     = r["parent_rcsb_id"],
                        entity_id          = r["entity_id"],
                        pdbx_description   = r["pdbx_description"],
                        family             = r["family"],
                        isotype            = r["isotype"],
                        isotype_method     = r["isotype_method"],
                        isotype_confidence = r["isotype_confidence"],
                        sequence_length    = r["sequence_length"],
                        src_organism_names = r["src_organism_names"] or [],
                        uniprot_accessions = r["uniprot_accessions"] or [],
                        variant_count      = r["variant_count"],
                        pdbx_strand_ids    = r["pdbx_strand_ids"] or [],
                        ligand_ids         = r["ligand_ids"] or [],           # <-- add
                    )
                    for r in records
                ]

                return PolypeptideListResponse(
                    data=entities,
                    total_count=total_count,
                    next_cursor=next_cursor,
                    has_more=next_cursor is not None,
                )

            return session.execute_read(run_query)

    # -------------------------------------------------------------------------
    # Ligand/Chemical Queries
    # -------------------------------------------------------------------------

    def list_ligands(self, filters: LigandFilters) -> LigandListResponse:
        """
        List chemicals/ligands with filtering and pagination.
        """
        builder = LigandQueryBuilder(filters)
        query, params = builder.build()

        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                result = tx.run(query, params)
                records = list(result)

                if not records:
                    return LigandListResponse(
                        data=[], total_count=0, next_cursor=None, has_more=False
                    )

                total_count = records[0]["total_count"]
                next_cursor = records[0]["next_cursor"]

                ligands = [
                    LigandSummary(
                        chemical_id=r["chemical_id"],
                        chemical_name=r["chemical_name"],
                        drugbank_id=r["drugbank_id"],
                        formula_weight=r["formula_weight"],
                        structure_count=r["structure_count"],
                    )
                    for r in records
                ]

                return LigandListResponse(
                    data=ligands,
                    total_count=total_count,
                    next_cursor=next_cursor,
                    has_more=next_cursor is not None,
                )

            return session.execute_read(run_query)

    # -------------------------------------------------------------------------
    # Ligand Neighborhoods
    # -------------------------------------------------------------------------

    def get_ligand_neighborhoods_for_polymer(
        self, rcsb_id: str, auth_asym_id: str
    ) -> PolymerNeighborhoodsResponse:
        """
        The ligands bound to a polymer chain, each with the residues of the chain it
        contacts. Bound = at least one typed contact; a residue is listed only when
        it makes one, with the kinds it makes.
        """
        query = """
MATCH (ni:NonpolymerInstance)-[r:NEAR_POLYMER]->(pi:PolypeptideInstance)
WHERE pi.parent_rcsb_id = $rcsb_id AND pi.auth_asym_id = $auth_asym_id
  AND r.contact_count > 0
MATCH (ni)-[:INSTANCE_OF]->(ne:NonpolymerEntity)-[:DEFINED_BY_CHEMICAL]->(c:Chemical)
RETURN 
    c.chemical_id AS ligand_id,
    c.chemical_name AS ligand_name,
    ni.auth_asym_id AS ligand_auth_asym_id,
    ni.auth_seq_id AS ligand_auth_seq_id,
    r.residues_json AS residues_json,
    r.residue_count AS residue_count,
    c.drugbank_id AS drugbank_id
ORDER BY c.chemical_id
        """

        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                records = list(
                    tx.run(
                        query,
                        {"rcsb_id": rcsb_id.upper(), "auth_asym_id": auth_asym_id},
                    )
                )

                neighborhoods = []
                total_residues = 0

                for r in records:
                    residues = [
                        BindingSiteResidue(**res)
                        for res in json.loads(r["residues_json"] or "[]")
                        if res.get("interactions")
                    ]

                    neighborhoods.append(
                        LigandNeighborhood(
                            ligand_id=r["ligand_id"],
                            ligand_name=r["ligand_name"],
                            ligand_auth_asym_id=r["ligand_auth_asym_id"],
                            ligand_auth_seq_id=r["ligand_auth_seq_id"],
                            residues=residues,
                            residue_count=len(residues),
                            drugbank_id=r["drugbank_id"],
                        )
                    )
                    total_residues += len(residues)

                return PolymerNeighborhoodsResponse(
                    rcsb_id=rcsb_id.upper(),
                    auth_asym_id=auth_asym_id,
                    neighborhoods=neighborhoods,
                    total_ligands=len(neighborhoods),
                    total_residues=total_residues,
                )

            return session.execute_read(run_query)

    # -------------------------------------------------------------------------
    # Facet/Aggregation Queries (for filter UI dropdowns)
    # -------------------------------------------------------------------------

    def get_taxonomy_tree(self, tax_type: str = "source") -> List[Dict[str, Any]]:
        """
        Get taxonomy nodes linked to structures for filter dropdowns.
        """
        rel_type = f"belongs_to_lineage_{tax_type}"
        query = f"""
        MATCH (s:Structure)<-[:{rel_type}]-(p:PhylogenyNode)
        WITH p, count(DISTINCT s) AS structure_count
        RETURN p.ncbi_tax_id AS tax_id,
               p.scientific_name AS name,
               p.rank AS rank,
               structure_count
        ORDER BY structure_count DESC
        LIMIT 100
        """

        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                return [dict(r) for r in tx.run(query)]

            return session.execute_read(run_query)

    def get_tubulin_families(self) -> List[Dict[str, Any]]:
        """Get tubulin family options with counts"""
        query = """
        MATCH (e:PolypeptideEntity)
        WHERE e.family IS NOT NULL
        WITH e.family AS family, count(*) AS count
        RETURN family, count
        ORDER BY count DESC
        """

        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                return [dict(r) for r in tx.run(query)]

            return session.execute_read(run_query)

    # -------------------------------------------------------------------------
    # Simple lookups
    # -------------------------------------------------------------------------

    def all_structure_ids(self) -> List[str]:
        """Get all structure IDs"""
        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                return tx.run("MATCH (s:Structure) RETURN collect(s.rcsb_id)").value()[
                    0
                ]

            return session.execute_read(run_query)

    def structure_exists(self, rcsb_id: str) -> bool:
        """Check if structure exists"""
        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                result = tx.run(
                    "MATCH (s:Structure {rcsb_id: $id}) RETURN count(s) > 0 AS exists",
                    {"id": rcsb_id.upper()},
                ).single()
                return result["exists"] if result else False

            return session.execute_read(run_query)

    def get_taxonomy_tree_for_ui(
        self, tax_type: str = "source"
    ) -> List[Dict[str, Any]]:
        """
        Get taxonomy as a tree structure for antd TreeSelect.
        Returns format: { value, title, children }
        """
        rel_type = f"belongs_to_lineage_{tax_type}"

        query = f"""
        MATCH (s:Structure)<-[:{rel_type}]-(p:PhylogenyNode)
        WITH p, count(DISTINCT s) AS structure_count
        OPTIONAL MATCH (p)-[:descendant_of]->(parent:PhylogenyNode)
        RETURN
            p.ncbi_tax_id AS tax_id,
            p.scientific_name AS name,
            p.rank AS rank,
            structure_count,
            parent.ncbi_tax_id AS parent_id
        ORDER BY structure_count DESC
        """

        with self.adapter.driver.session() as session:

            def run_query(tx):
                records = list(tx.run(query))

                nodes = {}
                for r in records:
                    nodes[r["tax_id"]] = {
                        "value": r["tax_id"],
                        "title": f"{r['name']} ({r['structure_count']})",
                        "rank": r["rank"],
                        "parent_id": r["parent_id"],
                        "children": [],
                    }

                roots = []
                for tax_id, node in nodes.items():
                    parent_id = node.pop("parent_id")
                    node.pop("rank")
                    if parent_id and parent_id in nodes:
                        nodes[parent_id]["children"].append(node)
                    else:
                        roots.append(node)

                def clean_children(node):
                    if not node["children"]:
                        del node["children"]
                    else:
                        for child in node["children"]:
                            clean_children(child)
                    return node

                return [clean_children(r) for r in roots]

            return session.execute_read(run_query)

    def get_ligand_options(
        self, search: Optional[str] = None, limit: int = 50
    ) -> List[Dict[str, Any]]:
        """
        Get ligands for filter dropdown/autocomplete.
        Returns lightweight list: chemical_id, name, structure_count.
        """
        query = """
        MATCH (c:Chemical)
        """
        params: Dict[str, Any] = {"limit": limit}

        if search:
            query += """
            WHERE toLower(c.chemical_id) CONTAINS $search
            OR toLower(c.chemical_name) CONTAINS $search
            """
            params["search"] = search.lower()

        query += """
        OPTIONAL MATCH (c)<-[:DEFINED_BY_CHEMICAL]-(ne:NonpolymerEntity)<-[:DEFINES_ENTITY]-(s:Structure)
        WITH c, count(DISTINCT s) AS structure_count
        WHERE structure_count > 0
        RETURN
            c.chemical_id AS chemical_id,
            c.chemical_name AS chemical_name,
            structure_count
        ORDER BY structure_count DESC
        LIMIT $limit
        """

        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                return [dict(r) for r in tx.run(query, params)]

            return session.execute_read(run_query)

    def get_filter_facets(self) -> FilterFacets:

        """
        Get available filter options for the UI.
        Returns counts for each facet value.
        """
        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                # Base counts
                base_result = tx.run("""
                    MATCH (s:Structure)
                    RETURN count(s) AS total_structures,
                           min(s.citation_year) AS min_year,
                           max(s.citation_year) AS max_year,
                           min(s.resolution) AS min_res,
                           max(s.resolution) AS max_res
                """).single()

                total_structures = base_result["total_structures"]
                year_range = RangeValue(
                    min=base_result["min_year"], max=base_result["max_year"]
                )
                resolution_range = RangeValue(
                    min=base_result["min_res"], max=base_result["max_res"]
                )

                # Experimental methods
                exp_methods = [
                    FacetValue(value=r["value"], count=r["count"])
                    for r in tx.run("""
                        MATCH (s:Structure)
                        WHERE s.expMethod IS NOT NULL
                        RETURN s.expMethod AS value, count(*) AS count
                        ORDER BY count DESC
                    """)
                ]

                # Tubulin families
                tubulin_families = [
                    FacetValue(value=r["value"], count=r["count"])
                    for r in tx.run("""
                        MATCH (e:PolypeptideEntity)
                        WHERE e.family IS NOT NULL
                        RETURN e.family AS value, count(DISTINCT e.parent_rcsb_id) AS count
                        ORDER BY count DESC
                    """)
                ]

                # Isotypes
                isotypes = [
                    FacetValue(value=r["value"], count=r["count"])
                    for r in tx.run("""
                        MATCH (e:PolypeptideEntity)
                        WHERE e.isotype IS NOT NULL
                        RETURN e.isotype AS value, count(DISTINCT e.parent_rcsb_id) AS count
                        ORDER BY count DESC
                    """)
                ]

                # Top ligands
                top_ligands = [
                    LigandFacet(
                        chemical_id=r["chemical_id"],
                        chemical_name=r["chemical_name"],
                        count=r["count"],
                    )
                    for r in tx.run("""
                        MATCH (c:Chemical)<-[:DEFINED_BY_CHEMICAL]-(ne:NonpolymerEntity)<-[:DEFINES_ENTITY]-(s:Structure)
                        WITH c, count(DISTINCT s) AS cnt
                        ORDER BY cnt DESC
                        LIMIT 50
                        RETURN c.chemical_id AS chemical_id, c.chemical_name AS chemical_name, cnt AS count
                    """)
                ]

                # Variant stats by family
                variants_by_family = [
                    VariantsByFamily(
                        family=r["family"],
                        variant_count=r["variant_count"],
                        structure_count=r["structure_count"],
                    )
                    for r in tx.run("""
                        MATCH (e:PolypeptideEntity)-[:HAS_VARIANT]->(v:Variant)
                        WHERE e.family IS NOT NULL
                        WITH e.family AS family, count(DISTINCT v) AS variant_count, count(DISTINCT e.parent_rcsb_id) AS structure_count
                        RETURN family, variant_count, structure_count
                        ORDER BY variant_count DESC
                    """)
                ]

                # Common variants (top 30)
                common_variants = [
                    CommonVariant(
                        family=r["family"],
                        variant_type=r["variant_type"],
                        position=r["position"],
                        wild_type=r["wild_type"],
                        observed=r["observed"],
                        count=r["cnt"],
                    )
                    for r in tx.run("""
                        MATCH (e:PolypeptideEntity)-[:HAS_VARIANT]->(v:Variant)
                        WITH e.family AS family, v.type AS variant_type, v.master_index AS position, 
                             v.wild_type AS wild_type, v.observed AS observed, count(*) AS cnt
                        ORDER BY cnt DESC
                        LIMIT 30
                        RETURN family, variant_type, position, wild_type, observed, cnt
                    """)
                ]

                # Variant position ranges by family
                variant_position_ranges = [
                    VariantPositionRange(
                        family=r["family"],
                        min_position=r["min_pos"],
                        max_position=r["max_pos"],
                    )
                    for r in tx.run("""
                        MATCH (e:PolypeptideEntity)-[:HAS_VARIANT]->(v:Variant)
                        WHERE e.family IS NOT NULL AND v.master_index IS NOT NULL
                        WITH e.family AS family, min(v.master_index) AS min_pos, max(v.master_index) AS max_pos
                        RETURN family, min_pos, max_pos
                    """)
                ]

                return FilterFacets(
                    total_structures=total_structures,
                    exp_methods=exp_methods,
                    tubulin_families=tubulin_families,
                    isotypes=isotypes,
                    year_range=year_range,
                    resolution_range=resolution_range,
                    top_ligands=top_ligands,
                    variants_by_family=variants_by_family,
                    common_variants=common_variants,
                    variant_position_ranges=variant_position_ranges,
                )

            return session.execute_read(run_query)

    def get_canonical_binding_site(
        self,
        chemical_id: str,
        family: str,
        kinds: Optional[List[str]] = None,
    ) -> Optional[CanonicalBindingSite]:
        """
        The consensus binding site of a ligand on a family: for each master position,
        in how many entries the ligand makes a typed contact with it, and of which
        kinds. See _aggregate_site for the counting rule.

        None when the ligand makes no typed contact with the family in any entry.
        No minimum-support gate: most compounds occur in one or two entries, so
        structure_count is returned and the caller shows it.
        """
        query = """
        MATCH (li:NonpolymerInstance)-[:INSTANCE_OF]->(ne:NonpolymerEntity)
              -[:DEFINED_BY_CHEMICAL]->(c:Chemical {chemical_id: $chemical_id})
        MATCH (li)-[r:NEAR_POLYMER]->(pi:PolypeptideInstance)
              -[:INSTANCE_OF]->(pe:PolypeptideEntity {family: $family})
        WHERE r.contact_count > 0
        RETURN r.residues_json AS residues_json,
               li.parent_rcsb_id AS rcsb_id,
               c.chemical_name AS chemical_name
        """

        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                records = list(tx.run(query, {
                    "chemical_id": chemical_id.upper(),
                    "family": family,
                }))

                if not records:
                    return None

                structure_count, residues = _aggregate_site(
                    [(r["rcsb_id"], r["residues_json"]) for r in records], kinds
                )
                if structure_count == 0:
                    return None

                return CanonicalBindingSite(
                    chemical_id=chemical_id.upper(),
                    chemical_name=records[0]["chemical_name"],
                    family=family,
                    structure_count=structure_count,
                    residues=residues,
                )

            return session.execute_read(run_query)

    def get_canonical_partner_site(
        self,
        map_family: str,
        tubulin_family: str,
        kinds: Optional[List[str]] = None,
    ) -> Optional[CanonicalPartnerSite]:
        """
        The consensus footprint of a MAP family on a tubulin family: for each master
        position of `tubulin_family`, in how many entries the MAP makes a typed
        contact with it, and of which kinds. Same counting rule as the ligand site.

        Keyed by BOTH families: alpha and beta have separate master alignments, so a
        result is scoped to the tubulin numbering being painted.

        Returns None below MIN_PARTNER_STRUCTURES contributing structures -- a single
        observation is not a canonical site. Families are matched exactly (no .upper()).
        """
        query = """
        MATCH (mi:PolypeptideInstance)-[:INSTANCE_OF]->(me:PolypeptideEntity {family: $map_family})
        MATCH (mi)-[r:PARTNER_NEAR_POLYMER]->(pi:PolypeptideInstance)
              -[:INSTANCE_OF]->(te:PolypeptideEntity {family: $tubulin_family})
        WHERE r.contact_count > 0
        RETURN r.residues_json AS residues_json,
               mi.parent_rcsb_id AS rcsb_id
        """

        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                records = list(tx.run(query, {
                    "map_family": map_family,
                    "tubulin_family": tubulin_family,
                }))

                if not records:
                    return None

                structure_count, residues = _aggregate_site(
                    [(r["rcsb_id"], r["residues_json"]) for r in records], kinds
                )
                if structure_count < MIN_PARTNER_STRUCTURES:
                    return None

                return CanonicalPartnerSite(
                    map_family=map_family,
                    tubulin_family=tubulin_family,
                    structure_count=structure_count,
                    residues=residues,
                )

            return session.execute_read(run_query)

    def get_position_contacts(
        self,
        family: str,
        master_index: int,
        chemical_id: Optional[str] = None,
        kinds: Optional[List[str]] = None,
    ) -> PositionContacts:
        """
        Which ligands make a typed contact with one master position of a family, in
        how many entries, of which kinds, and in which entries.

        With `chemical_id`, that compound only; it is returned even when it never
        contacts the position (contact_count 0), as long as it binds the family at
        all, so "0 of 120 entries" is an answer and not an absence. `kinds` narrows
        what counts as a contact at the position; structure_count (the entries in
        which the compound contacts the family at all) is not narrowed.
        """
        query = """
        MATCH (li:NonpolymerInstance)-[:INSTANCE_OF]->(:NonpolymerEntity)
              -[:DEFINED_BY_CHEMICAL]->(c:Chemical)
        WHERE $chemical_id IS NULL OR c.chemical_id = $chemical_id
        MATCH (li)-[r:NEAR_POLYMER]->(pi:PolypeptideInstance)
              -[:INSTANCE_OF]->(:PolypeptideEntity {family: $family})
        WHERE r.contact_count > 0
        RETURN c.chemical_id AS chemical_id,
               c.chemical_name AS chemical_name,
               li.parent_rcsb_id AS rcsb_id,
               r.residues_json AS residues_json
        """
        wanted = set(kinds) if kinds else None

        with self.adapter.driver.session() as session:

            def run_query(tx: Transaction):
                return tx.run(query, {
                    "chemical_id": chemical_id.upper() if chemical_id else None,
                    "family": family,
                }).data()

            rows = session.execute_read(run_query)

        names: Dict[str, Optional[str]] = {}
        bound_entries: Dict[str, set] = {}                 # compound -> entries it binds the family in
        hits: Dict[str, Dict[str, PositionContactEntry]] = {}  # compound -> entry -> the contact there
        for row in rows:
            chem = row["chemical_id"]
            names[chem] = row["chemical_name"]
            for res in json.loads(row["residues_json"] or "[]"):
                ixs = res.get("interactions")
                if not ixs or res.get("master_index") is None:
                    continue
                bound_entries.setdefault(chem, set()).add(row["rcsb_id"])
                if res["master_index"] != master_index:
                    continue
                ks = [k for k in ixs if k in wanted] if wanted is not None else list(ixs)
                if not ks:
                    continue
                prev = hits.setdefault(chem, {}).get(row["rcsb_id"])
                if prev is None:
                    hits[chem][row["rcsb_id"]] = PositionContactEntry(
                        rcsb_id=row["rcsb_id"],
                        auth_asym_id=res["auth_asym_id"],
                        auth_seq_id=res["auth_seq_id"],
                        comp_id=res["comp_id"],
                        interactions=sorted(ks),
                    )
                else:  # another copy of the ligand, or another chain, in the same entry
                    prev.interactions = sorted(set(prev.interactions) | set(ks))

        compounds = []
        for chem, entries in bound_entries.items():
            found = hits.get(chem, {})
            if not found and not chemical_id:
                continue
            kind_counter: Counter = Counter()
            for e in found.values():
                kind_counter.update(e.interactions)
            compounds.append(CompoundPositionContacts(
                chemical_id=chem,
                chemical_name=names.get(chem),
                structure_count=len(entries),
                contact_count=len(found),
                frequency=len(found) / len(entries),
                interactions=dict(kind_counter.most_common()),
                entries=sorted(found.values(), key=lambda e: e.rcsb_id),
            ))
        compounds.sort(key=lambda c: (-c.contact_count, c.chemical_id))
        return PositionContacts(family=family, master_index=master_index, compounds=compounds)

db_reader = Neo4jReader()

