# lib/etl/collector.py
"""
Tubulin structure ETL collector.
"""

import asyncio
import json
import os
import re
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

from loguru import logger

from api.config import PROJECT_ROOT
from lib.etl.assets import (
    AssemblyIdentificationString,
    EntryInfoString,
    LigandsChemInfo,
    NonpolymerEntitiesString,
    PolymerEntitiesString,
    TubulinStructureAssets,
    query_rcsb_api,
)
from lib.etl.classification import (
    classify_sequence,
    build_entity_classification_result,
    is_map_family,
    is_tubulin_family,
)
from lib.etl.isotype import IsotypeCaller, ISOTYPE_FAMILIES
from lib.types import (
    ClassificationReport,
    EntityClassificationResult,
    SequenceVariant,
)
from lib.etl.molstar_bridge import run_molstar_extraction, run_thumbnail_render
from lib.etl.sequence_alignment import (
    get_aligner_for_family,
    EntityAlignmentResult,
    ChainIndexMapping,
)
from lib.etl.augmentation import augment_binding_sites, augment_partner_contacts
from lib.types import (
    TubulinStructure,
    PolypeptideEntity,
    PolynucleotideEntity,
    NonpolymerEntity,
    Polypeptide,
    Polynucleotide,
    Nonpolymer,
    AssemblyInstancesMap,
    ObservedSequenceData,
    PolymerClass,
    VariantsFile,
    LigandBindingSitesFile,
    BindingSiteResidue,
    RawPartnerContact,
    PartnerContact,
    PartnerContactsFile,
)


EXTRACT_SCRIPT = PROJECT_ROOT / "scripts_and_artifacts" / "extract_structure_data.tsx"


class TubulinETLCollector:
    """Collects and processes tubulin structure data."""

    def __init__(self, rcsb_id: str):
        self.rcsb_id = rcsb_id.upper()
        self.assets = TubulinStructureAssets(self.rcsb_id)
        self.asm_maps: List[AssemblyInstancesMap] = []

    async def generate_profile(self, overwrite: bool = False) -> TubulinStructure:
        """Generate a complete structure profile."""

        if (
            self.assets.paths.profile
            and Path(self.assets.paths.profile).exists()
            and not overwrite
        ):
            return self.assets.profile()

        logger.info(f"{'─' * 60}")
        logger.info(f"Processing {self.rcsb_id}")
        logger.info(f"{'─' * 60}")

        self.assets._verify_dir_exists()

        # ========================================
        # Phase 1: Acquire Raw Data
        # ========================================
        logger.info("Phase 1: Acquiring raw data")

        cif_path = self._download_cif()

        logger.debug("  Fetching RCSB metadata...")
        (
            entry_data,
            poly_entities,
            ligand_entities,
            polypeptides,
            polynucleotides,
            nonpolymers,
        ) = self._fetch_rcsb_metadata()
        logger.debug(
            f"  RCSB nonpolymer: {len(ligand_entities)} entities, {len(nonpolymers)} instances"
        )
        if len(nonpolymers) == 0 and len(ligand_entities) > 0:
            logger.warning(
                "  Nonpolymer entities exist but instances are empty. "
                "Likely NonpolymerEntitiesString query missing nonpolymer_entity_instances."
            )

        # Integrative/computational models (PDB-Dev style, e.g. the 9A** gammaTuSC /
        # doublecortin series) have no experimental data: exptl is null, no resolution,
        # and Molstar reads 0 polymer chains. They yield empty profiles and used to
        # crash Phase 5 on entry_data["exptl"][0]. The RCSB search query already filters
        # these out, so collect-missing won't list them; this guard protects manual
        # collect-one calls with a clear message instead of a cryptic subscript error.
        if not entry_data.get("exptl"):
            raise ValueError(
                f"{self.rcsb_id} is a non-experimental (integrative/computational) "
                "model with no experimental data -- skipping."
            )

        logger.debug("  Running Molstar extraction...")
        molstar_output = Path(self.assets.paths.molstar_raw_extraction)
        molstar_result = run_molstar_extraction(
            cif_path=cif_path,
            rcsb_id=self.rcsb_id,
            output_path=molstar_output,
            script_path=EXTRACT_SCRIPT,
            project_root=PROJECT_ROOT,
        )

        if not molstar_result:
            raise RuntimeError(f"Molstar extraction failed for {self.rcsb_id}")

        logger.debug(
            f"    {len(molstar_result.sequences)} chains, "
            f"{len(molstar_result.ligand_neighborhoods)} ligand neighborhoods"
        )

        chain_to_entity = self._build_chain_to_entity_map(polypeptides)
        observed_by_entity = self._map_observed_to_entities(
            molstar_result.sequences, chain_to_entity
        )

        # ========================================
        # Phase 2: Classification
        # ========================================
        logger.info("Phase 2: Classifying chains")

        entity_families: Dict[str, Optional[PolymerClass]] = {}
        classification_results: Dict[str, EntityClassificationResult] = {}

        tubulin_count = 0
        map_count = 0
        classified_count = 0
        total_count = 0

        for entity_id, entity in poly_entities.items():
            if not isinstance(entity, PolypeptideEntity):
                continue

            total_count += 1

            observed = observed_by_entity.get(entity_id)
            if not observed:
                logger.warning(f"  {entity_id}: No observed sequence")
                classification_results[entity_id] = EntityClassificationResult(
                    entity_id=entity_id,
                    auth_asym_ids=entity.pdbx_strand_ids,
                    sequence_length=entity.sequence_length,
                    assigned_family=None,
                )
                continue
            logger.debug(
                f"  Entity {entity_id}: sequence length = {len(observed.sequence)}, "
                f"first 50 chars: {observed.sequence[:50]}"
            )

            family, hmm_result = classify_sequence(observed, self.rcsb_id)
            entity_families[entity_id] = family
            entity.family = family

            classification_results[entity_id] = build_entity_classification_result(
                entity_id=entity_id,
                auth_asym_ids=entity.pdbx_strand_ids,
                sequence_length=len(observed.sequence),
                hmm_result=hmm_result,
            )

            if family:
                classified_count += 1
                if is_tubulin_family(family):
                    tubulin_count += 1
                elif is_map_family(family):
                    map_count += 1

            status = family.value if family else "unclassified"
            marker = "+" if family else "-"
            score_str = (
                f" (score={hmm_result.best_hit.score:.1f})"
                if hmm_result.best_hit
                else ""
            )
            logger.debug(f"  Entity {entity_id}: {status}{score_str} {marker}")

        classification_report = ClassificationReport(
            rcsb_id=self.rcsb_id,
            generated_at=datetime.now().isoformat(),
            summary={
                "total": total_count,
                "classified": classified_count,
                "unclassified": total_count - classified_count,
                "tubulin": tubulin_count,
                "map": map_count,
            },
            entities=classification_results,
        )

        with open(self.assets.paths.classification_report, "w") as f:
            f.write(classification_report.model_dump_json(indent=2))

        logger.debug(
            f"  Classification: {classified_count}/{total_count} entities "
            f"({tubulin_count} tubulin, {map_count} MAP)"
        )

        # ========================================
        # Phase 2.5: Isotype Calling
        # ========================================
        logger.info("Phase 2.5: Calling isotypes for alpha/beta tubulin")

        isotype_caller = IsotypeCaller(PROJECT_ROOT)

        for entity_id, family in entity_families.items():
            if family not in ISOTYPE_FAMILIES:
                continue

            entity = poly_entities[entity_id]
            if not isinstance(entity, PolypeptideEntity):
                continue

            result = isotype_caller.call_isotype(
                family=family,
                uniprot_accessions=entity.uniprot_accessions,
                canonical_sequence=entity.one_letter_code_can,
                entity_id=entity_id,
                rcsb_id=self.rcsb_id,
            )

            entity.isotype = result.isotype
            entity.isotype_method = result.method
            entity.isotype_confidence = result.confidence

            status = result.isotype or "unknown"
            logger.debug(f"  Entity {entity_id}: {status} ({result.details})")

        # ========================================
        # Phase 3: Sequence Alignment
        # ========================================
        logger.info("Phase 3: Aligning tubulin sequences")

        entity_alignments: Dict[str, EntityAlignmentResult] = {}
        chain_mappings: Dict[str, ChainIndexMapping] = {}
        all_variants: Dict[str, List[SequenceVariant]] = {}

        for entity_id, family in entity_families.items():
            if not is_tubulin_family(family):
                continue

            entity = poly_entities[entity_id]
            if not isinstance(entity, PolypeptideEntity):
                continue

            try:
                aligner = get_aligner_for_family(family, PROJECT_ROOT)
                identifier = f"{self.rcsb_id}_{entity_id}"

                # Align CANONICAL sequence once per entity
                entity_result = aligner.align_entity(
                    canonical_sequence=entity.one_letter_code_can,
                    entity_id=entity_id,
                    family=family,
                    identifier=identifier,
                )

                if not entity_result:
                    continue

                entity_alignments[entity_id] = entity_result
                all_variants[entity_id] = entity_result.variants

                # Store entity-level mapping (label_seq_id <-> master_index)
                entity.entity_index_mapping = entity_result.to_entity_index_mapping()
                entity.variants = entity_result.variants
                entity.alignment_stats = entity_result.stats

                # Build per-chain mappings for EVERY chain of this entity
                chains_mapped = 0
                for seq in molstar_result.sequences:
                    chain_entity = chain_to_entity.get(seq.auth_asym_id)
                    if chain_entity != entity_id:
                        continue

                    chain_map = aligner.build_chain_mapping(
                        entity_result=entity_result,
                        observed=seq,
                    )
                    chain_mappings[seq.auth_asym_id] = chain_map
                    chains_mapped += 1

                    # Store on entity for profile serialization
                    entity.chain_index_mappings[seq.auth_asym_id] = (
                        chain_map.to_chain_index_mapping_data()
                    )

                    logger.debug(
                        f"    Chain {seq.auth_asym_id}: "
                        f"{sum(1 for v in chain_map.auth_seq_id_to_master.values() if v is not None)} "
                        f"residues mapped, {len(chain_map.unresolved_positions)} unresolved"
                    )

                logger.debug(
                    f"  Entity {entity_id} ({chains_mapped} chains): "
                    f"{entity_result.stats['ma_coverage']} MA positions covered, "
                    f"{len(entity_result.substitutions)} sub, "
                    f"{len(entity_result.insertions)} ins, "
                    f"{len(entity_result.deletions)} del"
                )

            except Exception as e:
                logger.warning(f"  Entity {entity_id}: Alignment failed - {e}")
                continue

        if all_variants:
            variants_file = VariantsFile(
                rcsb_id=self.rcsb_id,
                generated_at=datetime.now().isoformat(),
                entities=all_variants,
            )
            with open(self.assets.paths.variants_file, "w") as f:
                f.write(variants_file.model_dump_json(indent=2))
            logger.debug(f"  Wrote variants to {self.assets.paths.variants_file}")

        # ========================================
        # Phase 4: Augmenting extracted data
        # ========================================
        logger.info("Phase 4: Augmenting extracted data")

        augmented_binding_sites = augment_binding_sites(
            binding_sites=molstar_result.ligand_neighborhoods,
            chain_mappings=chain_mappings,
        )

        if augmented_binding_sites:
            sites_file = LigandBindingSitesFile(
                rcsb_id=self.rcsb_id,
                generated_at=datetime.now().isoformat(),
                binding_sites=augmented_binding_sites,
            )
            with open(self.assets.paths.binding_sites_file, "w") as f:
                f.write(sites_file.model_dump_json(indent=2))
            logger.debug(f"  Wrote {len(augmented_binding_sites)} binding sites")

        # MAP -> tubulin partner contacts: classify the raw inter-chain contacts
        # (keep only the MAP-source / tubulin-target direction), then stamp master
        # indices on the tubulin-side residues exactly like ligand binding sites.
        partner_contacts = self._build_partner_contacts(
            raw_contacts=molstar_result.partner_contacts,
            chain_to_entity=chain_to_entity,
            entity_families=entity_families,
            chain_mappings=chain_mappings,
        )
        augmented_partner_contacts = augment_partner_contacts(
            partner_contacts=partner_contacts,
            chain_mappings=chain_mappings,
        )

        if augmented_partner_contacts:
            partner_file = PartnerContactsFile(
                rcsb_id=self.rcsb_id,
                generated_at=datetime.now().isoformat(),
                partner_contacts=augmented_partner_contacts,
            )
            with open(self.assets.paths.partner_contacts_file, "w") as f:
                f.write(partner_file.model_dump_json(indent=2))
            logger.debug(
                f"  Wrote {len(augmented_partner_contacts)} MAP-tubulin partner contacts"
            )

        # ========================================
        # Phase 5: Assemble and Persist
        # ========================================
        logger.info("Phase 5: Assembling profile")

        all_entities = {**poly_entities, **ligand_entities}
        org_info = self._infer_organisms(list(all_entities.values()))
        citation = (entry_data.get("citation") or [{}])[0]

        structure = TubulinStructure(
            rcsb_id=self.rcsb_id,
            expMethod=entry_data["exptl"][0]["method"],
            resolution=(entry_data["rcsb_entry_info"]["resolution_combined"] or [0.0])[
                0
            ],
            deposition_date=entry_data["rcsb_accession_info"].get("deposit_date"),
            pdbx_keywords=(entry_data.get("struct_keywords") or {}).get(
                "pdbx_keywords"
            ),
            pdbx_keywords_text=(entry_data.get("struct_keywords") or {}).get("text"),
            rcsb_external_ref_id=[
                r.get("id") for r in (entry_data.get("rcsb_external_references") or [])
            ],
            rcsb_external_ref_type=[
                r.get("type")
                for r in (entry_data.get("rcsb_external_references") or [])
            ],
            rcsb_external_ref_link=[
                r.get("link")
                for r in (entry_data.get("rcsb_external_references") or [])
            ],
            citation_title=citation.get("title"),
            citation_year=citation.get("year"),
            citation_rcsb_authors=citation.get("rcsb_authors"),
            citation_pdbx_doi=citation.get("pdbx_database_id_DOI"),
            **org_info,
            entities=all_entities,
            polypeptides=polypeptides,
            polynucleotides=polynucleotides,
            nonpolymers=nonpolymers,
            ligand_binding_sites=augmented_binding_sites,
            partner_contacts=augmented_partner_contacts,
            assembly_map=self.asm_maps,
        )

        with open(self.assets.paths.profile, "w") as f:
            f.write(structure.model_dump_json(indent=2))

        logger.info(f"Profile written to {self.assets.paths.profile}")

        # ========================================
        # Phase 6: Render Thumbnail
        # ========================================
        logger.info("Phase 6: Rendering thumbnail")

        thumbnail_ok = run_thumbnail_render(
            cif_path=cif_path,
            rcsb_id=self.rcsb_id,
            profile_path=Path(self.assets.paths.profile),
            output_path=Path(self.assets.paths.thumbnail),
            project_root=PROJECT_ROOT,
        )
        if thumbnail_ok:
            logger.info(f"Thumbnail saved to {self.assets.paths.thumbnail}")
        else:
            logger.warning(f"Thumbnail render failed for {self.rcsb_id} (non-fatal)")

        return structure

    # ========================================
    # Helper Methods
    # ========================================

    def _download_cif(self) -> Path:
        import requests

        cif_path = Path(self.assets.paths.cif)
        if cif_path.exists():
            return cif_path
        cif_path.parent.mkdir(parents=True, exist_ok=True)
        url = f"https://files.rcsb.org/download/{self.rcsb_id}.cif"
        resp = requests.get(url, timeout=60)
        resp.raise_for_status()
        cif_path.write_text(resp.text)
        return cif_path

    def _fetch_rcsb_metadata(self):
        entry_data = query_rcsb_api(EntryInfoString.replace("$RCSB_ID", self.rcsb_id))[
            "entry"
        ]

        asm_data = query_rcsb_api(
            AssemblyIdentificationString.replace("$RCSB_ID", self.rcsb_id)
        )
        self.asm_maps = [
            AssemblyInstancesMap.model_validate(a)
            for a in asm_data.get("entry", {}).get("assemblies", [])
        ]

        poly_data = query_rcsb_api(
            PolymerEntitiesString.replace("$RCSB_ID", self.rcsb_id)
        )["entry"]
        poly_entities, polypeptides, polynucleotides = self._process_polymers(poly_data)

        nonpoly_data = query_rcsb_api(
            NonpolymerEntitiesString.replace("$RCSB_ID", self.rcsb_id)
        )["entry"]
        ligand_entities, nonpolymers = self._process_nonpolymers(nonpoly_data)

        return (
            entry_data,
            poly_entities,
            ligand_entities,
            polypeptides,
            polynucleotides,
            nonpolymers,
        )

    def _process_polymers(self, polymers_data: dict):
        entity_map = {}
        polypeptides = []
        polynucleotides = []

        raw_entities = polymers_data.get("polymer_entities") or []
        all_auth_ids = [
            aid
            for raw in raw_entities
            for aid in raw.get("rcsb_polymer_entity_container_identifiers", {}).get(
                "auth_asym_ids", []
            )
        ]
        assembly_lookup = self._get_assembly_mappings(all_auth_ids)

        for raw in raw_entities:
            ids = raw["rcsb_polymer_entity_container_identifiers"]
            entity_id = ids["entity_id"]
            poly_type = raw["entity_poly"]["rcsb_entity_polymer_type"]
            strand_ids = (
                [
                    s.strip()
                    for s in raw["entity_poly"].get("pdbx_strand_id", "").split(",")
                ]
                if raw["entity_poly"].get("pdbx_strand_id")
                else []
            )

            if poly_type == "Protein":
                src_organisms = raw.get("rcsb_entity_source_organism") or []
                host_organisms = raw.get("rcsb_entity_host_organism") or []

                ent = PolypeptideEntity(
                    entity_id=entity_id,
                    pdbx_description=raw.get("rcsb_polymer_entity", {}).get(
                        "pdbx_description"
                    ),
                    pdbx_strand_ids=strand_ids,
                    one_letter_code=raw["entity_poly"]["pdbx_seq_one_letter_code"],
                    one_letter_code_can=raw["entity_poly"][
                        "pdbx_seq_one_letter_code_can"
                    ],
                    sequence_length=raw["entity_poly"]["rcsb_sample_sequence_length"],
                    src_organism_ids=[
                        o.get("ncbi_taxonomy_id")
                        for o in src_organisms
                        if o.get("ncbi_taxonomy_id") is not None
                    ],
                    src_organism_names=[
                        o.get("scientific_name")
                        for o in src_organisms
                        if o.get("scientific_name") is not None
                    ],
                    host_organism_ids=[
                        o.get("ncbi_taxonomy_id")
                        for o in host_organisms
                        if o.get("ncbi_taxonomy_id") is not None
                    ],
                    host_organism_names=[
                        o.get("scientific_name")
                        for o in host_organisms
                        if o.get("scientific_name") is not None
                    ],
                    uniprot_accessions=[
                        u.get("rcsb_id")
                        for u in (raw.get("uniprots") or [])
                        if u.get("rcsb_id")
                    ],
                )
            else:
                ent = PolynucleotideEntity(
                    entity_id=entity_id,
                    polymer_type=poly_type,
                    one_letter_code=raw["entity_poly"]["pdbx_seq_one_letter_code"],
                    one_letter_code_can=raw["entity_poly"][
                        "pdbx_seq_one_letter_code_can"
                    ],
                    sequence_length=raw["entity_poly"]["rcsb_sample_sequence_length"],
                )

            entity_map[entity_id] = ent

            for auth_id, asym_id in zip(
                ids.get("auth_asym_ids", []), ids.get("asym_ids", [])
            ):
                asm_id = assembly_lookup.get(auth_id, 0)
                if poly_type == "Protein":
                    polypeptides.append(
                        Polypeptide(
                            parent_rcsb_id=self.rcsb_id,
                            auth_asym_id=auth_id,
                            asym_id=asym_id,
                            entity_id=entity_id,
                            assembly_id=asm_id,
                        )
                    )
                else:
                    polynucleotides.append(
                        Polynucleotide(
                            parent_rcsb_id=self.rcsb_id,
                            auth_asym_id=auth_id,
                            asym_id=asym_id,
                            entity_id=entity_id,
                            assembly_id=asm_id,
                        )
                    )

        return entity_map, polypeptides, polynucleotides

    def _process_nonpolymers(self, nonpoly_data: dict):
        entity_map = {}
        instances = []

        raw_entities = nonpoly_data.get("nonpolymer_entities") or []

        comp_ids = list(set(r["pdbx_entity_nonpoly"]["comp_id"] for r in raw_entities))
        chem_info_map = self._fetch_chem_info(comp_ids)

        for raw_ent in raw_entities:
            ids = raw_ent["pdbx_entity_nonpoly"]
            ent_id = ids["entity_id"]
            comp_id = ids["comp_id"]
            chem = chem_info_map.get(comp_id, {})

            ent = NonpolymerEntity(
                entity_id=ent_id,
                chemical_id=comp_id,
                chemical_name=ids["name"],
                pdbx_description=raw_ent["rcsb_nonpolymer_entity"]["pdbx_description"],
                formula_weight=raw_ent["rcsb_nonpolymer_entity"].get("formula_weight"),
                SMILES=chem.get("SMILES"),
                InChIKey=chem.get("InChIKey"),
                nonpolymer_comp=raw_ent.get("nonpolymer_comp"),
            )
            entity_map[ent_id] = ent

        raw_instances = []
        for raw_ent in raw_entities:
            raw_instances.extend(raw_ent.get("nonpolymer_entity_instances") or [])

        all_auth_ids = []
        for inst in raw_instances:
            ident = (
                inst.get("rcsb_nonpolymer_entity_instance_container_identifiers") or {}
            )
            if ident.get("auth_asym_id"):
                all_auth_ids.append(ident["auth_asym_id"])

        assembly_lookup = self._get_assembly_mappings(all_auth_ids)

        for raw_inst in raw_instances:
            ident = raw_inst["rcsb_nonpolymer_entity_instance_container_identifiers"]
            auth_id = ident["auth_asym_id"]
            instances.append(
                Nonpolymer(
                    parent_rcsb_id=self.rcsb_id,
                    auth_asym_id=auth_id,
                    asym_id=ident["asym_id"],
                    auth_seq_id=ident["auth_seq_id"],
                    entity_id=ident["entity_id"],
                    assembly_id=assembly_lookup.get(auth_id, 0),
                )
            )

        return entity_map, instances

    def _fetch_chem_info(self, comp_ids: List[str]) -> dict:
        if not comp_ids:
            return {}
        try:
            data = query_rcsb_api(
                LigandsChemInfo.replace("$COMP_IDS", json.dumps(comp_ids))
            )
            return {
                c["chem_comp"]["id"]: c.get("rcsb_chem_comp_descriptor", {})
                for c in data.get("chem_comps", [])
            }
        except Exception:
            return {}

    def _get_assembly_mappings(self, auth_asym_ids: List[str]) -> Dict[str, int]:
        mapping = {}
        target_ids = set(auth_asym_ids)

        for asm in self.asm_maps:
            try:
                aidx = int(asm.rcsb_id.split("-")[1])
            except Exception:
                aidx = 0

            for wrapper in asm.polymer_entity_instances or []:
                ident = wrapper.get(
                    "rcsb_polymer_entity_instance_container_identifiers"
                )
                if ident and ident.auth_asym_id in target_ids:
                    mapping[ident.auth_asym_id] = aidx

            for wrapper in asm.nonpolymer_entity_instances or []:
                ident = wrapper.get(
                    "rcsb_nonpolymer_entity_instance_container_identifiers"
                )
                if ident and ident.auth_asym_id in target_ids:
                    mapping[ident.auth_asym_id] = aidx

        return mapping

    def _build_chain_to_entity_map(
        self, polypeptides: List[Polypeptide]
    ) -> Dict[str, str]:
        return {p.auth_asym_id: p.entity_id for p in polypeptides}

    def _map_observed_to_entities(
        self,
        sequences: List[ObservedSequenceData],
        chain_to_entity: Dict[str, str],
    ) -> Dict[str, ObservedSequenceData]:
        """Map entity_id -> first ObservedSequenceData. Used for classification only."""
        result = {}
        for seq in sequences:
            entity_id = chain_to_entity.get(seq.auth_asym_id)
            if entity_id and entity_id not in result:
                result[entity_id] = seq
        return result

    def _build_partner_contacts(
        self,
        raw_contacts: List[RawPartnerContact],
        chain_to_entity: Dict[str, str],
        entity_families: Dict[str, Optional[PolymerClass]],
        chain_mappings: Dict[str, ChainIndexMapping],
    ) -> List[PartnerContact]:
        """Classify raw inter-chain contacts into MAP -> tubulin partner contacts.

        Keeps only the direction where the seed chain is a MAP and the contacted
        chain is a master-mapped tubulin chain; the contacted-side residues are the
        tubulin residues we paint. One PartnerContact is produced per MAP chain,
        unioning its tubulin contacts across all contacted tubulin chains.
        """
        by_map_chain: Dict[str, Dict[str, BindingSiteResidue]] = {}
        family_for_chain: Dict[str, Optional[str]] = {}

        for rc in raw_contacts:
            partner_entity = chain_to_entity.get(rc.partner_auth_asym_id)
            contacted_entity = chain_to_entity.get(rc.contacted_auth_asym_id)
            if partner_entity is None or contacted_entity is None:
                continue

            partner_family = entity_families.get(partner_entity)
            contacted_family = entity_families.get(contacted_entity)

            if not is_map_family(partner_family):
                continue
            if not is_tubulin_family(contacted_family):
                continue
            if rc.contacted_auth_asym_id not in chain_mappings:
                continue

            bucket = by_map_chain.setdefault(rc.partner_auth_asym_id, {})
            family_for_chain[rc.partner_auth_asym_id] = (
                partner_family.value if partner_family else None
            )
            for res in rc.residues:
                bucket[f"{res.auth_asym_id}:{res.auth_seq_id}"] = res

        contacts: List[PartnerContact] = []
        for map_chain, residue_map in by_map_chain.items():
            residues = sorted(
                residue_map.values(), key=lambda r: (r.auth_asym_id, r.auth_seq_id)
            )
            contacts.append(
                PartnerContact(
                    partner_auth_asym_id=map_chain,
                    partner_family=family_for_chain.get(map_chain),
                    residues=residues,
                )
            )
        return contacts

    def _infer_organisms(self, entities) -> dict:
        all_src_ids, all_host_ids, all_src_names, all_host_names = [], [], [], []
        for ent in entities:
            if hasattr(ent, "src_organism_ids") and ent.src_organism_ids:
                all_src_ids.extend(ent.src_organism_ids)
            if hasattr(ent, "host_organism_ids") and ent.host_organism_ids:
                all_host_ids.extend(ent.host_organism_ids)
            if hasattr(ent, "src_organism_names") and ent.src_organism_names:
                all_src_names.extend(ent.src_organism_names)
            if hasattr(ent, "host_organism_names") and ent.host_organism_names:
                all_host_names.extend(ent.host_organism_names)
        return {
            "src_organism_ids": sorted(list(set(all_src_ids))),
            "src_organism_names": sorted(list(set(all_src_names))),
            "host_organism_ids": sorted(list(set(all_host_ids))),
            "host_organism_names": sorted(list(set(all_host_names))),
        }


# ============================================================
# Re-extraction of contacts only
# ============================================================


def current_contacts_method() -> Optional[str]:
    """The INTERACTIONS_METHOD string of the extraction script as it is now. The script
    stamps it into every `<ID>_molstar_raw.json`, so comparing the two says whether an
    entry's shells and typed contacts were produced by the current script."""
    m = re.search(r"const INTERACTIONS_METHOD = '([^']+)'", EXTRACT_SCRIPT.read_text())
    return m.group(1) if m else None


def contacts_are_stale(rcsb_id: str, method: Optional[str] = None) -> bool:
    """True when the entry's raw extraction on disk predates the current script."""
    method = method or current_contacts_method()
    raw_path = Path(TubulinStructureAssets(rcsb_id.upper()).paths.molstar_raw_extraction)
    if not raw_path.exists():
        return True
    # `interactions_method` is the second key of the file; no need to parse megabytes.
    with open(raw_path) as f:
        head = f.read(600)
    m = re.search(r'"interactions_method":\s*"([^"]+)"', head)
    return m is None or m.group(1) != method


def reextract_contacts(rcsb_id: str) -> Tuple[int, int]:
    """Re-run ONLY the Mol* extraction for an entry that already has a profile and
    patch its shell residues (ligand binding sites, MAP partner contacts) in the
    profile and the two side files.

    No RCSB calls and no alignment: the chain-to-entity map, the families and the
    per-chain master-index maps are read back from the profile. Used to bring
    entries collected by an older extraction script up to the current one.

    Returns (ligand binding sites, partner contacts) written.
    """
    rcsb_id = rcsb_id.upper()
    collector = TubulinETLCollector(rcsb_id)
    paths = collector.assets.paths
    if not Path(paths.profile).exists():
        raise FileNotFoundError(f"no profile for {rcsb_id}")
    if not Path(paths.cif).exists():
        raise FileNotFoundError(f"no mmCIF on disk for {rcsb_id}")

    profile = collector.assets.profile()

    # Extract next to the raw file and move it into place last: the raw file's method
    # stamp is what marks the entry as done, so it must not change before the profile.
    raw_path = Path(paths.molstar_raw_extraction)
    tmp_path = raw_path.with_suffix(".json.tmp")
    molstar_result = run_molstar_extraction(
        cif_path=Path(paths.cif),
        rcsb_id=rcsb_id,
        output_path=tmp_path,
        script_path=EXTRACT_SCRIPT,
        project_root=PROJECT_ROOT,
    )
    if not molstar_result:
        tmp_path.unlink(missing_ok=True)
        raise RuntimeError(f"Molstar extraction failed for {rcsb_id}")

    chain_to_entity = collector._build_chain_to_entity_map(profile.polypeptides)
    entity_families: Dict[str, Optional[PolymerClass]] = {}
    chain_mappings: Dict[str, Any] = {}
    for entity_id, entity in profile.entities.items():
        if not isinstance(entity, PolypeptideEntity):
            continue
        entity_families[entity_id] = entity.family
        # ChainIndexMappingData carries the one field augmentation reads.
        chain_mappings.update(entity.chain_index_mappings or {})

    binding_sites = augment_binding_sites(
        binding_sites=molstar_result.ligand_neighborhoods,
        chain_mappings=chain_mappings,
    )
    partner_contacts = augment_partner_contacts(
        partner_contacts=collector._build_partner_contacts(
            raw_contacts=molstar_result.partner_contacts,
            chain_to_entity=chain_to_entity,
            entity_families=entity_families,
            chain_mappings=chain_mappings,
        ),
        chain_mappings=chain_mappings,
    )

    now = datetime.now().isoformat()
    for file_path, model in (
        (paths.binding_sites_file,
         LigandBindingSitesFile(rcsb_id=rcsb_id, generated_at=now, binding_sites=binding_sites)
         if binding_sites else None),
        (paths.partner_contacts_file,
         PartnerContactsFile(rcsb_id=rcsb_id, generated_at=now, partner_contacts=partner_contacts)
         if partner_contacts else None),
    ):
        if model is None:
            Path(file_path).unlink(missing_ok=True)
        else:
            with open(file_path, "w") as f:
                f.write(model.model_dump_json(indent=2))

    # Patch the two keys in the profile as stored, leaving every other byte's worth of
    # content as the full collection wrote it.
    with open(paths.profile) as f:
        raw_profile = json.load(f)
    raw_profile["ligand_binding_sites"] = [s.model_dump(mode="json") for s in binding_sites]
    raw_profile["partner_contacts"] = [c.model_dump(mode="json") for c in partner_contacts]
    profile_tmp = Path(paths.profile).with_suffix(".json.tmp")
    with open(profile_tmp, "w") as f:
        json.dump(raw_profile, f, indent=2)
    os.replace(profile_tmp, paths.profile)
    os.replace(tmp_path, raw_path)

    return len(binding_sites), len(partner_contacts)


async def main(rcsb_id: str):
    await TubulinETLCollector(rcsb_id).generate_profile(overwrite=True)


# if __name__ == "__main__":
#     import sys
#     asyncio.run(main(sys.argv[1] if len(sys.argv) > 1 else "6WVR"))
