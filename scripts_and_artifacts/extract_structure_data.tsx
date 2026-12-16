// scripts_and_artifacts/extract_structure_data.tsx

import { CIF } from 'molstar/lib/mol-io/reader/cif';
import { trajectoryFromMmCIF } from 'molstar/lib/mol-model-formats/structure/mmcif';
import { Structure, StructureElement, StructureProperties, StructureSelection, QueryContext, Unit } from 'molstar/lib/mol-model/structure';
import { MolScriptBuilder as MS } from 'molstar/lib/mol-script/language/builder';
import { compile } from 'molstar/lib/mol-script/runtime/query/compiler';
import { computeInteractions, InteractionsParams } from 'molstar/lib/mol-model-props/computed/interactions/interactions';
import { InteractionType } from 'molstar/lib/mol-model-props/computed/interactions/common';
import { ParamDefinition as PD } from 'molstar/lib/mol-util/param-definition';
import { SyncRuntimeContext } from 'molstar/lib/mol-task/execution/synchronous';
import { AssetManager } from 'molstar/lib/mol-util/assets';
import { StructConn } from 'molstar/lib/mol-model-formats/structure/property/bonds/struct_conn';

import * as fs from 'fs/promises';
import * as path from 'path';

// ============================================================
// Output Types
// ============================================================

interface ObservedResidue {
    auth_seq_id: number;
    label_seq_id: number;
    comp_id: string;
    one_letter: string;
}

interface ObservedSequenceData {
    auth_asym_id: string;
    entity_id: string;
    residues: ObservedResidue[];
}

// A residue of the 5A shell. `interactions` lists the kinds of contact the residue makes with
// the ligand or partner chain the shell was built around: the eight non-covalent kinds of
// Mol*'s InteractionsProvider, `water_bridge` (one water hydrogen-bonded to both sides) and
// `covalent` (a struct_conn record). Empty means the residue is near but makes none.
interface NeighborhoodResidue {
    auth_asym_id: string;
    auth_seq_id: number;
    comp_id: string;
    interactions: string[];
}

interface SimplifiedLigandNeighborhood {
    ligand_comp_id: string;
    ligand_auth_asym_id: string;
    ligand_auth_seq_id: number;
    neighborhood_residues: NeighborhoodResidue[];
}

// One directed inter-chain protein contact. partner = the seed chain whose 5A
// surroundings were computed; contacted = the neighbouring chain; contact_residues
// are residues ON the contacted chain that fall within the partner's shell.
// Classification (which side is a MAP, which is tubulin) is done downstream in the
// Python collector, which is the only place that knows entity families.
interface PartnerContact {
    partner_auth_asym_id: string;
    contacted_auth_asym_id: string;
    contact_residues: NeighborhoodResidue[];
}

interface ExtractionResult {
    rcsb_id: string;
    // Present when shell residues carry `interactions`; files written before this have neither.
    interactions_method: string;
    sequences: ObservedSequenceData[];
    ligand_neighborhoods: SimplifiedLigandNeighborhood[];
    partner_contacts: PartnerContact[];
}

// ============================================================
// Residue Conversion
// ============================================================

const STANDARD_AA: Record<string, string> = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLU': 'E', 'GLN': 'Q', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
};

const MODIFIED_AA: Record<string, string> = {
    'MSE': 'M', 'CSX': 'C', 'CSO': 'C', 'SEP': 'S', 'TPO': 'T',
    'PTR': 'Y', 'KCX': 'K', 'LLP': 'K', 'PCA': 'E', 'HIC': 'H',
    'MLY': 'K', 'M3L': 'K', 'ALY': 'K', 'CGU': 'E', 'CME': 'C',
};

function toOneLetter(compId: string): string | null {
    const upper = compId.toUpperCase();
    return STANDARD_AA[upper] ?? MODIFIED_AA[upper] ?? null;
}

function isProteinResidue(compId: string): boolean {
    return toOneLetter(compId) !== null;
}

// ============================================================
// Skip Lists
// ============================================================

const SKIP_LIGANDS = new Set([
    'HOH', 'DOD', 'WAT', 'NA', 'CL', 'K', 'MG', 'CA', 'ZN', 'FE',
    'MN', 'CO', 'NI', 'CU', 'SO4', 'PO4', 'NO3', 'CO3', 'GOL', 'EDO',
    'PEG', 'PGE', 'ACT', 'FMT', 'MES', 'TRS', 'HEP', 'EPE', 'CIT',
    'TAR', 'DMS', 'DMF', 'BME', 'DTT'
]);

// ============================================================
// Structure Loading
// ============================================================

async function loadStructureFromCif(cifContent: string): Promise<Structure> {
    const parsed = await CIF.parse(cifContent).run();

    if (parsed.isError) {
        throw new Error(`CIF parsing failed: ${parsed.message}`);
    }

    const block = parsed.result.blocks[0];
    const trajectory = await trajectoryFromMmCIF(block).run();
    return Structure.ofModel(trajectory.representative);
}

// ============================================================
// Typed interactions on top of the 5A shell
// ============================================================

// Bump when the shell, the providers, their parameters or the Mol* version change what is computed.
// v2: partner shell seeded on polymer atoms only; water_bridge and covalent added.
const INTERACTIONS_METHOD = 'shell-5A-polymer-seed/molstar-interactions-all-providers-default-params/water-bridge/struct-conn-covalent/v2';

const WATER_NAMES = new Set(['HOH', 'DOD', 'WAT']);

const INTERACTION_NAME: Record<number, string> = {
    [InteractionType.HydrogenBond]: 'hydrogen_bond',
    [InteractionType.WeakHydrogenBond]: 'weak_hydrogen_bond',
    [InteractionType.Ionic]: 'ionic',
    [InteractionType.CationPi]: 'cation_pi',
    [InteractionType.PiStacking]: 'pi_stacking',
    [InteractionType.HalogenBond]: 'halogen_bond',
    [InteractionType.Hydrophobic]: 'hydrophobic',
    [InteractionType.MetalCoordination]: 'metal_coordination',
};

// Every provider switched on, each with the library's own default limits (Mol* itself leaves
// ionic, hydrophobic and weak hydrogen bonds off by default). Which kinds count as "interacting"
// is decided by whoever reads the data, not here.
const INTERACTION_PROPS = (() => {
    const providers: Record<string, unknown> = {};
    const providerParams = (InteractionsParams.providers as any).params;
    for (const name of Object.keys(providerParams)) {
        providers[name] = { name: 'on', params: PD.getDefaultValues(providerParams[name].map('on').params) };
    }
    return { ...PD.getDefaultValues(InteractionsParams as any), providers };
})();

/**
 * Interactions between a source (a ligand, or the protein of one chain) and the protein
 * residues around it, computed on the source's 5A neighbourhood. Returns residue key
 * (`chain:auth_seq_id`) -> kinds of interaction that residue makes with the source.
 *
 * Computing on the neighbourhood instead of the whole entry keeps memory flat on the large
 * lattice entries (over a million atoms); the two were compared and agree.
 */
async function typedContacts(
    hood: Structure,
    isSource: (loc: StructureElement.Location) => boolean
): Promise<Map<string, Set<string>>> {
    const byResidue = new Map<string, Set<string>>();
    const interactions = await computeInteractions(
        { runtime: SyncRuntimeContext, assetManager: new AssetManager() } as any,
        hood,
        INTERACTION_PROPS as any
    );

    const locA = StructureElement.Location.create(hood, hood.units[0], hood.units[0].elements[0]);
    const locB = StructureElement.Location.create(hood, hood.units[0], hood.units[0].elements[0]);

    // Waters hydrogen-bonded to the source, and the protein residues each water is bonded to.
    // A residue bonded to a water that is also bonded to the source gets `water_bridge`.
    const sourceWaters = new Set<string>();
    const waterResidues = new Map<string, Set<string>>();
    const isWater = (loc: StructureElement.Location) => WATER_NAMES.has(StructureProperties.atom.auth_comp_id(loc).toUpperCase());
    const residueKey = (loc: StructureElement.Location) =>
        `${StructureProperties.chain.auth_asym_id(loc)}:${StructureProperties.residue.auth_seq_id(loc)}`;

    const visit = (type: number) => {
        const sourceA = isSource(locA);
        const sourceB = isSource(locB);
        const waterA = !sourceA && isWater(locA);
        const waterB = !sourceB && isWater(locB);
        if (waterA || waterB) {
            if (waterA && waterB) return;
            if (type !== InteractionType.HydrogenBond) return;
            const water = waterA ? locA : locB;
            const partner = waterA ? locB : locA;
            const waterKey = `${water.unit.id}:${water.unit.residueIndex[water.element]}`;
            if (waterA ? sourceB : sourceA) {
                sourceWaters.add(waterKey);
            } else if (isProteinResidue(StructureProperties.atom.auth_comp_id(partner))) {
                if (!waterResidues.has(waterKey)) waterResidues.set(waterKey, new Set());
                waterResidues.get(waterKey)!.add(residueKey(partner));
            }
            return;
        }
        if (sourceA === sourceB) return;
        const other = sourceA ? locB : locA;
        if (!isProteinResidue(StructureProperties.atom.auth_comp_id(other))) return;
        const name = INTERACTION_NAME[type];
        if (!name) return;
        const key = residueKey(other);
        if (!byResidue.has(key)) byResidue.set(key, new Set());
        byResidue.get(key)!.add(name);
    };

    // A feature (a donor, a ring, a charged group) is identified by its first member atom.
    const { contacts, unitsFeatures, unitsContacts } = interactions;
    for (const edge of contacts.edges) {
        const unitA = hood.unitMap.get(edge.unitA);
        const unitB = hood.unitMap.get(edge.unitB);
        const featuresA = unitsFeatures.get(edge.unitA);
        const featuresB = unitsFeatures.get(edge.unitB);
        if (!unitA || !unitB || !featuresA || !featuresB) continue;
        locA.unit = unitA;
        locA.element = unitA.elements[featuresA.members[featuresA.offsets[edge.indexA]]];
        locB.unit = unitB;
        locB.element = unitB.elements[featuresB.members[featuresB.offsets[edge.indexB]]];
        visit(edge.props.type);
    }
    // Source and residue can share a unit (a ligand modelled inside a polymer chain).
    for (const unit of hood.units) {
        const features = unitsFeatures.get(unit.id);
        const intra = unitsContacts.get(unit.id);
        if (!features || !intra) continue;
        locA.unit = unit;
        locB.unit = unit;
        for (let i = 0; i < intra.edgeCount; i++) {
            locA.element = unit.elements[features.members[features.offsets[intra.a[i]]]];
            locB.element = unit.elements[features.members[features.offsets[intra.b[i]]]];
            visit(intra.edgeProps.type[i]);
        }
    }
    for (const waterKey of sourceWaters) {
        for (const key of waterResidues.get(waterKey) ?? []) {
            if (!byResidue.has(key)) byResidue.set(key, new Set());
            byResidue.get(key)!.add('water_bridge');
        }
    }
    return byResidue;
}

// ------------------------------------------------------------
// Covalent links, from the entry's struct_conn records
// ------------------------------------------------------------

interface LinkEnd {
    chain: string;
    seq: number;
    comp: string;
}

interface CovalentLink {
    a: LinkEnd;
    b: LinkEnd;
    disulfide: boolean;
}

// BondType.Flag values (a const enum in Mol*, not there at run time).
const BOND_COVALENT = 1;
const BOND_DISULFIDE = 8;

function findCovalentLinks(structure: Structure): CovalentLink[] {
    const model = structure.models[0];
    const conn = StructConn.Provider.get(model);
    if (!conn) return [];
    const { residueAtomSegments, chainAtomSegments, residues, chains, atoms } = model.atomicHierarchy;
    const end = (atomIndex: number): LinkEnd => ({
        chain: chains.auth_asym_id.value(chainAtomSegments.index[atomIndex]),
        seq: residues.auth_seq_id.value(residueAtomSegments.index[atomIndex]),
        comp: atoms.auth_comp_id.value(atomIndex),
    });
    const here = (symmetry: string) => !symmetry || symmetry === '1_555';

    const links: CovalentLink[] = [];
    for (const entry of conn.entries) {
        if (!(entry.flags & BOND_COVALENT)) continue;
        if (!here(entry.partnerA.symmetry) || !here(entry.partnerB.symmetry)) continue;
        links.push({
            a: end(entry.partnerA.atomIndex),
            b: end(entry.partnerB.atomIndex),
            disulfide: (entry.flags & BOND_DISULFIDE) !== 0,
        });
    }
    return links;
}

function addKind(byResidue: Map<string, Set<string>>, end: LinkEnd, kind: string): void {
    const key = `${end.chain}:${end.seq}`;
    if (!byResidue.has(key)) byResidue.set(key, new Set());
    byResidue.get(key)!.add(kind);
}

function attachInteractions(residues: NeighborhoodResidue[], byResidue: Map<string, Set<string>>): void {
    for (const r of residues) {
        const kinds = byResidue.get(`${r.auth_asym_id}:${r.auth_seq_id}`);
        r.interactions = kinds ? Array.from(kinds).sort() : [];
    }
}

// ============================================================
// Sequence Extraction
// ============================================================

function extractObservedSequences(structure: Structure): ObservedSequenceData[] {
    const chainDataMap = new Map<string, ObservedSequenceData>();

    for (const unit of structure.units) {
        if (!Unit.isAtomic(unit)) continue;

        const loc = StructureElement.Location.create(structure, unit, unit.elements[0]);
        const seenResidues = new Set<string>();

        for (let i = 0; i < unit.elements.length; i++) {
            loc.element = unit.elements[i];

            const authAsymId = StructureProperties.chain.auth_asym_id(loc);
            const entityId = StructureProperties.entity.id(loc);
            const authSeqId = StructureProperties.residue.auth_seq_id(loc);
            const labelSeqId = StructureProperties.residue.label_seq_id(loc);
            const compId = StructureProperties.atom.auth_comp_id(loc);
            const resKey = `${authAsymId}:${authSeqId}`;

            if (seenResidues.has(resKey)) continue;

            const oneLetter = toOneLetter(compId);
            if (!oneLetter) continue;

            seenResidues.add(resKey);

            if (!chainDataMap.has(authAsymId)) {
                chainDataMap.set(authAsymId, {
                    auth_asym_id: authAsymId,
                    entity_id: String(entityId),
                    residues: []
                });
            }

            chainDataMap.get(authAsymId)!.residues.push({
                auth_seq_id: authSeqId,
                label_seq_id: labelSeqId,
                comp_id: compId,
                one_letter: oneLetter
            });
        }
    }

    for (const chainData of chainDataMap.values()) {
        chainData.residues.sort((a, b) => a.auth_seq_id - b.auth_seq_id);
    }

    return Array.from(chainDataMap.values());
}

// ============================================================
// Ligand Neighborhood Extraction
// ============================================================

interface LigandInstance {
    compId: string;
    authAsymId: string;
    authSeqId: number;
}

function findLigandInstances(structure: Structure): LigandInstance[] {
    const ligands: LigandInstance[] = [];
    const seen = new Set<string>();

    for (const unit of structure.units) {
        if (!Unit.isAtomic(unit)) continue;

        const loc = StructureElement.Location.create(structure, unit, unit.elements[0]);

        for (let i = 0; i < unit.elements.length; i++) {
            loc.element = unit.elements[i];

            const compId = StructureProperties.atom.auth_comp_id(loc);

            if (isProteinResidue(compId)) continue;
            if (SKIP_LIGANDS.has(compId.toUpperCase())) continue;

            const authAsymId = StructureProperties.chain.auth_asym_id(loc);
            const authSeqId = StructureProperties.residue.auth_seq_id(loc);

            const key = `${compId}_${authAsymId}_${authSeqId}`;
            if (seen.has(key)) continue;
            seen.add(key);

            ligands.push({ compId, authAsymId, authSeqId });
        }
    }

    return ligands;
}

async function extractLigandNeighborhood(
    structure: Structure,
    ligand: LigandInstance,
    covalentLinks: CovalentLink[]
): Promise<SimplifiedLigandNeighborhood | null> {
    try {
        const ligandQuery = MS.struct.generator.atomGroups({
            'residue-test': MS.core.logic.and([
                MS.core.rel.eq([MS.ammp('auth_seq_id'), ligand.authSeqId]),
                MS.core.rel.eq([MS.ammp('auth_comp_id'), ligand.compId])
            ]),
            'chain-test': MS.core.rel.eq([MS.ammp('auth_asym_id'), ligand.authAsymId])
        });

        const surroundingsExpr = MS.struct.modifier.includeSurroundings({
            0: ligandQuery,
            radius: 5,
            'as-whole-residues': true
        });

        const surroundingsQuery = compile(surroundingsExpr);
        const surroundingsSelection = surroundingsQuery(new QueryContext(structure));
        const neighborhoodStructure = StructureSelection.unionStructure(surroundingsSelection);

        if (neighborhoodStructure.elementCount === 0) {
            return null;
        }

        const neighborhoodResidues: NeighborhoodResidue[] = [];
        const seenRes = new Set<string>();

        for (const unit of neighborhoodStructure.units) {
            if (!Unit.isAtomic(unit)) continue;

            const loc = StructureElement.Location.create(neighborhoodStructure, unit, unit.elements[0]);

            for (let i = 0; i < unit.elements.length; i++) {
                loc.element = unit.elements[i];

                const authAsymId = StructureProperties.chain.auth_asym_id(loc);
                const authSeqId = StructureProperties.residue.auth_seq_id(loc);
                const compId = StructureProperties.atom.auth_comp_id(loc);

                if (authAsymId === ligand.authAsymId &&
                    authSeqId === ligand.authSeqId &&
                    compId === ligand.compId) {
                    continue;
                }

                if (!isProteinResidue(compId)) continue;

                const key = `${authAsymId}:${authSeqId}`;
                if (seenRes.has(key)) continue;
                seenRes.add(key);

                neighborhoodResidues.push({
                    auth_asym_id: authAsymId,
                    auth_seq_id: authSeqId,
                    comp_id: compId,
                    interactions: []
                });
            }
        }

        if (neighborhoodResidues.length > 0) {
            const byResidue = await typedContacts(neighborhoodStructure, loc =>
                StructureProperties.chain.auth_asym_id(loc) === ligand.authAsymId &&
                StructureProperties.residue.auth_seq_id(loc) === ligand.authSeqId &&
                StructureProperties.atom.auth_comp_id(loc) === ligand.compId
            );
            const isLigand = (e: LinkEnd) =>
                e.chain === ligand.authAsymId && e.seq === ligand.authSeqId && e.comp === ligand.compId;
            for (const link of covalentLinks) {
                if (isLigand(link.a) && isProteinResidue(link.b.comp)) addKind(byResidue, link.b, 'covalent');
                else if (isLigand(link.b) && isProteinResidue(link.a.comp)) addKind(byResidue, link.a, 'covalent');
            }
            attachInteractions(neighborhoodResidues, byResidue);
        }

        neighborhoodResidues.sort((a, b) => {
            const chainCmp = a.auth_asym_id.localeCompare(b.auth_asym_id);
            if (chainCmp !== 0) return chainCmp;
            return a.auth_seq_id - b.auth_seq_id;
        });

        return {
            ligand_comp_id: ligand.compId,
            ligand_auth_asym_id: ligand.authAsymId,
            ligand_auth_seq_id: ligand.authSeqId,
            neighborhood_residues: neighborhoodResidues
        };

    } catch (e) {
        console.error(`Error extracting neighborhood for ${ligand.compId}_${ligand.authAsymId}: ${e}`);
        return null;
    }
}

// ============================================================
// Inter-chain Partner Contact Extraction
// ============================================================

// For each protein chain, compute its 5A surroundings and bucket the neighbouring
// PROTEIN residues by their chain. Emits one PartnerContact per (seed chain ->
// neighbour chain) pair. Both directions of a pair are emitted (once when each side
// is the seed); the collector keeps only the MAP->tubulin direction. Seeding is
// restricted to protein chains (the keys of the observed-sequence map) so ligand /
// water "chains" are never seeded, and within a chain to its POLYMER atoms: a
// nucleotide, drug, buffer molecule or water that carries the chain's id is not the
// chain (waters alone added up to 7 residues to an X-ray interface).
// Of the covalent struct_conn records between chains only disulfides are taken; the
// plain `covale` ones between two protein chains are mostly modelling artefacts.
async function extractPartnerContacts(
    structure: Structure,
    proteinChainIds: string[],
    covalentLinks: CovalentLink[]
): Promise<PartnerContact[]> {
    const contacts: PartnerContact[] = [];

    for (const chainId of proteinChainIds) {
        try {
            const chainQuery = MS.struct.generator.atomGroups({
                'entity-test': MS.core.rel.eq([MS.ammp('entityType'), 'polymer']),
                'chain-test': MS.core.rel.eq([MS.ammp('auth_asym_id'), chainId])
            });

            const surroundingsExpr = MS.struct.modifier.includeSurroundings({
                0: chainQuery,
                radius: 5,
                'as-whole-residues': true
            });

            const surroundingsQuery = compile(surroundingsExpr);
            const surroundingsSelection = surroundingsQuery(new QueryContext(structure));
            const neighborhoodStructure = StructureSelection.unionStructure(surroundingsSelection);

            if (neighborhoodStructure.elementCount === 0) continue;

            const byChain = new Map<string, NeighborhoodResidue[]>();
            const seenRes = new Set<string>();

            for (const unit of neighborhoodStructure.units) {
                if (!Unit.isAtomic(unit)) continue;

                const loc = StructureElement.Location.create(neighborhoodStructure, unit, unit.elements[0]);

                for (let i = 0; i < unit.elements.length; i++) {
                    loc.element = unit.elements[i];

                    const authAsymId = StructureProperties.chain.auth_asym_id(loc);
                    if (authAsymId === chainId) continue;

                    const compId = StructureProperties.atom.auth_comp_id(loc);
                    if (!isProteinResidue(compId)) continue;

                    const authSeqId = StructureProperties.residue.auth_seq_id(loc);
                    const key = `${authAsymId}:${authSeqId}`;
                    if (seenRes.has(key)) continue;
                    seenRes.add(key);

                    if (!byChain.has(authAsymId)) byChain.set(authAsymId, []);
                    byChain.get(authAsymId)!.push({
                        auth_asym_id: authAsymId,
                        auth_seq_id: authSeqId,
                        comp_id: compId,
                        interactions: []
                    });
                }
            }

            // Interactions between the POLYMER of the seed chain and its neighbours, the same
            // atoms the shell was seeded on. They are computed on the interface only: the
            // neighbours plus the seed residues within 7A of them (no contact Mol* tests
            // reaches further than 6A), not on the whole seed chain, whose own internal
            // contacts would be computed and thrown away. On the axoneme entries (over a
            // thousand chains) that is the difference between minutes and a timeout.
            if (byChain.size > 0) {
                const neighbours = MS.struct.generator.atomGroups({
                    'atom-test': MS.core.logic.not([MS.core.logic.and([
                        MS.core.rel.eq([MS.ammp('auth_asym_id'), chainId]),
                        MS.core.rel.eq([MS.ammp('entityType'), 'polymer'])
                    ])])
                });
                const interfaceQuery = compile(MS.struct.modifier.includeSurroundings({
                    0: neighbours,
                    radius: 7,
                    'as-whole-residues': true
                }));
                const interfaceStructure = StructureSelection.unionStructure(
                    interfaceQuery(new QueryContext(neighborhoodStructure)) as StructureSelection
                );
                const byResidue = await typedContacts(interfaceStructure, loc =>
                    StructureProperties.chain.auth_asym_id(loc) === chainId &&
                    StructureProperties.entity.type(loc) === 'polymer'
                );
                for (const link of covalentLinks) {
                    if (!link.disulfide || link.a.chain === link.b.chain) continue;
                    if (link.a.chain === chainId) addKind(byResidue, link.b, 'covalent');
                    else if (link.b.chain === chainId) addKind(byResidue, link.a, 'covalent');
                }
                for (const residues of byChain.values()) attachInteractions(residues, byResidue);
            }

            for (const [neighborChain, residues] of byChain.entries()) {
                residues.sort((a, b) => a.auth_seq_id - b.auth_seq_id);
                contacts.push({
                    partner_auth_asym_id: chainId,
                    contacted_auth_asym_id: neighborChain,
                    contact_residues: residues
                });
            }

        } catch (e) {
            console.error(`Error extracting partner contacts for chain ${chainId}: ${e}`);
        }
    }

    return contacts;
}

// ============================================================
// Main
// ============================================================

async function runExtraction(cifPath: string, rcsbId: string, outputPath: string) {
    try {
        console.error(`Loading: ${cifPath}`);
        const fileContent = await fs.readFile(cifPath, 'utf8');

        const structure = await loadStructureFromCif(fileContent);
        console.error(`  Loaded structure with ${structure.units.length} units`);

        console.error(`Extracting sequences...`);
        const sequences = extractObservedSequences(structure);
        console.error(`  Found ${sequences.length} polymer chains`);

        console.error(`Extracting ligand neighborhoods...`);
        const ligandInstances = findLigandInstances(structure);
        console.error(`  Found ${ligandInstances.length} ligand instances`);

        const covalentLinks = findCovalentLinks(structure);
        console.error(`  Found ${covalentLinks.length} covalent struct_conn records`);

        const ligandNeighborhoods: SimplifiedLigandNeighborhood[] = [];
        for (const lig of ligandInstances) {
            const neighborhood = await extractLigandNeighborhood(structure, lig, covalentLinks);
            if (neighborhood && neighborhood.neighborhood_residues.length > 0) {
                ligandNeighborhoods.push(neighborhood);
                console.error(`    ${lig.compId}_${lig.authAsymId}: ${neighborhood.neighborhood_residues.length} nearby residues`);
            }
        }

        console.error(`Extracting inter-chain partner contacts...`);
        const proteinChainIds = sequences.map(s => s.auth_asym_id);
        const partnerContacts = await extractPartnerContacts(structure, proteinChainIds, covalentLinks);
        console.error(`  Found ${partnerContacts.length} inter-chain contact pairs across ${proteinChainIds.length} protein chains`);

        const result: ExtractionResult = {
            rcsb_id: rcsbId.toUpperCase(),
            interactions_method: INTERACTIONS_METHOD,
            sequences,
            ligand_neighborhoods: ligandNeighborhoods,
            partner_contacts: partnerContacts
        };

        await fs.mkdir(path.dirname(outputPath), { recursive: true });
        await fs.writeFile(outputPath, JSON.stringify(result, null, 2));
        console.error(`Success! Written to ${outputPath}`);

    } catch (e) {
        console.error("Error:", e);
        process.exit(1);
    }
}

const args = process.argv.slice(2);
if (args.length < 3) {
    console.error("Usage: npx tsx extract_structure_data.tsx <cif_path> <rcsb_id> <output_json>");
    process.exit(1);
}

runExtraction(args[0], args[1], args[2]);