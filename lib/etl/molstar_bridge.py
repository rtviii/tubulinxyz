"""
Bridge to Molstar TypeScript extraction scripts.
"""

import json
import os
import signal
import shutil
import subprocess
from pathlib import Path
from typing import Optional
from loguru import logger

from lib.types import (
    MolstarExtractionResult,
    ObservedSequenceData,
    ObservedResidue,
    LigandBindingSite,
    BindingSiteResidue,
    RawPartnerContact,
)


def extraction_timeout(cif_path: Path) -> int:
    """Seconds allowed for one extraction: ten minutes, plus four seconds for every MB
    of mmCIF beyond 100 (the axoneme entries are 350 to 530 MB)."""
    try:
        size_mb = os.path.getsize(cif_path) / 1e6
    except OSError:
        size_mb = 0
    return int(600 + 4 * max(0.0, size_mb - 100))


def run_molstar_extraction(
    cif_path: Path,
    rcsb_id: str,
    output_path: Path,
    script_path: Path,
    project_root: Path,
    timeout: Optional[int] = None,
) -> Optional[MolstarExtractionResult]:
    if timeout is None:
        timeout = extraction_timeout(cif_path)
    local_tsx = project_root / "node_modules" / ".bin" / "tsx"

    if local_tsx.exists():
        cmd = [str(local_tsx), str(script_path)]
    else:
        logger.warning("Local tsx not found, falling back to npx")
        cmd = ["npx", "tsx", str(script_path)]

    cmd.extend([str(cif_path), rcsb_id.upper(), str(output_path)])

    try:
        # Own process group: tsx starts node as a child, and killing only tsx on a
        # timeout leaves node running (and holding gigabytes) as an orphan.
        proc = subprocess.Popen(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
            cwd=project_root, start_new_session=True,
        )
        try:
            _, stderr = proc.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.communicate()
            logger.error(f"Molstar extraction timed out after {timeout}s for {rcsb_id}")
            return None

        if proc.returncode != 0:
            logger.error(
                f"Molstar extraction failed for {rcsb_id}: {stderr[:500]}"
            )
            return None

        return parse_extraction_result(output_path)
    except Exception as e:
        logger.error(f"Molstar extraction error for {rcsb_id}: {e}")
        return None


RENDER_SCRIPT = Path(__file__).resolve().parent.parent.parent / "scripts_and_artifacts" / "render_thumbnail.tsx"


def run_thumbnail_render(
    cif_path: Path,
    rcsb_id: str,
    profile_path: Path,
    output_path: Path,
    project_root: Path,
    timeout: int = 120,
) -> bool:
    """Render a structure thumbnail using headless Molstar. Returns True on success."""
    local_tsx = project_root / "node_modules" / ".bin" / "tsx"

    if local_tsx.exists():
        cmd = [str(local_tsx), str(RENDER_SCRIPT)]
    else:
        logger.warning("Local tsx not found, falling back to npx")
        cmd = ["npx", "tsx", str(RENDER_SCRIPT)]

    cmd.extend([str(cif_path), rcsb_id.upper(), str(profile_path), str(output_path)])

    # In a headless Linux container, molstar's WebGL backend (via the `gl`
    # npm package) needs a display server to create a GL context against,
    # even though the actual rendering goes to an offscreen framebuffer.
    # `xvfb-run` provides a per-invocation virtual display. Skip the wrap on
    # hosts without xvfb-run (e.g. macOS dev), where headless-gl talks to
    # the native graphics stack directly.
    if shutil.which("xvfb-run"):
        cmd = ["xvfb-run", "-a", "-s", "-screen 0 1024x768x24 -ac", *cmd]

    try:
        result = subprocess.run(
            cmd, capture_output=True, text=True, timeout=timeout, cwd=project_root
        )

        if result.returncode != 0:
            logger.error(f"Thumbnail render failed for {rcsb_id}: {result.stderr[:500]}")
            return False

        logger.debug(f"Thumbnail rendered: {output_path}")
        return True

    except subprocess.TimeoutExpired:
        logger.error(f"Thumbnail render timed out for {rcsb_id}")
        return False
    except Exception as e:
        logger.error(f"Thumbnail render error for {rcsb_id}: {e}")
        return False


def parse_extraction_result(output_path: Path) -> Optional[MolstarExtractionResult]:
    if not output_path.exists():
        return None

    try:
        with open(output_path) as f:
            raw = json.load(f)

        sequences = [
            ObservedSequenceData(
                auth_asym_id=seq["auth_asym_id"],
                entity_id=seq["entity_id"],
                residues=[
                    ObservedResidue(
                        auth_seq_id=r["auth_seq_id"],
                        label_seq_id=r["label_seq_id"],
                        comp_id=r["comp_id"],
                        one_letter=r["one_letter"],
                    )
                    for r in seq["residues"]
                ],
            )
            for seq in raw.get("sequences", [])
        ]

        # Parse ligand neighborhoods into LigandBindingSite objects.
        # Handles both old format (observed_index) and new format (auth_seq_id)
        # via the BindingSiteResidue validation alias.
        binding_sites = []
        for lig in raw.get("ligand_neighborhoods", []):
            residues = []
            for r in lig.get("neighborhood_residues", []):
                # Support both field names during transition
                seq_id = r.get("auth_seq_id", r.get("observed_index"))
                residues.append(
                    BindingSiteResidue(
                        auth_asym_id=r["auth_asym_id"],
                        auth_seq_id=seq_id,
                        comp_id=r["comp_id"],
                        interactions=r.get("interactions"),
                    )
                )
            binding_sites.append(
                LigandBindingSite(
                    ligand_comp_id=lig["ligand_comp_id"],
                    ligand_auth_asym_id=lig["ligand_auth_asym_id"],
                    ligand_auth_seq_id=lig["ligand_auth_seq_id"],
                    residues=residues,
                )
            )

        # Parse inter-chain partner contacts (family-blind; the collector classifies
        # which side is a MAP and which is tubulin). Mirrors the ligand loop above.
        partner_contacts = []
        for pc in raw.get("partner_contacts", []):
            residues = []
            for r in pc.get("contact_residues", []):
                seq_id = r.get("auth_seq_id", r.get("observed_index"))
                residues.append(
                    BindingSiteResidue(
                        auth_asym_id=r["auth_asym_id"],
                        auth_seq_id=seq_id,
                        comp_id=r["comp_id"],
                        interactions=r.get("interactions"),
                    )
                )
            partner_contacts.append(
                RawPartnerContact(
                    partner_auth_asym_id=pc["partner_auth_asym_id"],
                    contacted_auth_asym_id=pc["contacted_auth_asym_id"],
                    residues=residues,
                )
            )

        return MolstarExtractionResult(
            rcsb_id=raw["rcsb_id"],
            sequences=sequences,
            ligand_neighborhoods=binding_sites,
            partner_contacts=partner_contacts,
        )

    except Exception as e:
        logger.error(f"Failed to parse extraction result from {output_path}: {e}")
        return None
