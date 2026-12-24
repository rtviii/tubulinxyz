import asyncio
import os
import random
from pathlib import Path
from typing import Optional
import typer
from rich.console import Console
from neo4j import GraphDatabase, Driver
from typing_extensions import Annotated
from lib.etl.collector import TubulinETLCollector
from lib.etl.assets import GlobalOps, TubulinStructureAssets
from lib.etl.constants import NEO4J_URI, NEO4J_USER, NEO4J_CURRENTDB, NEO4J_PASSWORD
from neo4j_tubxz.db_lib_builder import Neo4jAdapter
from neo4j_tubxz.db_lib_reader import Neo4jReader
from rich.table import Table
from neo4j_tubxz.models import StructureFilters  # <--- ADD THIS IMPORT



app = typer.Typer(
    help="CLI for collecting and uploading Tubulin structure data.",
    add_completion=False
)
console = Console()  

def get_db_driver() -> Driver:
    """Initializes and returns a Neo4j Driver instance."""
    if not all([NEO4J_URI, NEO4J_USER, NEO4J_PASSWORD, NEO4J_CURRENTDB]):
        raise EnvironmentError("Missing Neo4j environment variables!")
    try:
        return GraphDatabase.driver(
            NEO4J_URI, 
            auth=(NEO4J_USER, NEO4J_PASSWORD), 
            database=NEO4J_CURRENTDB
        )
    except Exception as e:
        console.print(f"[bold red]Failed to create Neo4j driver:[/bold red] {e}")
        raise typer.Exit(code=1)

@app.command(name="collect-one")
def collect_one(
    rcsb_id: Annotated[str, typer.Argument(help="The 4-character PDB ID to collect.")],
    overwrite: Annotated[bool, typer.Option("--overwrite", "-o", help="Overwrite existing profile on disk.")] = False
):
    """
    Fetches a single structure from RCSB and saves its profile to disk.
    """
    rcsb_id = rcsb_id.upper()
    console.print(f"Attempting to collect [bold magenta]{rcsb_id}[/bold magenta]...", style="cyan")

    try:
        collector = TubulinETLCollector(rcsb_id)
        # Check if it exists *before* running the async collector
        if not overwrite and os.path.exists(collector.assets.paths.profile):
            console.print(f"[yellow]Skipped:[/yellow] Profile for {rcsb_id} already exists. Use -o to overwrite.")
            return

        profile = asyncio.run(collector.generate_profile(overwrite=overwrite))
        # console.print(f"[bold green]Successfully collected and saved profile:[/bold green] {profile.rcsb_id}")
        console.print(f"Profile saved at: {collector.assets.paths.profile}")
    
    except Exception as e:
        console.print(f"[bold red]Error collecting {rcsb_id}:[/bold red] {e}")
        import traceback
        traceback.print_exc()
        raise typer.Exit(code=1)

@app.command(name="collect-missing")
def collect_missing(
    upload: Annotated[bool, typer.Option("--upload", "-u", help="Ingest each structure into Neo4j right after collecting it, so the catalogue fills incrementally instead of all at once at the end.")] = False,
):
    """
    Finds all tubulin structures on RCSB that are missing locally,
    then collects and saves them all.

    With --upload, each structure is also ingested into Neo4j immediately
    after it is collected. The bootstrap script uses this so the catalogue
    page fills in structure-by-structure during the multi-hour collection
    phase, instead of staying empty until the separate upload step at the end.
    """
    console.print("Finding missing profiles (RCSB vs. Local Disk)...", style="cyan")
    
    try:
        missing_ids = GlobalOps.missing_profiles()
    except Exception as e:
        console.print(f"[bold red]Error fetching list of missing profiles:[/bold red] {e}")
        raise typer.Exit(code=1)

    if not missing_ids:
        console.print("✨ [bold green]All local profiles are up-to-date with RCSB![/bold green]")
        return

    console.print(f"Found [bold yellow]{len(missing_ids)}[/bold yellow] new structures to collect.")

    # Open the DB adapter up front so an unreachable Neo4j fails immediately,
    # instead of after a multi-hour collection run. The serial collect loop
    # below reuses this one adapter (the Neo4j driver pools connections).
    adapter = None
    if upload:
        try:
            adapter = get_db_adapter()
        except Exception as e:
            console.print(f"[bold red]--upload requested but Neo4j is unreachable:[/bold red] {e}")
            raise typer.Exit(code=1)
        console.print("[cyan]--upload enabled: each structure is ingested into Neo4j as soon as it is collected.[/cyan]")

    success_count = 0
    fail_count = 0
    upload_fail_count = 0
    failed_ids = []

    try:
        for rcsb_id in missing_ids:
            console.print(f"--- Collecting [bold magenta]{rcsb_id}[/bold magenta]... ---")
            try:
                collector = TubulinETLCollector(rcsb_id)
                asyncio.run(collector.generate_profile(overwrite=False))
                console.print(f"[green]Successfully collected {rcsb_id}[/green]")
                success_count += 1
            except Exception as e:
                console.print(f"[bold red]!!! Failed to collect {rcsb_id}:[/bold red] {e}")
                fail_count += 1
                failed_ids.append(rcsb_id)
                continue

            if adapter is not None:
                try:
                    adapter.add_total_structure(rcsb_id, disable_exists_check=False)
                    # Stable, greppable marker line for the bootstrap status reporter.
                    console.print(f"Uploaded {rcsb_id} to Neo4j")
                except Exception as e:
                    upload_fail_count += 1
                    console.print(f"[yellow]Collected {rcsb_id} but Neo4j ingest failed (upload-missing will retry it): {e}[/yellow]")
    finally:
        if adapter is not None:
            adapter.close()

    console.print("\n--- [bold]Collection Complete[/bold] ---")
    console.print(f"[green]Successful:[/green] {success_count}")
    console.print(f"[red]Failed:[/red] {fail_count}")
    if upload:
        console.print(f"[yellow]Neo4j ingest failures (will be retried by upload-missing):[/yellow] {upload_fail_count}")
    if failed_ids:
        console.print(f"[red]Failed IDs:[/red] {', '.join(failed_ids)}")

def get_all_structs_in_db(driver: Driver) -> list[str]:
    """
    Fetches a list of all rcsb_id strings from Structure nodes in Neo4j.
    """
    console.print("Querying database for existing structure IDs...", style="cyan")
    query = "MATCH (s:Structure) RETURN s.rcsb_id AS rcsb_id"
    
    try:
        with driver.session() as session:
            results = session.run(query)
            struct_ids = [record["rcsb_id"] for record in results]
            console.print(f"Found [bold yellow]{len(struct_ids)}[/bold yellow] structures in database.")
            return struct_ids
    except Exception as e:
        console.print(f"[bold red]Error querying database:[/bold red] {e}")
        raise typer.Exit(code=1)


from concurrent.futures import ThreadPoolExecutor, as_completed

@app.command(name="upload-missing")
def upload_missing(
    workers: Annotated[int, typer.Option("--workers", "-w", help="Number of parallel workers")] = 8
):
    """
    Finds all structures on disk that are missing from the Neo4j database,
    then uploads them all in parallel.
    """
    console.print("Finding local profiles missing from the database...", style="cyan")
    db_driver = None
    
    try:
        local_profiles = set(GlobalOps.list_profiles())
        if not local_profiles:
            console.print("[yellow]No local profiles found in TUBETL_DATA.[/yellow]")
            return

        db_driver = get_db_driver()
        db_profiles = set(get_all_structs_in_db(db_driver))
        
        missing_from_db = sorted(list(local_profiles - db_profiles))

        if not missing_from_db:
            console.print("[bold green]Database is fully synced with local profiles![/bold green]")
            return

        console.print(f"Found [bold yellow]{len(missing_from_db)}[/bold yellow] structures to upload with {workers} workers.")
        
        success_count = 0
        fail_count = 0
        failed_ids = []

        def upload_one_structure(rcsb_id: str) -> tuple[str, bool, str]:
            """Returns (rcsb_id, success, error_msg)"""
            try:
                adapter = get_db_adapter()  # Each thread gets its own adapter
                adapter.add_total_structure(rcsb_id, disable_exists_check=True)
                return (rcsb_id, True, "")
            except Exception as e:
                return (rcsb_id, False, str(e))

        with ThreadPoolExecutor(max_workers=workers) as executor:
            futures = {executor.submit(upload_one_structure, rid): rid for rid in missing_from_db}
            
            for future in as_completed(futures):
                rcsb_id, success, error_msg = future.result()
                if success:
                    console.print(f"[green]Uploaded {rcsb_id}[/green]")
                    success_count += 1
                else:
                    console.print(f"[red]Failed {rcsb_id}:[/red]", markup=True)
                    console.print(error_msg, markup=False)
                    fail_count += 1
                    failed_ids.append(rcsb_id)

        console.print("\n--- [bold]Upload Complete[/bold] ---")
        console.print(f"[green]Successful:[/green] {success_count}")
        console.print(f"[red]Failed:[/red] {fail_count}")
        if failed_ids:
            console.print(f"[red]Failed IDs:[/red] {', '.join(failed_ids)}")

    except Exception as e:
        console.print("[bold red]An error occurred during the upload-missing operation:[/bold red]")
        console.print(str(e), markup=False)
        import traceback
        traceback.print_exc()
        raise typer.Exit(code=1)
    finally:
        if db_driver:
            db_driver.close()
            console.print("Database connection closed.", style="dim")

@app.command(name="db-stats")
def db_stats():
    """
    Display basic statistics about the Neo4j database content.
    """
    reader = Neo4jReader()
    try:
        ids = reader.all_structure_ids()
        console.print(f"[bold]Structures:[/bold] {len(ids)}")
        with reader.adapter.driver.session() as session:
            for side in ("source", "host"):
                n = session.run(
                    f"MATCH (s:Structure) UNWIND s.{'src' if side == 'source' else 'host'}_organism_ids AS t "
                    "RETURN count(DISTINCT t) AS n"
                ).single()["n"]
                console.print(f"[bold]{side.capitalize()} organisms:[/bold] {n}")
            bound = session.run(
                "MATCH ()-[r:NEAR_POLYMER]->() "
                "RETURN count(r) AS edges, count(CASE WHEN r.contact_count > 0 THEN 1 END) AS bound"
            ).single()
            console.print(
                f"[bold]Ligand-chain pairs in contact:[/bold] {bound['bound']} of {bound['edges']} within 5 A"
            )
            table = Table("Node label", "Count")
            for r in session.run("MATCH (n) UNWIND labels(n) AS l RETURN l, count(*) AS n ORDER BY n DESC"):
                table.add_row(r["l"], str(r["n"]))
            console.print(table)
        console.print("[bold]Tubulin and partner families (entities):[/bold]")
        for f in reader.get_tubulin_families():
            console.print(f"  {f['family']}: {f['count']}")
    except Exception as e:
        console.print(f"[bold red]Error fetching stats:[/bold red] {e}")
        raise typer.Exit(code=1)
    finally:
        reader.adapter.close()

@app.command(name="inspect-struct")
def inspect_structure(
    rcsb_id: Annotated[Optional[str], typer.Argument(help="RCSB ID to inspect. If omitted, picks random.")] = None
):
    """
    Show one structure as the database holds it: its polypeptides and ligands.
    """
    reader = Neo4jReader()
    try:
        if not rcsb_id:
            ids = reader.all_structure_ids()
            if not ids:
                console.print("[red]The database holds no structures.[/red]")
                raise typer.Exit(code=1)
            rcsb_id = random.choice(ids)
        data = reader.get_structure(rcsb_id)
        if not data:
            console.print(f"[red]Structure {rcsb_id} not found in DB.[/red]")
            raise typer.Exit(code=1)

        s = data["structure"]
        console.print(f"[bold underline]{s['rcsb_id']}[/bold underline]  {s.get('citation_title') or 'no title'}")
        console.print(f"{s.get('expMethod') or 'method unknown'}, {s.get('resolution') or '?'} A, {s.get('citation_year') or 'no year'}")

        polypeptides = data["polypeptide_entities"]
        console.print(f"\n[bold]Polypeptides ({len(polypeptides)}):[/bold]")
        for e in polypeptides:
            chains = ", ".join(e.get("pdbx_strand_ids") or [])
            family = e.get("family") or "no family"
            console.print(f"  chains [yellow]{chains}[/yellow]: {e.get('pdbx_description') or 'N/A'} ({family})")

        ligands = data["ligand_entities"]
        console.print(f"\n[bold]Ligands ({len(ligands)}):[/bold]")
        for l in ligands:
            chem = l.get("chemical") or {}
            console.print(f"  [green]{chem.get('chemical_id') or l['entity'].get('chemical_id')}[/green]: {chem.get('chemical_name') or 'N/A'}")
    except typer.Exit:
        raise
    except Exception as e:
        console.print(f"[bold red]Error:[/bold red] {e}")
        raise typer.Exit(code=1)
    finally:
        reader.adapter.close()

@app.command(name="list-structs")
def list_structures(
    limit: int = 20,
    search: Optional[str] = None,
    min_year: Optional[int] = None,
    source_taxid: Optional[int] = None
):
    """
    Search structures with filters.
    """
    reader = Neo4jReader()
    filters = StructureFilters(
        limit=limit,
        search=search,
        year_min=min_year,
        sourceTaxa=[source_taxid] if source_taxid else None
    )
    try:
        found = reader.list_structures(filters)
        console.print(f"[bold]{found.total_count}[/bold] structures match.")
        table = Table("ID", "Year", "Resolution", "Title")
        for s in found.data:
            table.add_row(s.rcsb_id, str(s.citation_year or ""), str(s.resolution or ""), (s.citation_title or "N/A")[:60])
        console.print(table)
        if found.has_more:
            console.print(f"[dim]Showing the first {len(found.data)}; use --limit for more (up to 500).[/dim]")
    except Exception as e:
        console.print(f"[bold red]Error:[/bold red] {e}")
        raise typer.Exit(code=1)
    finally:
        reader.adapter.close()

@app.command(name="collect-all")
def collect_all(
    overwrite: Annotated[bool, typer.Option("--overwrite", "-o", help="Overwrite existing profiles on disk.")] = False,
    workers: Annotated[int, typer.Option("--workers", "-w", help="Number of parallel workers")] = 8,
):
    """
    Collects ALL tubulin structures from RCSB, optionally overwriting existing profiles.
    """
    console.print("Fetching complete list of tubulin structures from RCSB...", style="cyan")

    try:
        all_rcsb_ids = GlobalOps.current_rcsb_structs()
    except Exception as e:
        console.print(f"[bold red]Error fetching RCSB structure list:[/bold red] {e}")
        raise typer.Exit(code=1)

    if not all_rcsb_ids:
        console.print("[yellow]No tubulin structures found on RCSB.[/yellow]")
        return

    console.print(f"Found [bold yellow]{len(all_rcsb_ids)}[/bold yellow] total structures on RCSB.")

    to_process = all_rcsb_ids
    if not overwrite:
        existing = set(GlobalOps.list_profiles())
        to_process = [rid for rid in all_rcsb_ids if rid not in existing]
        console.print(f"Skipping {len(existing)} existing profiles. Processing [bold yellow]{len(to_process)}[/bold yellow] structures.")

    if not to_process:
        console.print("[bold green]All profiles already exist![/bold green]")
        return

    success_count = 0
    fail_count = 0
    failed_ids = []

    def collect_one(rcsb_id: str) -> tuple[str, bool, str]:
        try:
            collector = TubulinETLCollector(rcsb_id)
            asyncio.run(collector.generate_profile(overwrite=overwrite))
            return (rcsb_id, True, "")
        except Exception as e:
            return (rcsb_id, False, str(e))

    console.print(f"Collecting [bold yellow]{len(to_process)}[/bold yellow] structures with {workers} workers.")

    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {executor.submit(collect_one, rid): rid for rid in to_process}
        for i, future in enumerate(as_completed(futures), 1):
            rcsb_id, success, error_msg = future.result()
            if success:
                console.print(f"[{i}/{len(to_process)}] [green]{rcsb_id}[/green]")
                success_count += 1
            else:
                console.print(f"[{i}/{len(to_process)}] [red]{rcsb_id}: {error_msg}[/red]")
                fail_count += 1
                failed_ids.append(rcsb_id)

    console.print(f"\n[bold]Done:[/bold] {success_count} succeeded, {fail_count} failed.")
    if failed_ids:
        console.print(f"[red]Failed IDs:[/red] {', '.join(failed_ids)}")

from lib.etl.constants import NEO4J_CURRENTDB, NEO4J_PASSWORD, NEO4J_URI, NEO4J_USER
from neo4j_tubxz.db_lib_builder import Neo4jAdapter
from lib.etl.assets import GlobalOps, TubulinStructureAssets
import os
def get_db_adapter() -> Neo4jAdapter:
    """Factory for getting the Neo4j adapter."""
    return Neo4jAdapter(NEO4J_URI, NEO4J_USER, NEO4J_CURRENTDB, NEO4J_PASSWORD)


@app.command(name="init-db")
def init_db(
    skip_phylogeny: Annotated[bool, typer.Option("--skip-phylogeny", help="Skip phylogeny seeding (faster, but no taxonomy filtering)")] = False,
):
    """
    Initialize the Neo4j database (NEO4J_CURRENTDB) with constraints and phylogeny tree.

    Targets Neo4j Community: a single user database, no CREATE DATABASE.
    Exits non-zero if any constraint/index statement fails.
    """
    console.print(f"Target database: [bold]{NEO4J_CURRENTDB}[/bold] at [bold]{NEO4J_URI}[/bold]", style="cyan")

    try:
        adapter = Neo4jAdapter(NEO4J_URI, NEO4J_USER, NEO4J_CURRENTDB, NEO4J_PASSWORD)

        console.print("Creating constraints and indexes...")
        adapter.init_constraints()
        console.print("[green]Constraints created.[/green]")

        if not skip_phylogeny:
            console.print("Seeding phylogeny tree (this may take a minute)...")
            adapter.init_phylogenies()
            console.print("[green]Phylogeny tree seeded.[/green]")
        else:
            console.print("[yellow]Skipped phylogeny seeding.[/yellow]")

        adapter.close()
        console.print(f"[bold green]Database '{NEO4J_CURRENTDB}' initialized successfully![/bold green]")

    except Exception as e:
        console.print(f"[bold red]Error:[/bold red] {e}")
        import traceback
        traceback.print_exc()
        raise typer.Exit(code=1)


@app.command(name="upload-one")
def upload_one(
    rcsb_id: Annotated[str, typer.Argument(help="The 4-character PDB ID to upload from disk.")],
    overwrite: Annotated[bool, typer.Option("--overwrite", "-o", help="Overwrite if structure already exists")] = False,
):
    """
    Upload a single structure profile to Neo4j.
    """
    rcsb_id = rcsb_id.upper()
    console.print(f"Uploading [bold magenta]{rcsb_id}[/bold magenta] to Neo4j...", style="cyan")

    # Verify profile exists
    try:
        assets = TubulinStructureAssets(rcsb_id)
        if not os.path.exists(assets.paths.profile):
            raise FileNotFoundError(f"Profile not found at {assets.paths.profile}")
        console.print(f"Found profile: {assets.paths.profile}")
    except FileNotFoundError as e:
        console.print(f"[bold red]Error:[/bold red] {e}")
        raise typer.Exit(code=1)

    # Upload
    try:
        adapter = get_db_adapter()
        adapter.add_total_structure(rcsb_id, disable_exists_check=overwrite)
        adapter.close()
        console.print(f"[bold green]Successfully uploaded {rcsb_id}.[/bold green]")
    except Exception as e:
        console.print(f"[bold red]Error uploading {rcsb_id}:[/bold red] {e}")
        import traceback
        traceback.print_exc()
        raise typer.Exit(code=1)


@app.command(name="upload-all")
def upload_all(
    overwrite: Annotated[bool, typer.Option("--overwrite", "-o")] = False,
    limit: Annotated[int, typer.Option("--limit", "-n")] = 0,
    workers: Annotated[int, typer.Option("--workers", "-w")] = 8,
):
    """Upload all structure profiles from disk to Neo4j."""
    profiles = sorted(GlobalOps.list_profiles())
    if limit > 0:
        profiles = profiles[:limit]

    if not profiles:
        console.print("[yellow]No profiles found on disk.[/yellow]")
        raise typer.Exit(code=0)

    console.print(f"Uploading [bold]{len(profiles)}[/bold] profiles with {workers} workers.", style="cyan")

    success_count = 0
    error_count = 0
    failed_ids = []

    def upload_one(rcsb_id: str) -> tuple[str, bool, str]:
        try:
            adapter = get_db_adapter()
            adapter.add_total_structure(rcsb_id, disable_exists_check=overwrite)
            return (rcsb_id, True, "")
        except Exception as e:
            return (rcsb_id, False, str(e))

    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {executor.submit(upload_one, rid): rid for rid in profiles}
        for future in as_completed(futures):
            rcsb_id, success, error_msg = future.result()
            if success:
                console.print(f"[green]{rcsb_id}[/green]")
                success_count += 1
            else:
                console.print(f"[red]{rcsb_id}: {error_msg}[/red]")
                error_count += 1
                failed_ids.append(rcsb_id)

    console.print(f"\n[bold]Done:[/bold] {success_count} succeeded, {error_count} failed.")
    if failed_ids:
        console.print(f"[red]Failed IDs:[/red] {', '.join(failed_ids)}")


@app.command(name="reextract-contacts")
def reextract_contacts_cmd(
    rcsb_ids: Annotated[Optional[list[str]], typer.Argument(help="PDB IDs. Default: every entry whose extraction on disk predates the current script.")] = None,
    force: Annotated[bool, typer.Option("--force", "-f", help="Re-extract every profile on disk, stale or not.")] = False,
    upload: Annotated[bool, typer.Option("--upload", help="Re-upload each entry to Neo4j after patching its profile.")] = False,
    workers: Annotated[int, typer.Option("--workers", "-w", help="Parallel extractions. Keep at 1 where memory is tight: the largest entries need several GB each.")] = 1,
):
    """
    Re-run only the Mol* extraction (5A shells and typed contacts) for entries that
    already have a profile, and patch the profile in place. No RCSB calls, no alignment.
    """
    from lib.etl.collector import reextract_contacts, contacts_are_stale, current_contacts_method

    method = current_contacts_method()
    if rcsb_ids:
        todo = [r.upper() for r in rcsb_ids]
    else:
        profiles = sorted(GlobalOps.list_profiles())
        todo = profiles if force else [r for r in profiles if contacts_are_stale(r, method)]
        console.print(f"{len(todo)} of {len(profiles)} profiles to re-extract (method: {method}).", style="cyan")

    if not todo:
        console.print("[bold green]Contacts are current for every profile.[/bold green]")
        return

    def one(rcsb_id: str) -> tuple[str, bool, str]:
        try:
            n_sites, n_partners = reextract_contacts(rcsb_id)
            if upload:
                adapter = get_db_adapter()
                adapter.add_total_structure(rcsb_id, disable_exists_check=True)
            return (rcsb_id, True, f"{n_sites} ligand sites, {n_partners} partner contacts")
        except Exception as e:
            return (rcsb_id, False, str(e))

    ok = 0
    failed_ids = []
    with ThreadPoolExecutor(max_workers=max(1, workers)) as executor:
        for rcsb_id, success, msg in executor.map(one, todo):
            if success:
                ok += 1
                console.print(f"Re-extracted {rcsb_id}: {msg}")
            else:
                failed_ids.append(rcsb_id)
                console.print(f"[red]Failed to re-extract {rcsb_id}: {msg}[/red]")

    console.print(f"\n[bold]Done:[/bold] {ok} re-extracted, {len(failed_ids)} failed.")
    if failed_ids:
        console.print(f"[red]Failed IDs:[/red] {', '.join(failed_ids)}")


@app.command(name="delete-one")
def delete_one(
    rcsb_id: Annotated[str, typer.Argument(help="The 4-character PDB ID to delete.")],
    force: Annotated[bool, typer.Option("--force", "-f", help="Skip confirmation")] = False,
):
    """
    Delete a structure from Neo4j.
    """
    rcsb_id = rcsb_id.upper()
    
    if not force:
        confirm = typer.confirm(f"Are you sure you want to delete {rcsb_id}?")
        if not confirm:
            raise typer.Abort()

    try:
        adapter = get_db_adapter()
        if not adapter.check_structure_exists(rcsb_id):
            console.print(f"[yellow]Structure {rcsb_id} not found in database.[/yellow]")
            raise typer.Exit(code=0)
        
        adapter.delete_structure(rcsb_id)
        adapter.close()
        console.print(f"[bold green]Deleted {rcsb_id}.[/bold green]")
    except Exception as e:
        console.print(f"[bold red]Error:[/bold red] {e}")
        raise typer.Exit(code=1)


@app.command(name="backfill-contact-counts")
def backfill_contact_counts():
    """
    Set `contact_count` on the ligand and partner edges that lack it (edges written
    before the property existed): the number of residues on the edge that make a
    typed contact, read from the edge's own residues_json. Every "is it bound"
    query filters on this property, so until it is set an edge reads as not bound.
    Only edges without the property are touched; a no-op afterwards.
    """
    import json

    adapter = get_db_adapter()
    total = 0
    with adapter.driver.session() as session:
        for label in ("NEAR_POLYMER", "PARTNER_NEAR_POLYMER"):
            while True:
                rows = session.run(
                    f"MATCH ()-[r:{label}]->() WHERE r.contact_count IS NULL "
                    "RETURN elementId(r) AS id, r.residues_json AS j LIMIT 2000"
                ).data()
                if not rows:
                    break
                updates = [
                    {"id": row["id"],
                     "n": sum(1 for res in json.loads(row["j"] or "[]") if res.get("interactions"))}
                    for row in rows
                ]
                session.run(
                    f"UNWIND $rows AS row MATCH ()-[r:{label}]->() WHERE elementId(r) = row.id "
                    "SET r.contact_count = row.n",
                    rows=updates,
                ).consume()
                total += len(updates)
    adapter.close()
    console.print(f"contact_count set on {total} edges.")


@app.command(name="prune-over-limit")
def prune_over_limit(
    yes: Annotated[bool, typer.Option("--yes", "-y", help="Delete without asking.")] = False,
    dry_run: Annotated[bool, typer.Option("--dry-run", help="List what would be removed and stop.")] = False,
):
    """
    Remove the tubulin entries that are at or above the chain limit (MAX_CHAINS):
    their Structure in Neo4j and their folder in TUBETL_DATA (profile, mmCIF and
    everything else in it, including folders that hold only a half-collected mmCIF).
    Entries below the limit are not touched. A no-op once nothing is left.
    """
    import shutil
    from lib.etl.constants import MAX_CHAINS, TUBETL_DATA

    try:
        over = GlobalOps.over_limit_rcsb_structs()
    except Exception as e:
        console.print(f"[bold red]Could not list entries over the chain limit:[/bold red] {e}")
        raise typer.Exit(code=1)

    adapter = get_db_adapter()
    in_db = [r for r in over if adapter.check_structure_exists(r)]
    data_root = os.path.realpath(TUBETL_DATA)
    on_disk = [r for r in over if len(r) == 4 and os.path.isdir(os.path.join(data_root, r))]

    console.print(
        f"{len(over)} tubulin entries have {MAX_CHAINS} or more chains; "
        f"{len(in_db)} are in the database, {len(on_disk)} have a folder in {data_root}."
    )
    if not in_db and not on_disk:
        adapter.close()
        console.print("[bold green]Nothing to prune.[/bold green]")
        return
    if in_db:
        console.print(f"In database: {', '.join(in_db)}")
    if on_disk:
        console.print(f"On disk: {', '.join(on_disk)}")
    if dry_run:
        adapter.close()
        return
    if not yes and not typer.confirm("Delete these from the database and from disk?"):
        adapter.close()
        raise typer.Abort()

    for rcsb_id in in_db:
        adapter.delete_structure(rcsb_id)
    adapter.close()
    for rcsb_id in on_disk:
        shutil.rmtree(os.path.join(data_root, rcsb_id))
        console.print(f"Removed folder {rcsb_id}")

    console.print(f"[bold]Pruned:[/bold] {len(in_db)} from the database, {len(on_disk)} folders.")


@app.command(name="db-status")
def db_status():
    """
    Show database connection status and basic stats.
    """
    console.print(f"Connecting to [bold]{NEO4J_URI}[/bold] / [bold]{NEO4J_CURRENTDB}[/bold]...", style="cyan")
    
    try:
        adapter = get_db_adapter()
        
        # Test connection and get counts
        with adapter.driver.session() as session:
            result = session.run("""
                MATCH (s:Structure) WITH count(s) AS structures
                MATCH (e:Entity) WITH structures, count(e) AS entities
                MATCH (i:Instance) WITH structures, entities, count(i) AS instances
                MATCH (c:Chemical) WITH structures, entities, instances, count(c) AS chemicals
                MATCH (p:PhylogenyNode) WITH structures, entities, instances, chemicals, count(p) AS taxa
                MATCH (v:Variant) WITH structures, entities, instances, chemicals, taxa, count(v) AS variants
                RETURN structures, entities, instances, chemicals, taxa, variants
            """).single()
            
            console.print("\n[bold green]Connected successfully![/bold green]\n")
            console.print(f"  Structures:  {result['structures']}")
            console.print(f"  Entities:    {result['entities']}")
            console.print(f"  Instances:   {result['instances']}")
            console.print(f"  Chemicals:   {result['chemicals']}")
            console.print(f"  Taxa:        {result['taxa']}")
            console.print(f"  Variants:    {result['variants']}")
        
        adapter.close()
        
    except Exception as e:
        console.print(f"[bold red]Connection failed:[/bold red] {e}")
        raise typer.Exit(code=1)


@app.command(name="render-thumbnail")
def render_thumbnail(
    rcsb_id: Annotated[str, typer.Argument(help="The 4-character PDB ID to render.")],
    overwrite: Annotated[bool, typer.Option("--overwrite", "-o", help="Re-render if thumbnail exists")] = False,
):
    """
    Render a thumbnail for a single structure.
    """
    from lib.etl.molstar_bridge import run_thumbnail_render
    from api.config import PROJECT_ROOT

    rcsb_id = rcsb_id.upper()
    assets = TubulinStructureAssets(rcsb_id)

    if not os.path.exists(assets.paths.profile):
        console.print(f"[bold red]Profile not found for {rcsb_id}.[/bold red]")
        raise typer.Exit(code=1)

    if not os.path.exists(assets.paths.cif):
        console.print(f"[bold red]CIF file not found for {rcsb_id}.[/bold red]")
        raise typer.Exit(code=1)

    if not overwrite and os.path.exists(assets.paths.thumbnail):
        console.print(f"[yellow]Thumbnail already exists for {rcsb_id}. Use -o to overwrite.[/yellow]")
        return

    console.print(f"Rendering thumbnail for [bold magenta]{rcsb_id}[/bold magenta]...", style="cyan")

    ok = run_thumbnail_render(
        cif_path=Path(assets.paths.cif),
        rcsb_id=rcsb_id,
        profile_path=Path(assets.paths.profile),
        output_path=Path(assets.paths.thumbnail),
        project_root=PROJECT_ROOT,
    )

    if ok:
        console.print(f"[bold green]Thumbnail saved:[/bold green] {assets.paths.thumbnail}")
    else:
        console.print(f"[bold red]Thumbnail render failed for {rcsb_id}.[/bold red]")
        raise typer.Exit(code=1)


@app.command(name="render-thumbnails")
def render_thumbnails(
    workers: Annotated[int, typer.Option("--workers", "-w", help="Number of parallel workers")] = 4,
    overwrite: Annotated[bool, typer.Option("--overwrite", "-o", help="Re-render existing thumbnails")] = False,
):
    """
    Render thumbnails for all collected profiles that don't have one yet.
    """
    from lib.etl.molstar_bridge import run_thumbnail_render
    from api.config import PROJECT_ROOT

    console.print("Scanning for profiles missing thumbnails...", style="cyan")

    all_profiles = GlobalOps.list_profiles()
    to_render = []
    for rcsb_id in all_profiles:
        assets = TubulinStructureAssets(rcsb_id)
        if overwrite or not os.path.exists(assets.paths.thumbnail):
            to_render.append(rcsb_id)

    if not to_render:
        console.print("[bold green]All thumbnails are up to date.[/bold green]")
        return

    console.print(f"Rendering [bold yellow]{len(to_render)}[/bold yellow] thumbnails with {workers} workers.")

    success_count = 0
    fail_count = 0

    def render_one(rcsb_id: str) -> tuple[str, bool]:
        assets = TubulinStructureAssets(rcsb_id)
        ok = run_thumbnail_render(
            cif_path=Path(assets.paths.cif),
            rcsb_id=rcsb_id,
            profile_path=Path(assets.paths.profile),
            output_path=Path(assets.paths.thumbnail),
            project_root=PROJECT_ROOT,
        )
        return (rcsb_id, ok)

    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {executor.submit(render_one, rid): rid for rid in to_render}
        for i, future in enumerate(as_completed(futures), 1):
            rcsb_id, ok = future.result()
            if ok:
                console.print(f"[{i}/{len(to_render)}] [green]{rcsb_id}[/green]")
                success_count += 1
            else:
                console.print(f"[{i}/{len(to_render)}] [red]{rcsb_id}[/red]")
                fail_count += 1

    console.print(f"\n[bold]Done:[/bold] {success_count} rendered, {fail_count} failed.")


@app.command(name="weekly-ingest")
def weekly_ingest(
    workers: Annotated[int, typer.Option("--workers", "-w", help="DEPRECATED: ignored. Weekly ingest is single-threaded by design (collect and upload share the same Neo4j writer and must not run concurrently).")] = 1,
):
    """
    Automated weekly ingestion: for each new PDB structure, collect it AND
    ingest it into Neo4j in a single sequential pass. Writes structured
    status JSON to /var/log/tubxz/last_ingest_status.json. Designed to be
    called by cron inside the scheduler container.

    Single-pass / interleaved design (replaced the older two-phase
    collect-everything-then-upload-everything flow):
      - the catalogue page sees new structures appear as they're processed,
        not all at once at the end
      - a partially-completed run leaves the DB in a consistent state
        (every uploaded structure has a complete profile on disk)
      - collect and upload never run as concurrent Neo4j writers
    """
    import json
    from datetime import datetime, timezone

    log_dir = Path("/var/log/tubxz")
    log_dir.mkdir(parents=True, exist_ok=True)

    status = {
        "started_at": datetime.now(timezone.utc).isoformat(),
        "finished_at": None,
        "collect_new": 0,
        "collect_failed": 0,
        "upload_new": 0,
        "upload_failed": 0,
        "errors": [],
    }

    console.print("=== Weekly Ingest: collecting + uploading missing structures ===")

    # Open the Neo4j connection up front so an unreachable DB fails fast
    # (instead of after a multi-hour collection phase). The interleaved loop
    # below reuses this one adapter -- the driver pools connections.
    adapter = None
    try:
        adapter = get_db_adapter()
    except Exception as e:
        status["errors"].append(f"neo4j_connect:{str(e)[:200]}")
        console.print(f"[bold red]Neo4j unreachable, aborting weekly-ingest:[/bold red] {e}")
        status["finished_at"] = datetime.now(timezone.utc).isoformat()
        (log_dir / "last_ingest_status.json").write_text(json.dumps(status, indent=2))
        raise typer.Exit(code=1)

    try:
        missing_ids = GlobalOps.missing_profiles()
        status["collect_total"] = len(missing_ids)
        status["upload_total"] = len(missing_ids)
    except Exception as e:
        status["errors"].append(f"list_missing:{str(e)[:200]}")
        console.print(f"[red]Error listing missing profiles: {e}[/red]")
        missing_ids = []

    if not missing_ids:
        console.print("No new structures to ingest.")
    else:
        console.print(f"Found {len(missing_ids)} new structures to collect + upload.")
        for rcsb_id in missing_ids:
            # Step A: collect to disk
            try:
                collector = TubulinETLCollector(rcsb_id)
                asyncio.run(collector.generate_profile(overwrite=False))
                status["collect_new"] += 1
                console.print(f"[green]Collected {rcsb_id}[/green]")
            except Exception as e:
                status["collect_failed"] += 1
                status["errors"].append(f"collect:{rcsb_id}:{str(e)[:200]}")
                console.print(f"[red]Failed to collect {rcsb_id}: {e}[/red]")
                continue  # no point trying to upload if we couldn't collect

            # Step B: upload to Neo4j (same sequential pass, same adapter)
            try:
                adapter.add_total_structure(rcsb_id, disable_exists_check=False)
                status["upload_new"] += 1
                console.print(f"[green]Uploaded {rcsb_id} to Neo4j[/green]")
            except Exception as e:
                status["upload_failed"] += 1
                status["errors"].append(f"upload:{rcsb_id}:{str(e)[:200]}")
                console.print(f"[red]Failed to upload {rcsb_id}: {e}[/red]")

    status["finished_at"] = datetime.now(timezone.utc).isoformat()

    # Write status file for the /ingest-status endpoint
    status_file = log_dir / "last_ingest_status.json"
    status_file.write_text(json.dumps(status, indent=2))
    console.print(f"Status written to {status_file}")

    # Rotate old log files (keep last 12)
    log_files = sorted(log_dir.glob("ingest_*.log"), key=lambda p: p.stat().st_mtime, reverse=True)
    for old_log in log_files[12:]:
        old_log.unlink()

    console.print(f"=== Weekly Ingest complete: {status['collect_new']} collected, {status['upload_new']} uploaded ===")

    if status["errors"]:
        raise typer.Exit(code=1)


if __name__ == "__main__":
    # Ensure environment variables are set
    if not os.environ.get("TUBETL_DATA") or not os.environ.get("NEO4J_URI"):
        console.print("[bold red]Error: Environment variables (e.g., TUBETL_DATA, NEO4J_URI) are not set.[/bold red]")
        console.print("Please source your environment file before running the CLI.")
        exit(1)
    app()
