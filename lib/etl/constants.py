import os


TUBETL_DATA      = os.environ.get("TUBETL_DATA")
NEO4J_URI        = os.environ.get('NEO4J_URI')
NEO4J_USER       = os.environ.get('NEO4J_USER')
NEO4J_CURRENTDB  = os.environ.get('NEO4J_CURRENTDB')
NEO4J_PASSWORD   = os.environ.get('NEO4J_PASSWORD')
NCBI_TAXA_SQLITE = os.environ.get("NCBI_TAXA_SQLITE")

# Entries with this many polymer chains or more are not ingested, and `cli.py
# prune-over-limit` removes the ones already present. The count is RCSB's
# rcsb_entry_info.deposited_polymer_entity_instance_count. The lattice and axoneme
# reconstructions above it (450 to 1500 chains) take hours to extract and add
# nothing the smaller entries do not show.
MAX_CHAINS = 50
