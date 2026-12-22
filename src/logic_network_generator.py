import os
from src.env_flags import env_flag, validate_env
import uuid
from collections import Counter
from typing import Dict, List, Any, NamedTuple, Optional, Sequence, Set, Tuple

import pandas as pd
from pandas import DataFrame
from py2neo import Graph  # type: ignore
from src.argument_parser import logger
from src.neo4j_connector import get_graph
from src.reaction_generator import (
    _complex_contains_entity_set,
    modifier_isoform_set_ids,
    get_terminal_components,
    MAX_VARIANTS,
    CAPPED_IDS,
    _int_env,
)


class PathwayResult(NamedTuple):
    """Result of pathway logic network generation.

    Attributes:
        logic_network: DataFrame containing the pathway logic network edges
        uuid_mapping: Dictionary mapping Reactome IDs to UUIDs
        catalyst_regulator_map: DataFrame containing catalyst and regulator information
        reaction_id_map: DataFrame mapping reaction UUIDs to Reactome reaction IDs
    """
    logic_network: pd.DataFrame
    uuid_mapping: Dict[str, str]
    catalyst_regulator_map: pd.DataFrame
    reaction_id_map: pd.DataFrame
    entity_uuid_registry: Dict[tuple, str] = {}
    # One flag per logic_network row: True for an edge the generator derived
    # from complex/set STRUCTURE at a root input or terminal output (assembly,
    # dissociation, composition), not from a curated reaction. Written to
    # boundary_edges.csv instead of logic_network.csv (deltasignal specs/044).
    boundary_mask: List[bool] = []


def _get_reactome_id_from_hash(decomposed_uid_mapping: pd.DataFrame, hash_value: str) -> str:
    """Extract reactome_id (stable ID) for a given hash from decomposed_uid_mapping."""
    return decomposed_uid_mapping.loc[
        decomposed_uid_mapping["uid"] == hash_value, "reactome_id"
    ].values[0]


def create_reaction_id_map(
    decomposed_uid_mapping: pd.DataFrame,
    best_matches: pd.DataFrame,
) -> pd.DataFrame:
    """Create a mapping between reaction UIDs, Reactome IDs, and input/output hashes.

    This function creates "virtual reactions" from best_matches, which pairs input
    and output combinations within biological reactions. Each best_match represents
    one possible transformation within a reaction.

    Why Virtual Reactions?
        A biological reaction in Reactome might have:
        - Multiple inputs (e.g., ATP, Water)
        - Multiple outputs (e.g., ADP, Phosphate)

        After decomposition (breaking down complexes and sets), we need to pair
        specific input combinations with specific output combinations. The Hungarian
        algorithm (used to create best_matches) optimally pairs these combinations.

        Each pairing becomes a "virtual reaction" with:
        - A unique UID (UUID v4)
        - The original Reactome reaction ID
        - An input_hash (identifying the input combination)
        - An output_hash (identifying the output combination)

    UID Strategy:
        - Each virtual reaction gets a NEW unique UID (UUID v4)
        - This UID is distinct from the original Reactome reaction ID
        - The UID is used to track transformations through the logic network
        - The Reactome ID preserves the link to the original biological reaction

    Example:
        Biological Reaction (Reactome ID: 12345):
            Inputs: Complex(A,B), ATP
            Outputs: Complex(A,B,P), ADP

        After decomposition and best matching:
            Virtual Reaction 1 (UID: uuid-1, Reactome ID: 12345):
                input_hash: "hash-of-A,B,ATP"
                output_hash: "hash-of-A,B,P,ADP"

        This virtual reaction can then be used to create entity→reaction→entity edges:
            A→VR1, B→VR1, ATP→VR1 (inputs), VR1→A, VR1→B, VR1→P, VR1→ADP (outputs)

    Args:
        decomposed_uid_mapping: Maps hashes to decomposed physical entities
        best_matches: DataFrame with 'incomming' and 'outgoing' hash columns
                     Each row represents an optimal input/output pairing

    Returns:
        DataFrame with columns:
            - uid: Unique identifier for this virtual reaction (UUID v4 string)
            - reactome_id: Original Reactome reaction ID
            - input_hash: Hash identifying the input combination
            - output_hash: Hash identifying the output combination

    Note:
        The function assumes best_matches comes from Hungarian algorithm optimal
        pairing, ensuring each input combination maps to exactly one output combination.
    """
    
    reaction_id_map_column_types = {
        "uid": str,
        "reactome_id": str,
        "input_hash": str,
        "output_hash": str,
    }

    rows = []
    for _, match in best_matches.iterrows():
        incomming_hash = match["incomming"]
        outgoing_hash = match["outgoing"]
        # reaction_id was attached when this best_match was emitted by
        # decompose_by_reactions, avoiding the ambiguity of reverse-deriving
        # it from the input hash (the same hash can appear under multiple
        # reactome_ids in decomposed_uid_mapping).
        reactome_id = match["reactome_id"]

        row = {
            "uid": str(uuid.uuid4()),
            "reactome_id": reactome_id,
            "input_hash": incomming_hash,
            "output_hash": outgoing_hash,
        }
        rows.append(row)

    reaction_id_map = pd.DataFrame(rows).astype(reaction_id_map_column_types)
    
    return reaction_id_map


def _bulk_fetch_reaction_links(
    graph: Graph,
    reaction_ids: List[str],
    cypher_template: str,
) -> List[Dict[str, Any]]:
    """Run a single Cypher query that joins many reactions to their linked
    entities (catalysts or regulators).

    cypher_template must use $reaction_ids and return one row per
    (reaction_id, entity_id) pair. Replaces the previous N+1-query loop
    that hit Neo4j once per reaction.
    """
    if not reaction_ids:
        return []
    try:
        return graph.run(cypher_template, reaction_ids=reaction_ids).data()
    except Exception:
        logger.error("Error in _bulk_fetch_reaction_links", exc_info=True)
        raise


_CATALYST_CYPHER = (
    "UNWIND $reaction_ids AS rid "
    "MATCH (reaction:ReactionLikeEvent {stId: rid})"
    "-[:catalystActivity]->(:CatalystActivity)"
    "-[:physicalEntity]->(catalyst:PhysicalEntity) "
    "RETURN reaction.stId AS reaction_id, catalyst.stId AS entity_id"
)

_POS_REG_CYPHER = (
    "UNWIND $reaction_ids AS rid "
    "MATCH (reaction:ReactionLikeEvent {stId: rid})"
    "-[:regulatedBy]->(:PositiveRegulation)"
    "-[:regulator]->(pe:PhysicalEntity) "
    "RETURN reaction.stId AS reaction_id, pe.stId AS entity_id"
)

_NEG_REG_CYPHER = (
    "UNWIND $reaction_ids AS rid "
    "MATCH (reaction:ReactionLikeEvent {stId: rid})"
    "-[:regulatedBy]->(:NegativeRegulation)"
    "-[:regulator]->(pe:PhysicalEntity) "
    "RETURN reaction.stId AS reaction_id, pe.stId AS entity_id"
)


# Both catalyst and regulator DataFrames share this schema so they can be
# concatenated and consumed by a single column-name reader downstream.
_CAT_REG_COLUMNS = ["reaction_id", "entity_id", "edge_type", "uuid", "reaction_uuid"]


def _bulk_fetch_reaction_entity_links(
    reaction_id_map: DataFrame,
    graph: Graph,
    cypher: str,
    edge_type: str,
) -> DataFrame:
    """Shared body for catalyst and regulator fetching."""
    rids_to_uuids: Dict[str, List[str]] = {}
    for _, row in reaction_id_map.iterrows():
        if pd.isna(row["uid"]):
            logger.error(f"No UUID found for reaction ID {row['reactome_id']}")
            continue
        rids_to_uuids.setdefault(row["reactome_id"], []).append(row["uid"])

    rows = _bulk_fetch_reaction_links(graph, list(rids_to_uuids.keys()), cypher)

    out_rows = []
    for record in rows:
        for reaction_uuid in rids_to_uuids.get(record["reaction_id"], []):
            out_rows.append({
                "reaction_id": record["reaction_id"],
                "entity_id": record["entity_id"],
                "edge_type": edge_type,
                "uuid": str(uuid.uuid4()),
                "reaction_uuid": reaction_uuid,
            })

    return pd.DataFrame(out_rows, columns=_CAT_REG_COLUMNS)


def get_catalysts_for_reaction(reaction_id_map: DataFrame, graph: Graph) -> DataFrame:
    """Fetch catalysts for all reactions in one bulk Cypher query."""
    return _bulk_fetch_reaction_entity_links(
        reaction_id_map, graph, _CATALYST_CYPHER, edge_type="catalyst"
    )


def get_positive_regulators_for_reaction(
    reaction_id_map: DataFrame,
    graph: Graph,
) -> DataFrame:
    """Fetch positive regulators for all reactions in one bulk Cypher query."""
    return _bulk_fetch_reaction_entity_links(
        reaction_id_map, graph, _POS_REG_CYPHER, edge_type="regulator"
    )


def get_negative_regulators_for_reaction(
    reaction_id_map: DataFrame,
    graph: Graph,
) -> DataFrame:
    """Fetch negative regulators for all reactions in one bulk Cypher query."""
    return _bulk_fetch_reaction_entity_links(
        reaction_id_map, graph, _NEG_REG_CYPHER, edge_type="regulator"
    )


def _get_non_null_values(df: pd.DataFrame, column: str) -> List[Any]:
    """Extract non-null values from a DataFrame column."""
    return [value for value in df[column].tolist() if not _is_missing_value(value)]


def _is_missing_value(value: Any) -> bool:
    """Return True for real nulls and stringified nulls from cached CSV reloads."""
    if pd.isna(value):
        return True
    if isinstance(value, str) and value.strip() in {"None", "nan", "NaN", "<NA>"}:
        return True
    return False


def _is_missing_reference_value(value: Any) -> bool:
    """Return True when a UID/reference field should not become a graph ID."""
    if _is_missing_value(value):
        return True
    return isinstance(value, str) and value.strip() == ""


def _get_hash_for_reaction(reaction_id_map: pd.DataFrame, uid: str, hash_type: str) -> str:
    """Get input_hash or output_hash for a given reaction UID."""
    return reaction_id_map.loc[
        reaction_id_map["uid"] == uid, hash_type
    ].iloc[0]


def _build_uid_index(decomposed_uid_mapping: pd.DataFrame) -> Dict[str, tuple]:
    """Build a lookup index from decomposed_uid_mapping for fast UID resolution.

    Returns a dict mapping each uid to (list_of_nested_uids, list_of_terminal_reactome_ids, stoich_map).
    stoich_map maps reference IDs (nested UIDs or terminal Reactome IDs) to their stoichiometry.
    """
    index: Dict[str, tuple] = {}
    for uid_val, group in decomposed_uid_mapping.groupby("uid"):
        nested_uids = [
            value for value in group["input_or_output_uid"].tolist()
            if not _is_missing_reference_value(value)
        ]
        terminal_ids = [
            value for value in group["input_or_output_reactome_id"].tolist()
            if not _is_missing_reference_value(value)
        ]
        stoich_map: Dict[str, int] = {}
        for _, row in group.iterrows():
            stoich_raw = row.get("stoichiometry")
            stoich = 1 if stoich_raw is None or pd.isna(stoich_raw) else int(stoich_raw)
            if not _is_missing_reference_value(row.get("input_or_output_uid")):
                stoich_map[row["input_or_output_uid"]] = stoich
            if not _is_missing_reference_value(row.get("input_or_output_reactome_id")):
                stoich_map[row["input_or_output_reactome_id"]] = stoich
        index[str(uid_val)] = (nested_uids, terminal_ids, stoich_map)
    return index


def _resolve_to_terminal_reactome_ids(
    uid_index: Dict[str, tuple],
    hash_value: str,
    visited: Optional[Set[str]] = None
) -> Dict[str, int]:
    """Recursively resolve a hash to its terminal Reactome IDs with stoichiometry.

    With full EntitySet decomposition, the decomposed_uid_mapping contains nested UIDs:
    a hash may point to other UIDs (input_or_output_uid) rather than terminal Reactome IDs
    (input_or_output_reactome_id). This function follows the UID chain to find the actual
    terminal entity IDs, multiplying stoichiometry through each level.

    Args:
        uid_index: Pre-built lookup index from _build_uid_index
        hash_value: The hash/UID to resolve
        visited: Set of already-visited hashes (cycle detection)

    Returns:
        Dict mapping terminal Reactome ID → cumulative stoichiometry
    """
    if visited is None:
        visited = set()
    if hash_value in visited:
        return {}
    visited.add(hash_value)

    entry = uid_index.get(hash_value)
    if entry is None:
        return {}

    nested_uids, terminal_ids, stoich_map = entry
    result: Dict[str, int] = {}

    for tid in terminal_ids:
        stoich = stoich_map.get(tid, 1)
        result[tid] = result.get(tid, 0) + stoich

    for nested_uid in nested_uids:
        parent_stoich = stoich_map.get(nested_uid, 1)
        sub_results = _resolve_to_terminal_reactome_ids(uid_index, nested_uid, visited)
        for tid, sub_stoich in sub_results.items():
            result[tid] = result.get(tid, 0) + parent_stoich * sub_stoich

    return result


def _uf_find(uid: str, unions: Dict[str, str]) -> str:
    """Walk the union-find chain to the root, with path compression."""
    if uid not in unions:
        return uid
    root = uid
    while root in unions:
        root = unions[root]
    cur = uid
    while cur in unions and unions[cur] != root:
        nxt = unions[cur]
        unions[cur] = root
        cur = nxt
    return root


def _canonicalize_registry(
    entity_uuid_registry: Dict[tuple, str],
    uuid_unions: Dict[str, str],
) -> None:
    """Rewrite every value in the registry to its union-find root.

    Called once after Phase 2's merges; turns the deferred unions into
    canonical UUIDs that downstream code can read directly.
    """
    if not uuid_unions:
        return
    for key, u in entity_uuid_registry.items():
        entity_uuid_registry[key] = _uf_find(u, uuid_unions)


def _get_or_create_entity_uuid(
    entity_dbId: str,
    source_reaction_uuid: str,
    target_reaction_uuid: str,
    entity_uuid_registry: Dict[tuple, str],
    uuid_unions: Optional[Dict[str, str]] = None,
) -> str:
    """Get or create UUID for entity based on its position in the pathway.

    Uses union-find to merge entities at connected positions in the pathway.
    Merges record source→target unions in `uuid_unions` rather than scanning
    the registry on every call — without that, repeated merges over a large
    registry are O(N²). The caller (`create_pathway_logic_network`) does a
    single canonicalization pass after Phase 2 finishes.

    If `uuid_unions` is omitted (e.g. tests calling this in isolation), a
    fresh map is allocated for the call. That keeps the previous semantics
    for single-shot use without forcing every call site to thread the map.
    """
    if uuid_unions is None:
        uuid_unions = {}

    target_key = (entity_dbId, target_reaction_uuid, "input")
    source_key = (entity_dbId, source_reaction_uuid, "output")

    target_uuid = entity_uuid_registry.get(target_key)
    if target_uuid is not None:
        target_uuid = _uf_find(target_uuid, uuid_unions)
    source_uuid = entity_uuid_registry.get(source_key)
    if source_uuid is not None:
        source_uuid = _uf_find(source_uuid, uuid_unions)

    if target_uuid and source_uuid and target_uuid == source_uuid:
        return target_uuid
    elif target_uuid and source_uuid:
        # Different roots — record source → target union (no registry scan)
        uuid_unions[source_uuid] = target_uuid
        return target_uuid
    elif target_uuid:
        entity_uuid_registry[source_key] = target_uuid
        return target_uuid
    elif source_uuid:
        entity_uuid_registry[target_key] = source_uuid
        return source_uuid
    else:
        new_uuid = str(uuid.uuid4())
        entity_uuid_registry[target_key] = new_uuid
        entity_uuid_registry[source_key] = new_uuid
        return new_uuid


def _assign_uuids(
    reactome_ids: List[str],
    source_reaction_uuid: str,
    target_reaction_uuid: str,
    entity_uuid_registry: Dict[tuple, str],
    uuid_unions: Optional[Dict[str, str]] = None,
) -> List[str]:
    """Assign position-aware UUIDs to entities based on their connections."""
    if uuid_unions is None:
        uuid_unions = {}
    return [
        _get_or_create_entity_uuid(
            entity_dbId, source_reaction_uuid, target_reaction_uuid,
            entity_uuid_registry, uuid_unions,
        )
        for entity_dbId in reactome_ids
    ]


def _register_entity_uuid(
    entity_dbId: str,
    reaction_uuid: str,
    role: str,
    entity_uuid_registry: Dict[tuple, str],
    boundary_eids: Optional[Set[str]] = None,
    boundary_cache: Optional[Dict[str, str]] = None,
) -> str:
    """Register an entity with a single role key, creating a new UUID if needed.

    Unlike _get_or_create_entity_uuid which creates both input and output keys,
    this only creates the specified role key. Used in Phase 1 to avoid spurious
    cross-role entries.

    When boundary_eids and boundary_cache are provided, entities in boundary_eids
    share a single UUID across all their appearances (via the cache). This ensures
    root inputs and terminal outputs get one UUID per stId within their role.

    Args:
        entity_dbId: Reactome database ID of the entity
        reaction_uuid: UUID of the reaction
        role: "input" or "output"
        entity_uuid_registry: Registry mapping (entity_dbId, reaction_uuid, role) -> UUID
        boundary_eids: Optional set of entity IDs that are boundary entities
        boundary_cache: Optional cache mapping entity_dbId -> shared UUID for boundary entities

    Returns:
        UUID for this entity at this position
    """
    key = (entity_dbId, reaction_uuid, role)
    if key not in entity_uuid_registry:
        if boundary_eids and boundary_cache is not None and entity_dbId in boundary_eids:
            if entity_dbId not in boundary_cache:
                boundary_cache[entity_dbId] = str(uuid.uuid4())
            entity_uuid_registry[key] = boundary_cache[entity_dbId]
        else:
            entity_uuid_registry[key] = str(uuid.uuid4())
    return entity_uuid_registry[key]


# Flags that were removed once the question they existed to ask was answered
# (see the flag-expiry policy in deltasignal specs/020). The names are still
# READ so that a stale value in a shell, a compose file or an unversioned
# benchmark script fails loudly instead of being silently ignored while the run
# measures the default. That silent-input failure mode has bitten this project
# four times (deltasignal DS #40-43).
_REMOVED_ENV = {
    "LNG_SHARE_VARIANT_NODES":
        "variant-node sharing is always on. See deltasignal "
        "specs/020-variant-node-sharing.",
    "LNG_BOUNDARY_LEAF_REUSE":
        "boundary leaves never reuse a node the root complex can reach at the time "
        "the leaf is chosen. See deltasignal specs/018-derived-edge-loops.",
}


def _reject_removed_env() -> None:
    """Raise if any removed LNG_* flag is set, or a live one holds a value it
    does not take. Safe to call repeatedly."""
    for name, why in sorted(_REMOVED_ENV.items()):
        if name in os.environ:
            raise ValueError(f"{name} was removed: {why}")
    validate_env(removed=_REMOVED_ENV)
    pool_active_via()
    pool_regen()
    from src.specialization import specialization_bridge_mode, specialization_closed_mode
    specialization_bridge_mode()
    specialization_closed_mode()


_POOL_ACTIVE_VIA = ("direct", "made_from")


def pool_active_via() -> str:
    """LNG_POOL_ACTIVE_VIA (deltasignal specs/039 amendments 6 and 7): how a
    pool's state is found to act downstream, for the base-state orientation.
    ``made_from`` (default since deltasignal adopted amendment 7, 2026-09-28):
    a catalyst or positive regulator edge into a reaction outside the pool's
    steps, directly or through a set-pool node; or an input edge from the state
    into a non-step reaction whose output is, or feeds the set-pool node of,
    such a catalyst or regulator (CCNA:CDK2 is made into the catalytic
    CCNA:p-T160-CDK2 by CAK). ``direct``: the first test only (amendment 6).
    Any other value is an error at startup."""
    value = os.environ.get("LNG_POOL_ACTIVE_VIA", "made_from")
    if value not in _POOL_ACTIVE_VIA:
        raise ValueError(f"LNG_POOL_ACTIVE_VIA must be one of {_POOL_ACTIVE_VIA}, got {value!r}")
    return value


_POOL_REGEN = ("entity", "protein")


def pool_regen() -> str:
    """LNG_POOL_REGEN (deltasignal specs/048 lever B2): how a multi-step pool
    path proves it regenerates what it consumes (specs/039 amendment 5).
    ``entity`` (default): every consumed non-R, non-small input is output again
    by a step of the path, compared by stable id. ``protein``: every protein a
    consumed input carries is output again, in any form, so a partner released
    under another stable id (RAS:GTP:activated RAF dimers, R-HSA-5672718 in and
    R-HSA-5672712 out) or modified (MAP2K in, p-2S MAP2K out) still counts.
    Any other value is an error at startup."""
    value = os.environ.get("LNG_POOL_REGEN", "entity")
    if value not in _POOL_REGEN:
        raise ValueError(f"LNG_POOL_REGEN must be one of {_POOL_REGEN}, got {value!r}")
    return value


def _register_phase1(
    vr_entities: Dict[str, tuple],
    entity_uuid_registry: Dict[tuple, str],
    root_input_eids: Set[str],
    root_input_uuid_cache: Dict[str, str],
    terminal_output_eids: Set[str],
    terminal_output_uuid_cache: Dict[str, str],
    vr_to_reaction: Optional[Dict[str, str]] = None,
) -> Dict[str, int]:
    """Phase 1 of UUID assignment: one key per (entity, virtual reaction, role).

    A Reactome reaction with EntitySet participants becomes several VIRTUAL
    reactions, one per member combination, and every one of them registers its
    own UUID for every participant. An entity common to all variants -- BCDX2 in
    HDR's strand-invasion reactions -- therefore exists as one node PER VARIANT:
    33 copies from 6 reactions, each a full copy with the same downstream edges.
    Nothing downstream can tell them apart, and any solver rule over the copies
    is wrong in one direction or the other: min over copies caps the container
    by whichever copy a perturbation missed (missed change); max lets one
    elevated copy lift it (false change). Both were measured on 81 pathways
    (deltasignal specs/016 P12): min over copies **-85 held-out** (p 0.0021),
    max over copies **-322** (p<0.0001). (An earlier revision of this docstring
    cited "-83 and -117"; -83 was a superseded intermediate and -117 is a
    DSB-Repair-only ACCURACY delta, not a held-out figure.)

    The registry KEY is unchanged -- Phase 2 looks entities up by virtual
    reaction (`entity_uuid_registry.get((on, p_vr, "output"))`) and would break
    if it moved. What changed is the UUID *value*: the keys of the SAME entity
    in the SAME role across the variants of ONE Reactome reaction now share one
    value, because the variant cache is keyed on the Reactome reaction.
    Variants that differ in WHICH set member they use have different entity ids
    and are not conflated. Copies across DIFFERENT reactions stay positional, as
    designed (bridging those was measured harmful four times). Boundary entities
    already share per stId through their caches and are left to them.

    This is unconditional; the LNG_SHARE_VARIANT_NODES flag that gated it was
    removed once measured (deltasignal specs/020). Edges fall 21.5% and nodes
    34.6%, but the node figure flatters it: sharing is a no-op in 47 of 92
    pathways and the median reduction among the 45 that move is 6.7%, so the
    spec names the edge figure as the conservative read. No pathway gains
    cyclic nodes, so this does not undo the specs/018 unwelding. 29 of 24,100
    predictions change; among cases both arms resolve identically the held-out
    net is zero on both ground-truth axes, though that conditioning drops 4,094
    cases as non-comparable and unconditioned both axes fall slightly
    (curator 20414->20400, experimental 611->609). Note most of the Phase-1
    photocopying is already undone downstream -- Phase 2 unions producer-output
    with consumer-input across variant pairs, and the boundary caches share per
    stId -- so only 1,431 of 29,655 (entity, reaction, role) contexts actually
    carry more than one node, and catalyst/regulator contexts carry none.

    Returns a small stats dict for the log.
    """
    vr_to_reaction = vr_to_reaction or {}
    variant_cache: Dict[tuple, str] = {}
    shared = 0
    unmapped = 0
    for vr_uid, (input_ids, output_ids, *_) in vr_entities.items():
        rxn = vr_to_reaction.get(str(vr_uid))
        if rxn in (None, "", "nan", "None"):
            # `reactome_id` read back from a cached CSV with no dtype turns a
            # missing id into the STRING "nan"; treated as a real key it would
            # collapse every such variant across reactions onto one uuid.
            unmapped += 1
        for role, ids, boundary_eids, boundary_cache in (
            ("input", input_ids, root_input_eids, root_input_uuid_cache),
            ("output", output_ids, terminal_output_eids, terminal_output_uuid_cache),
        ):
            for eid in ids:
                key = (eid, vr_uid, role)
                if (rxn not in (None, "", "nan", "None")
                        and eid not in boundary_eids
                        and key not in entity_uuid_registry):
                    vkey = (eid, rxn, role)
                    if vkey in variant_cache:
                        entity_uuid_registry[key] = variant_cache[vkey]
                        shared += 1
                        continue
                    u = _register_entity_uuid(eid, vr_uid, role, entity_uuid_registry,
                                              boundary_eids, boundary_cache)
                    variant_cache[vkey] = u
                    continue
                _register_entity_uuid(eid, vr_uid, role, entity_uuid_registry,
                                      boundary_eids, boundary_cache)
    logger.info(f"Variant-node sharing: {shared} (entity, reaction, role) registrations "
                f"reused a sibling variant's UUID ({len(variant_cache)} distinct)")
    if unmapped:
        logger.warning(f"Variant-node sharing: {unmapped} virtual reactions have no Reactome "
                       f"reaction id and were registered per-variant (sharing is inconsistent for them)")
    return {"shared": shared, "distinct": len(variant_cache), "unmapped": unmapped}


def _build_entity_producer_count(vr_entities: Dict[str, tuple]) -> Dict[str, int]:
    """Count how many VRs produce each entity as output.

    Used to determine OR logic on output edges: entities produced by
    multiple VRs get and_or="or" (either source can provide it).
    """
    count: Dict[str, int] = {}
    for vr_uid, (input_ids, output_ids, *_) in vr_entities.items():
        for eid in output_ids:
            count[eid] = count.get(eid, 0) + 1
    return count


def _build_reactome_to_vr_map(reaction_id_map: pd.DataFrame) -> Dict[str, List[str]]:
    """Build mapping from original Reactome reaction stable ID to list of virtual reaction UIDs.

    A single Reactome reaction can produce multiple virtual reactions (one per
    input/output pairing from the Hungarian algorithm).

    Args:
        reaction_id_map: DataFrame with 'reactome_id' and 'uid' columns

    Returns:
        Dict mapping reactome_id (stId) -> list of VR UIDs
    """
    reactome_to_vr: Dict[str, List[str]] = {}
    for _, row in reaction_id_map.iterrows():
        reactome_id = row["reactome_id"]
        vr_uid = row["uid"]
        reactome_to_vr.setdefault(reactome_id, []).append(vr_uid)
    return reactome_to_vr


def _parse_variant_members(variant_id: str) -> Set[str]:
    """Terminal member stIds encoded in a ``{parent}::variant::{m1_m2}`` id."""
    from src.variant_keys import variant_parts
    return set(variant_parts(variant_id)[1])


_variant_leafsets_cache: Dict[str, List[frozenset]] = {}
# Complexes whose set-variant expansion exceeded MAX_VARIANTS (issue #40) and were
# therefore bundled into one opaque node. Emission uses this to name them by their
# plain stId rather than a giant ``::variant::<all-leaves>`` id.
_variant_capped: Set[str] = set()


def _complex_variant_leafsets(complex_id: str) -> List[frozenset]:
    """Enumerate a complex's set-variants as FULL terminal-leaf sets.

    One frozenset per variant, each the complete terminal membership of that
    variant (fixed components + one choice per internal EntitySet + recursively
    for nested complexes). Unlike :func:`_expand_complex_variants` this returns
    flat leaf sets (no nested ``::variant::`` ids), which is what the emission
    node id and the member-set matching need.
    """
    import itertools
    from src.neo4j_connector import get_labels, get_complex_components, get_set_members

    if complex_id in _variant_leafsets_cache:
        return _variant_leafsets_cache[complex_id]

    components = get_complex_components(complex_id)
    if not components:
        result = [frozenset(get_terminal_components(complex_id))]
        _variant_leafsets_cache[complex_id] = result
        return result

    per_component_choices: List[List[frozenset]] = []
    for member_id in components:
        labels = get_labels(member_id)
        if "Complex" in labels and _complex_contains_entity_set(member_id):
            per_component_choices.append(_complex_variant_leafsets(member_id))
        elif (
            any(lbl in labels for lbl in ("EntitySet", "DefinedSet", "CandidateSet"))
            and member_id not in modifier_isoform_set_ids()
        ):
            choices = [frozenset(get_terminal_components(sm)) for sm in get_set_members(member_id)]
            per_component_choices.append(choices or [frozenset(get_terminal_components(member_id))])
        else:
            per_component_choices.append([frozenset(get_terminal_components(member_id))])

    cartesian_size = 1
    for choices in per_component_choices:
        cartesian_size *= max(1, len(choices))
    if MAX_VARIANTS > 0 and cartesian_size > MAX_VARIANTS:
        # Too many variants (issue #40): bundle the whole complex into one
        # opaque leaf-set rather than enumerating the product. Mirrors the
        # matching-layer cap in reaction_generator.get_broken_apart_ids so both
        # layers agree this complex is a single node.
        logger.warning(
            f"variant cap hit for complex {complex_id}: {cartesian_size} "
            f"variants > {MAX_VARIANTS}; bundling into one node"
        )
        _variant_capped.add(complex_id)
        result = [frozenset(get_terminal_components(complex_id))]
        _variant_leafsets_cache[complex_id] = result
        return result

    variants: List[frozenset] = []
    seen: Set[frozenset] = set()
    for combo in itertools.product(*per_component_choices):
        leaves = frozenset().union(*combo) if combo else frozenset()
        if leaves and leaves not in seen:
            seen.add(leaves)
            variants.append(leaves)
    result = variants or [frozenset(get_terminal_components(complex_id))]
    _variant_leafsets_cache[complex_id] = result
    return result


_matching_leaves_cache: Dict[str, frozenset] = {}


def _matching_leaves(entity_id: str) -> frozenset:
    """The member species of `entity_id` at the MATCHING layer's granularity.

    Mirrors :func:`reaction_generator.break_apart_entity` as a pure read (no
    store writes): EntitySets expand to their members; a Complex is kept atomic
    UNLESS it contains an EntitySet (then it decomposes); leaves return
    themselves. Crucially this preserves modified species (e.g. p-ERK), unlike
    :func:`get_terminal_components`, which collapses to the base reference
    protein. Used so emission can line a set participant up with the terminal
    reactome-ids the VR actually resolved to.
    """
    from src.neo4j_connector import get_labels, get_complex_components, get_set_members

    if entity_id in _matching_leaves_cache:
        return _matching_leaves_cache[entity_id]
    try:
        labels = get_labels(entity_id)
    except IndexError:
        labels = []

    out: Set[str] = set()
    if "Complex" in labels:
        if not _complex_contains_entity_set(entity_id):
            out = {str(entity_id)}
        else:
            for m in get_complex_components(entity_id):
                out |= _matching_leaves(m)
    elif any(s in labels for s in ("EntitySet", "DefinedSet", "CandidateSet")):
        if entity_id in modifier_isoform_set_ids():
            out = {str(entity_id)}
        else:
            for m in get_set_members(entity_id):
                out |= _matching_leaves(m)
    else:
        out = {str(entity_id)}

    result = frozenset(out or {str(entity_id)})
    _matching_leaves_cache[entity_id] = result
    return result


def _map_annotated_entity_to_nodes(entity_id: str, member_set: Set[str]) -> Set[str]:
    """Map one reaction-annotated input/output entity to its emission node(s).

    This is where "a complex is a single node, split only by its internal sets"
    is enforced — at *emission* time, using the reaction's real annotated
    entities (unambiguous), not the content-addressed matching hashes.

    * simple entity / simple complex → the entity's own stId (one bundled node)
    * complex-that-contains-a-set → the specific set-VARIANT node selected by
      this virtual reaction, named ``{complex}::variant::{sorted members}``.
      The variant is chosen by matching its members against ``member_set`` (the
      terminal members this VR actually resolved to), so we pick the right
      alternative rather than emitting all of them.
    * bare EntitySet → the terminal member(s) present in this VR (sets expand)
    """
    from src.neo4j_connector import get_labels
    labels = get_labels(entity_id)

    if "Complex" in labels:
        if not _complex_contains_entity_set(entity_id):
            return {str(entity_id)}  # simple complex → single bundled node
        # Strict complex-as-node (LNG_COMPLEX_AS_NODE): a Complex is ONE node =
        # its plain stId even when it contains an internal EntitySet. This makes
        # the produced-occurrence node id match the catalyst/regulator node id
        # (all plain stId), so a complex produced by one reaction and
        # catalysing/regulating another unifies instead of siloing into
        # disconnected ::variant:: nodes. See plan luminous-percolating-llama.
        if env_flag("LNG_COMPLEX_AS_NODE"):
            return {str(entity_id)}
        # Set-variant node: OUTERMOST complex stId + a FLAT sorted list of the
        # variant's FULL terminal membership. We enumerate the complex's true
        # variants (each with complete membership) and pick the one this VR
        # selected — the variant whose leaves are all present in member_set
        # (largest such, to prefer the fullest match). Enumerating true variants
        # (rather than intersecting all-possible-leaves with member_set) avoids
        # emitting spurious partial variants missing a subunit. Id is kept flat
        # so the parent is always ``id.split("::variant::")[0]``.
        variant_leafsets = _complex_variant_leafsets(entity_id)
        if entity_id in _variant_capped:
            # Over the variant cap (issue #40): opaque bundle, named by stId.
            return {str(entity_id)}
        subset = [ls for ls in variant_leafsets if ls <= member_set]
        if subset:
            chosen = max(subset, key=len)
        else:
            chosen = max(variant_leafsets, key=lambda ls: len(ls & member_set),
                         default=frozenset())
            if not (chosen & member_set):
                return {str(entity_id)}  # no fit → fall back to plain complex
        return {f"{entity_id}::variant::{'_'.join(sorted(chosen))}"}

    if any(lbl in labels for lbl in ("EntitySet", "DefinedSet", "CandidateSet")):
        if entity_id in modifier_isoform_set_ids():
            return {str(entity_id)}
        # Expand the set to the member SPECIES this VR resolved to. Intersect
        # against the set's members at *matching* granularity (_matching_leaves),
        # NOT get_terminal_components: the latter collapses modified species down
        # to their base reference protein (e.g. p-ERK R-HSA-109844 -> ERK
        # R-HSA-109842), while the matching layer keeps the modified form, so the
        # intersection came up empty and the set fell back to a bare, producer-less
        # node. Aligning the two granularities lets the set expand to its members
        # (sets should never survive as nodes — see docs/DESIGN_DECISIONS.md).
        if not env_flag("LNG_SET_EXPAND"):
            # Old behavior (leaf-granularity intersection) for A/B comparison.
            present = member_set & get_terminal_components(entity_id)
        else:
            present = member_set & _matching_leaves(entity_id)
        return present if present else {str(entity_id)}

    return {str(entity_id)}  # simple entity (protein / small molecule / …)


# vr_uid -> {input set stId -> {"alts": {member stId -> leaf node ids},
# "stoich": curated coefficient}}: set inputs whose alternatives the variant cap
# bundled (specs/036, LNG_CAP_POOLS). Filled by _resolve_vr_entities.
_vr_input_pools: Dict[str, Dict[str, dict]] = {}


def _resolve_vr_entities(
    reaction_id_map: pd.DataFrame,
    uid_index: Dict[str, tuple]
) -> Dict[str, tuple]:
    """Resolve each virtual reaction's inputs/outputs to emission NODES.

    A node is a bundled complex (or set-variant of one), a bare-set member, or a
    free simple entity — NOT the complex's individual member proteins. The
    matching layer (content hashes) is used only to learn which terminal members
    this VR selected; the node *identities* come from the reaction's real
    annotated entities via :func:`_map_annotated_entity_to_nodes`, which keeps
    parent-complex provenance unambiguous (content hashes collide across
    complexes with identical member content).

    Caches the resolution so Phase 2 and Phase 3 don't re-resolve.

    Returns:
        Dict mapping vr_uid -> (input_node_ids, output_node_ids,
                                input_stoich_map, output_stoich_map)
    """
    from src.neo4j_connector import (
        get_reaction_input_output_ids,
        get_reaction_io_stoichiometry,
    )

    annotated_cache: Dict[tuple, Set[str]] = {}
    stoich_cache: Dict[tuple, Dict[str, int]] = {}

    def _annotated(reaction_id: str, io: str) -> Set[str]:
        key = (reaction_id, io)
        if key not in annotated_cache:
            annotated_cache[key] = set(get_reaction_input_output_ids(reaction_id, io))
        return annotated_cache[key]

    def _annotated_stoich(reaction_id: str, io: str) -> Dict[str, int]:
        key = (reaction_id, io)
        if key not in stoich_cache:
            stoich_cache[key] = get_reaction_io_stoichiometry(reaction_id, io)
        return stoich_cache[key]

    cap_pools = env_flag("LNG_CAP_POOLS")

    def _resolve_io(reaction_id: str, io: str, members: Set[str]) -> tuple:
        # Node identity comes from the reaction's annotated entities; the
        # curated stoichiometry is carried per annotated entity and attached to
        # every node that entity maps to (e.g. each expanded set member inherits
        # the set's coefficient). If two annotated entities map to the same node
        # their coefficients sum. Absent curation, the coefficient defaults to 1.
        by_entity = _annotated_stoich(reaction_id, io)
        node_ids: Set[str] = set()
        node_stoich: Dict[str, int] = {}
        mapped_by: Dict[str, Set[str]] = {}
        for e in _annotated(reaction_id, io):
            s = by_entity.get(str(e), 1)
            mapped = _map_annotated_entity_to_nodes(str(e), members)
            mapped_by[str(e)] = set(mapped)
            for n in mapped:
                node_ids.add(n)
                node_stoich[n] = node_stoich.get(n, 0) + s
        # deltasignal specs/036: the variant cap (issue #40) merges every
        # alternative of every set into ONE variant, so each alternative's
        # leaves became separate REQUIRED inputs (RAF's scaffold binding: 8
        # alternative scaffolds, all required at once). Only for a reaction the
        # cap actually bundled (CAPPED_IDS; an uncapped copy that chose one
        # complex alternative also resolves to several leaves -- its subunits --
        # and those ARE co-required), group each set input's leaves by the
        # member (alternative) they belong to. With >= 2 alternatives present
        # the set is a pool: each alternative is an AND unit of its leaves, the
        # pool ORs the alternatives, and the reaction reads the pool once.
        # A leaf another annotated input also maps to stays a direct input.
        pools: Dict[str, dict] = {}
        if cap_pools and io == "input" and str(reaction_id) in CAPPED_IDS:
            from src.neo4j_connector import get_labels, get_set_members
            for e, mapped in mapped_by.items():
                if len(mapped) < 2 or e in modifier_isoform_set_ids():
                    continue
                if not any(x in (get_labels(e) or []) for x in ("EntitySet", "DefinedSet", "CandidateSet")):
                    continue
                elsewhere = set().union(*(v for k, v in mapped_by.items() if k != e))
                alts: Dict[str, Set[str]] = {}
                for mem in sorted(get_set_members(e) or []):
                    lv = (mapped & _matching_leaves(str(mem))) - elsewhere
                    if lv:
                        alts[str(mem)] = lv
                if len(alts) >= 2:
                    pools[e] = {"alts": alts, "stoich": by_entity.get(e, 1)}
        return list(node_ids), node_stoich, pools

    _vr_input_pools.clear()   # one pathway per call; the dict is module state
    vr_entities: Dict[str, tuple] = {}
    for _, row in reaction_id_map.iterrows():
        vr_uid = row["uid"]
        reaction_id = str(row["reactome_id"])
        input_members = set(_resolve_to_terminal_reactome_ids(uid_index, row["input_hash"]))
        output_members = set(_resolve_to_terminal_reactome_ids(uid_index, row["output_hash"]))

        input_ids, input_stoich, input_pools = _resolve_io(reaction_id, "input", input_members)
        output_ids, output_stoich, _ = _resolve_io(reaction_id, "output", output_members)
        if input_pools:
            _vr_input_pools[vr_uid] = input_pools

        vr_entities[vr_uid] = (
            input_ids, output_ids,
            input_stoich, output_stoich,
        )
    return vr_entities


def _decompose_regulator_entity(
    entity_id: str,
    variant_decomposition: bool = False,
    bundle_complex: bool = False,
) -> List[tuple]:
    """Decompose a catalyst/regulator entity to (terminal_id, stoichiometry) pairs.

    Two decomposition modes:

    **subunit decomposition** (default, used for catalysts and positive
    regulators): Complex with EntitySet → cartesian over members down to
    terminal proteins; simple Complex returned intact; EntitySet → flat
    alternatives. Each terminal subunit becomes its own edge — biologically
    appropriate for catalysts where every subunit of the holoenzyme is
    required (AND).

    **variant decomposition** (``variant_decomposition=True``, used for
    negative regulators): Complex with EntitySet → one entity per cartesian
    variant of the EntitySet expansion, but the complex itself is preserved
    (NOT broken into individual proteins). A bare EntitySet expands to its
    member alternatives. This is what you want for inhibitors, because:
    the inhibitor complex acts as a single biological unit; breaking it
    into individual proteins (HSP90, CDC37, etc.) would make those
    bystander proteins act as standalone inhibitors, which spuriously
    crushes downstream signal whenever unrelated reactions produce them.

    Ubiquitin sets are treated as atomic in both modes to avoid
    combinatorial explosion. AND/OR semantics for the resulting edges are
    decided by ``append_regulators`` based on pos_neg, not by within-entity
    decomposition shape.
    """
    from src.neo4j_connector import get_labels, get_complex_components, get_set_members

    # A specs/046 variant key is one node: the copy already chose its members.
    # So is a pool reference from a capped reaction (wired by _wire_variant_pool_refs).
    if ("::variant::" in entity_id and "=" in entity_id) or entity_id.endswith("::pool"):
        return [(entity_id, 1)]
    labels = get_labels(entity_id)

    if "Complex" in labels:
        # bundle_complex: a catalyst/regulator complex is ONE node regardless of
        # internal sets — no subunit shatter (shared-protein hubs) and no
        # cartesian set-variant expansion (edge blow-up). This is the strict
        # complex-as-node treatment; only genuine top-level "one-of" sets below
        # still expand into OR alternatives.
        if bundle_complex or not _complex_contains_entity_set(entity_id):
            return [(entity_id, 1)]
        if variant_decomposition:
            return _expand_complex_variants(entity_id)
        components = get_complex_components(entity_id)  # Dict[str, int]
        result = []
        for member_id, stoich in components.items():
            for mid, sub_stoich in _decompose_regulator_entity(
                member_id, variant_decomposition=variant_decomposition,
                bundle_complex=bundle_complex,
            ):
                result.append((mid, stoich * sub_stoich))
        return result if result else [(entity_id, 1)]

    if "EntitySet" in labels or "DefinedSet" in labels or "CandidateSet" in labels:
        if entity_id in modifier_isoform_set_ids():
            return [(entity_id, 1)]
        members = get_set_members(entity_id)
        result = []
        for member_id in members:
            result.extend(
                _decompose_regulator_entity(
                    member_id, variant_decomposition=variant_decomposition,
                    bundle_complex=bundle_complex,
                )
            )
        return result if result else [(entity_id, 1)]

    return [(entity_id, 1)]


def _expand_complex_variants(complex_id: str) -> List[tuple]:
    """Expand a Complex-with-EntitySet into its cartesian-product variants.

    Each variant is itself a complex (same proteins, one specific choice
    per internal EntitySet), kept as a single biological entity. Returns
    [(variant_id, 1), ...] where each variant_id is a deterministic
    synthetic ID of the form ``{parent_stid}::variant::{sorted_member_ids}``.
    The synthetic ID is content-addressed: the same combination of leaf
    members under the same parent complex always produces the same ID, so
    cross-pathway references to "the same variant" are consistent.

    For a simple Complex (no EntitySet inside) the input is returned
    unchanged — caller already short-circuits on this case, but we
    re-check here for safety.
    """
    import itertools
    from src.neo4j_connector import get_labels, get_complex_components, get_set_members

    if not _complex_contains_entity_set(complex_id):
        return [(complex_id, 1)]

    components = get_complex_components(complex_id)
    if not components:
        return [(complex_id, 1)]

    # For each component, collect the list of identities it can take in a
    # single variant. A simple member contributes [member_id]; an internal
    # EntitySet contributes [alt_1, alt_2, ...]; a nested Complex (rare)
    # contributes its own variant IDs.
    per_component_choices: List[List[str]] = []
    for member_id, _stoich in components.items():
        labels = get_labels(member_id)
        if "Complex" in labels:
            sub_variants = _expand_complex_variants(member_id)
            per_component_choices.append([vid for vid, _ in sub_variants])
        elif (
            ("EntitySet" in labels or "DefinedSet" in labels or "CandidateSet" in labels)
            and member_id not in modifier_isoform_set_ids()
        ):
            alts: List[str] = []
            for set_member in get_set_members(member_id):
                set_member_labels = get_labels(set_member)
                if (
                    "Complex" in set_member_labels
                    and _complex_contains_entity_set(set_member)
                ):
                    alts.extend(vid for vid, _ in _expand_complex_variants(set_member))
                else:
                    alts.append(set_member)
            per_component_choices.append(alts if alts else [member_id])
        else:
            per_component_choices.append([member_id])

    cartesian_size = 1
    for choices in per_component_choices:
        cartesian_size *= max(1, len(choices))
    if MAX_VARIANTS > 0 and cartesian_size > MAX_VARIANTS:
        # Too many inhibitor-complex variants (issue #40): bundle into one
        # opaque node rather than materializing the product. Without this a
        # negative-regulator complex with large internal EntitySets fans out
        # into hundreds of thousands of variant nodes, each wired to every
        # reaction it inhibits (RAF/MAP kinase: 4.76M regulator edges from
        # ~144k variant nodes). Mirrors the input/output caps.
        logger.warning(
            f"variant cap hit for regulator complex {complex_id}: "
            f"{cartesian_size} variants > {MAX_VARIANTS}; bundling into one node"
        )
        return [(complex_id, 1)]

    variants: List[tuple] = []
    seen_variant_ids: set = set()
    for combo in itertools.product(*per_component_choices):
        combo_sorted = sorted(combo)
        variant_id = f"{complex_id}::variant::{'_'.join(combo_sorted)}"
        if variant_id in seen_variant_ids:
            continue
        seen_variant_ids.add(variant_id)
        variants.append((variant_id, 1))

    return variants if variants else [(complex_id, 1)]


# Offline seed for the cofactor set. Every id here was verified against
# Release97; the list this replaced had SIX of thirteen wrong, which is why
# the live set is now derived rather than typed:
#
#   R-ALL-29438 was commented "PPi" and is GTP     <- still a cofactor
#   R-ALL-29360 was commented "ADP variant" and is NAD+  <- still a cofactor
#   R-ALL-29390 was commented "Pi variant" and is PXLP (pyridoxal 5'-phosphate)
#   R-ALL-217093 / R-ALL-110114 / R-ALL-29986 do not exist in Release97 at all
#
# Note the distinction, which an earlier version of this seed got wrong: a
# WRONG COMMENT is not a wrong ENTRY. GTP and NAD+ are both in
# `_COFACTOR_CHEBI`, so dropping them because their labels were wrong would
# make the offline path exclude FEWER real cofactors than the list it replaced.
# Only PXLP was a genuine false positive; the three absent ids were inert.
#
# Used only when Neo4j is unreachable. `get_cofactor_species()` derives the
# real set by ChEBI identity against the connected release — 253 species at
# Release97, every compartment variant included.
_COFACTOR_STIDS_SEED: frozenset = frozenset({
    "R-ALL-113592",  # ATP [cytosol]
    "R-ALL-29358",   # ATP [nucleoplasm]
    "R-ALL-113582",  # ADP [nucleoplasm]
    "R-ALL-29370",   # ADP [cytosol]
    "R-ALL-29356",   # H2O [cytosol]
    "R-ALL-29372",   # Pi [cytosol]
    "R-ALL-73473",   # NADH [cytosol]
    "R-ALL-29438",   # GTP [cytosol]   (was mis-commented "PPi")
    "R-ALL-29360",   # NAD+ [cytosol]  (was mis-commented "ADP variant")
})

_cofactor_stids_cache: Optional[frozenset] = None


def _cofactor_stids() -> frozenset:
    """Stable ids treated as metabolic cofactors, derived from the release.

    A cofactor is too shared for a depletion edge, a handoff leaf match or a
    diagram bridge to mean anything — every reaction in a pathway touches ATP.
    Deriving the set keeps it honest across releases; the hardcoded seed is
    only a fallback for when Neo4j is unavailable, and it is deliberately
    minimal rather than a stale snapshot.
    """
    global _cofactor_stids_cache
    if _cofactor_stids_cache is not None:
        return _cofactor_stids_cache
    try:
        from src.neo4j_connector import get_cofactor_species
        derived = frozenset(e["stable_id"] for e in get_cofactor_species())
    except Exception:
        # Deliberately NOT cached. Memoising the failure would let one
        # transient connection reset on pathway 1 silently build pathways
        # 2..N with 9 cofactors instead of 253 — while `export_cofactors`
        # queries Neo4j separately, succeeds, and ships a cofactors.csv
        # listing all 253 beside a network built without them. Retrying per
        # call is cheap next to a whole catalog built wrong.
        logger.warning(
            "Could not derive the cofactor set from Neo4j; using the offline "
            "seed for THIS call only. Depletion edges, handoff leaves and "
            "diagram bridges will treat fewer species as cofactors than they "
            "should. Networks built now are not comparable with ones built "
            "while the database was reachable."
        )
        return _COFACTOR_STIDS_SEED
    if not derived:
        logger.warning("Neo4j returned no cofactor species; using the offline seed.")
        return _COFACTOR_STIDS_SEED
    _cofactor_stids_cache = derived
    return _cofactor_stids_cache

# Ubiquitin entity stIds (human + cross-species variants). A reaction that
# takes one of these as INPUT is a ubiquitination reaction (Ub is consumed
# and attached to a target protein). Reactions whose OUTPUT is Ub are
# deubiquitinations (we don't emit depletion for those).
_UBIQUITIN_STIDS: frozenset = frozenset({
    "R-HSA-68524",   # Ub [nucleoplasm]
    "R-HSA-113595",  # Ub [cytosol]
    "R-HSA-9660007", # Ub [lysosomal lumen]
})


# Species that must never carry a diagram bridge. A bridge says "this
# producer feeds that consumer", which is meaningless for a shared cofactor or
# free ubiquitin: every reaction in a pathway touches ATP, so bridging on it
# couples reactions that have no causal relationship. `_node_leaves` already
# subtracts these on the handoff path; the bridge path's comment claimed the
# caller excluded cofactor hubs, but nothing did. Curators sometimes draw a
# single shared Ub glyph, which is how two glyphs became 134 of S Phase's 158
# bridges. See issue #61.
def _bridge_excluded_stids() -> frozenset:
    """Species a diagram bridge must never be drawn across.

    A function rather than a module constant because the cofactor half is
    derived from the connected release; binding it at import time would freeze
    whatever the seed happened to be.
    """
    return _cofactor_stids() | _UBIQUITIN_STIDS


def _emit_variant_pool(base: str, member_uuids, pathway_logic_network_data: List[Dict[str, Any]],
                       reactome_id_to_uuid: Dict[str, str], pool_cache: Dict[tuple, str]) -> str:
    """One node standing for ``base`` as a whole, fed by the given nodes of its
    variants (deltasignal specs/046 decision D5).

    The members arrive as OR inputs (``variant_pool`` edges), so the solver
    combines them by its OR rule, ``mean``: the same answer as reading each
    variant in its own reaction copy and OR-ing the copies. The node id is
    ``<base>::pool``, which no readout or gene resolves to, so readout and
    perturbation resolution are unchanged. One pool per (base, member set) per
    pathway."""
    key = (base, frozenset(member_uuids))
    pool = pool_cache.get(key)
    if pool is None:
        pool = str(uuid.uuid4())
        pool_cache[key] = pool
        reactome_id_to_uuid[pool] = f"{base}::pool"
        for m in sorted(member_uuids):
            pathway_logic_network_data.append({
                "source_id": m, "target_id": pool, "pos_neg": "pos",
                "and_or": "or", "edge_type": "variant_pool", "stoichiometry": 1,
            })
    return pool


def _wire_variant_pool_refs(pathway_logic_network_data: List[Dict[str, Any]],
                            reactome_id_to_uuid: Dict[str, str]) -> None:
    """Feed every ``<stId>::pool`` node a capped reaction reads (specs/046 D6)
    from the node each variant's own copy would have read, so the pool's OR
    equals expanding (D5). The variants are enumerated from the entity, not
    looked up by id prefix: a bare set's variant key is its chosen MEMBER's
    key, which carries no ``<stId>::variant::`` prefix (vn5: RPL10/RPL22/RPL5
    in ROBO resolved to no node at all, because the pooled set's members
    appeared nowhere else). For each key: the nodes some reaction produces;
    else the key's existing nodes; else a new root node for the key, which is
    exactly what the expanded copy would have registered. An entity with more
    variants than the cap falls back to the nodes that exist (counted)."""
    from src import variant_keys as vk
    produced = {e["target_id"] for e in pathway_logic_network_data if e.get("edge_type") == "output"}
    fed = {e["target_id"] for e in pathway_logic_network_data if e.get("edge_type") == "variant_pool"}
    by_key: Dict[str, List[str]] = {}
    refs: List[Tuple[str, str]] = []
    for node_uuid, sid in list(reactome_id_to_uuid.items()):
        if sid.endswith("::pool"):
            if node_uuid not in fed:
                refs.append((node_uuid, sid[:-len("::pool")]))
            continue
        by_key.setdefault(sid, []).append(node_uuid)
    cap = vk._max_variants()
    n_edges = n_new = n_over = 0
    for pool_uuid, base in sorted(refs):
        keys = sorted({vk.vkey(base, sig) for sig in
                       vk.reaction_choices([base], limit=(cap + 1) if cap > 0 else None)})
        if cap > 0 and len(keys) > cap:
            # Too many variants to enumerate: read the variant nodes that exist.
            # A bare set's variants are its MEMBERS' keys (a member's own stId
            # or its variant key), never "<set>::variant::..." (review of vn6:
            # RAS GEFs, 645 variants, was a pool with no input at all).
            n_over += 1
            owners = {base} | (set(vk.flat_members(base)) if vk.is_set(base) else set())
            keys = sorted(k for k in by_key
                          if k != base and not k.endswith("::pool")
                          and vk.variant_parts(k)[0] in owners)
            if not keys and vk.is_set(base):
                # none exists: one root per member, by its plain stId
                keys = sorted(set(vk.flat_members(base)))
        members: List[str] = []
        for key in keys:
            nodes = by_key.get(key, [])
            made = sorted(u for u in nodes if u in produced)
            if made or nodes:
                members.extend(made or sorted(nodes))
            else:
                root = str(uuid.uuid4())
                reactome_id_to_uuid[root] = key
                by_key[key] = [root]
                members.append(root)
                n_new += 1
        for m in members:
            pathway_logic_network_data.append({
                "source_id": m, "target_id": pool_uuid, "pos_neg": "pos",
                "and_or": "or", "edge_type": "variant_pool", "stoichiometry": 1,
            })
            n_edges += 1
    if refs:
        logger.info(f"Variant nodes: {len(refs)} pool references wired by {n_edges} "
                    f"variant_pool edges; {n_new} variant root nodes created; "
                    f"{n_over} entities over the cap read existing nodes only")


def _wire_capped_outputs(pathway_logic_network_data: List[Dict[str, Any]],
                         reactome_id_to_uuid: Dict[str, str],
                         following_by_reaction: Optional[Dict[str, Set[str]]] = None,
                         vr_to_reaction: Optional[Dict[str, str]] = None) -> None:
    """A reaction past every D6 step is ONE copy writing its outputs by plain
    stable id, while consumers read the outputs' variant keys, so nothing fed
    them (vn5 RAF: R-HSA-5672980 -> R-HSA-5672701, 34 experimental cases cut).
    Feed each existing node of the output's variant keys from the plain output
    by a ``variant_split`` OR edge: every variant reads the one copy, which is
    what the expanded copies would each have produced. A plain node is such an
    output exactly when it is produced and the entity has variant slots.

    Only variant nodes nothing else produces are fed, and only where a
    consumer is a curated following reaction of the producer (identity across
    connected pairs, decision D1). Feeding every node of every key diluted
    already-produced nodes and reached unrelated occurrences of a member
    protein (review of vn6: 14 such edges, one onto a 33-producer node)."""
    from src import variant_keys as vk
    produced = {e["target_id"] for e in pathway_logic_network_data if e.get("edge_type") == "output"}
    producer_rx: Dict[str, Set[str]] = {}
    consumer_rx: Dict[str, Set[str]] = {}
    vr_to_reaction = vr_to_reaction or {}
    for e in pathway_logic_network_data:
        et = e.get("edge_type")
        if et == "output":
            rx = e.get("edge_reaction_id") or vr_to_reaction.get(str(e["source_id"]), "")
            producer_rx.setdefault(e["target_id"], set()).add(str(rx))
        elif et in ("input", "catalyst", "regulator"):
            rx = e.get("edge_reaction_id") or vr_to_reaction.get(str(e["target_id"]), "")
            consumer_rx.setdefault(e["source_id"], set()).add(str(rx))
    following_by_reaction = following_by_reaction or {}
    by_key: Dict[str, List[str]] = {}
    for node_uuid, sid in reactome_id_to_uuid.items():
        by_key.setdefault(sid, []).append(node_uuid)
    cap = vk._max_variants()
    n_out = n_edges = 0
    for sid in sorted(by_key):
        if "::" in sid:
            continue
        plain = [u for u in by_key[sid] if u in produced]
        if not plain:
            continue
        try:
            if not (vk.is_set(sid) or (vk.is_complex(sid) and not vk.is_capped(sid) and vk.own_slots(sid))):
                continue
        except Exception:
            continue
        keys = {vk.vkey(sid, sig) for sig in vk.reaction_choices([sid], limit=(cap + 1) if cap > 0 else None)}
        candidates = sorted(u for k in keys if k != sid for u in by_key.get(k, []) if u not in produced)
        made = False
        for src in sorted(plain):
            follows = set().union(*[following_by_reaction.get(r, set()) for r in producer_rx.get(src, ())]) \
                if producer_rx.get(src) else set()
            targets = [t for t in candidates if consumer_rx.get(t, set()) & follows]
            made = made or bool(targets)
            for t in targets:
                pathway_logic_network_data.append({
                    "source_id": src, "target_id": t, "pos_neg": "pos",
                    "and_or": "or", "edge_type": "variant_split", "stoichiometry": 1,
                })
                n_edges += 1
        n_out += made
    if n_out:
        logger.info(f"Variant nodes: {n_out} capped plain outputs feed their variants "
                    f"by {n_edges} variant_split edges")


def _pool_variant_depleters(pathway_logic_network_data: List[Dict[str, Any]], start: int,
                            reactome_id_to_uuid: Dict[str, str]) -> None:
    """Replace depletion edges that reach ONE target from several variants of
    ONE depleter entity with a single edge from a pool of those variants.

    Depletion runs from a reaction's catalyst to its substrate node, and that
    node is shared by every copy of the reaction. Once a catalyst set is
    expanded, each copy's catalyst variant depleted the shared substrate on its
    own, and the solver multiplies depletions: an n-variant catalyst acted n
    times. Traced in TP53 (specs/046 research): TP53 produced at 2.05x read
    2.05 / 1.87^2 = 0.59 under two variants of R-HSA-6804885, which turned 49
    correct AKT1-knockout calls into wrong ones. The variants are alternative
    forms of one catalyst, so its activity is their OR."""
    tail = pathway_logic_network_data[start:]

    def base_of(e: Dict[str, Any]) -> str:
        # the curated catalyst it came from; else the id's parent stId
        return e.get("_origin") or \
            reactome_id_to_uuid.get(e["source_id"], e["source_id"]).split("::variant::")[0]

    groups: Dict[tuple, List[str]] = {}
    for e in tail:
        if e.get("edge_type") == "depletion":
            groups.setdefault((e["target_id"], base_of(e)), []).append(e["source_id"])
    pooled = {k: v for k, v in groups.items() if len(set(v)) > 1}
    kept = [e for e in tail if not (
        e.get("edge_type") == "depletion" and (e["target_id"], base_of(e)) in pooled)]
    for e in kept:
        e.pop("_origin", None)
    del pathway_logic_network_data[start:]
    pathway_logic_network_data.extend(kept)
    if not pooled:
        return
    cache: Dict[tuple, str] = {}
    for (target, base), sources in sorted(pooled.items()):
        pool = _emit_variant_pool(base, set(sources), pathway_logic_network_data,
                                  reactome_id_to_uuid, cache)
        pathway_logic_network_data.append({
            "source_id": pool, "target_id": target, "pos_neg": "neg",
            "and_or": "and", "edge_type": "depletion", "stoichiometry": 1.0,
        })
    logger.info(f"Variant nodes: {len(pooled)} depletion targets read a pool of "
                f"{sum(len(set(v)) for v in pooled.values())} catalyst variants")


def _ub_substrates(in_leaves: List[Tuple[Optional[str], Optional[List[str]]]],
                   output_genes: Set[str], output_leaves: Set[str],
                   ligase_leaves: Set[str]) -> Tuple[Set[str], Set[str]]:
    """A ubiquitination's substrate: the input leaves whose gene also appears
    in the output (the modified form), as (genes, leaf stIds).

    deltasignal specs/089: a leaf of the ligase (``ligase_leaves``) is not the
    substrate when its own stId is also an output leaf, i.e. it leaves the
    reaction unmodified. Without this, SCF(Skp2):Cks1 drained its own free
    CKS1B. A ligase that is itself modified (autoubiquitination: Ub-BRAP has
    another stId) stays a substrate, and so do the substrate's partners
    (EGFR and GRB2 under CBL, specs/078)."""
    subst_stids: Set[str] = set()
    subst_genes: Set[str] = set()
    if not output_genes:
        return subst_genes, subst_stids
    for leaf_stid, leaf_genes in in_leaves:
        if not leaf_stid or not leaf_genes:
            continue
        if leaf_stid in ligase_leaves and leaf_stid in output_leaves:
            continue
        common = output_genes & set(leaf_genes)
        if common:
            subst_stids.add(leaf_stid)
            subst_genes.update(common)
    return subst_genes, subst_stids


def _ub_ligase_leaves(rstids: List[str]) -> Dict[str, Set[str]]:
    """The ligase's leaf stIds in each ubiquitination (deltasignal specs/089):
    the leaves of its catalyst activity's curated ``activeUnit``; or, where no
    activeUnit is curated, the leaves of an output entity that is also a direct
    component of an input complex (the ligase released unchanged, as
    CUL1:SKP1:SKP2:CKS1B from R-HSA-1363331)."""
    from src.neo4j_connector import get_graph
    leaf = ("OPTIONAL MATCH (x)-[:hasComponent|hasMember|hasCandidate*0..3]->(l:PhysicalEntity) "
            "RETURN id AS rxn, l.stId AS leaf_stid")
    au_rows = get_graph().run(
        "UNWIND $ids AS id "
        "MATCH (:ReactionLikeEvent {stId: id})-[:catalystActivity]->(:CatalystActivity)-[:activeUnit]->(x) "
        + leaf, ids=rstids).data()
    out: Dict[str, Set[str]] = {}
    for r in au_rows:
        if r["leaf_stid"]:
            out.setdefault(r["rxn"], set()).add(r["leaf_stid"])
    rest = [r for r in rstids if r not in out]
    if rest:
        rel_rows = get_graph().run(
            "UNWIND $ids AS id "
            "MATCH (rx:ReactionLikeEvent {stId: id})-[:output]->(x)<-[:hasComponent]-(:Complex)<-[:input]-(rx) "
            + leaf, ids=rest).data()
        for r in rel_rows:
            if r["leaf_stid"]:
                out.setdefault(r["rxn"], set()).add(r["leaf_stid"])
    return out


def _emit_substrate_depletion_edges(
    pathway_logic_network_data: List[Dict[str, Any]],
    reactome_id_to_uuid: Dict[str, str],
    catalyst_map: pd.DataFrame,
) -> None:
    """Emit catalyst→input "depletion" edges for PHOSPHATASE reactions only.

    The biology to capture: when a catalyst REMOVES its substrate from the
    available pool, the substrate's level should respond to the catalyst's
    activity. PTEN dephosphorylates PIP3 → PTEN-KO needs to BOOST PIP3 in
    the propagator (de-repression via divide-form H on the depletion edge).

    SELECTION CRITERION: the reaction's OUTPUTS include Pi (R-ALL-29372).
    Cleanly identifies dephosphorylation reactions (PTEN, PTPN12, PHLPP,
    PP1, PP2A, etc.) without name heuristics. The free substrate is the
    direct input, so catalyst→input depletion targets the right node.

    NOTE: ubiquitin-ligase reactions look superficially similar but
    Reactome models them more precisely — the "MDM2 ubiquitinates TP53"
    reaction takes the ASSEMBLED `p-MDM2:MDM4:TP53` complex as input, not
    free TP53. So a catalyst→input depletion edge points MDM2 → complex,
    not MDM2 → TP53, and the heuristic doesn't help (empirically -0.5pp
    on the experimental benchmark). Capturing ubiquitin-driven depletion
    would require modeling the multi-step bind→ubiquitinate→degrade chain.

    The deltasignal solver applies divide-form inhibition to depletion edges
    specifically (DS_DEPLETION_H_MAX caps the de-repression boost, default
    10). Regular regulator edges stay on devspec (no false boost).

    Cofactor inputs (ATP/ADP/H2O/Pi/etc.) are excluded.
    """
    # Build reaction_uuid → list of input edges + list of catalyst edges
    # + list of output edges (to detect phosphatases by Pi output).
    by_target_inputs: Dict[str, List[str]] = {}
    by_target_catalysts: Dict[str, List[str]] = {}
    by_source_outputs: Dict[str, List[str]] = {}  # reaction_uuid → output stids
    PI_STID = "R-ALL-29372"  # inorganic phosphate
    for edge in pathway_logic_network_data:
        if edge.get("pos_neg") != "pos":
            continue
        et = edge.get("edge_type", "")
        if et == "input":
            by_target_inputs.setdefault(edge["target_id"], []).append(edge["source_id"])
        elif et == "catalyst":
            by_target_catalysts.setdefault(edge["target_id"], []).append(edge["source_id"])
        elif et == "output":
            # source is the reaction, target is the output entity
            by_source_outputs.setdefault(edge["source_id"], []).append(edge["target_id"])

    # Identify phosphatase reactions: those whose outputs include Pi (R-ALL-29372).
    phosphatase_rxn_uuids = set()
    for rxn_uuid, output_uuids in by_source_outputs.items():
        output_stids = {reactome_id_to_uuid.get(u, "") for u in output_uuids}
        if PI_STID in output_stids:
            phosphatase_rxn_uuids.add(rxn_uuid)

    # Identify ubiquitin-ligase reactions TOPOLOGICALLY: those that take
    # ubiquitin (Ub) as an INPUT. Reactome models ubiquitination by
    # consuming free Ub and producing a ubiquitinated form of the target,
    # so this is a clean structural signal (no display-name string matching
    # required). For each such reaction we then identify the SUBSTRATE by
    # gene-level matching between input-complex members and output members:
    # the protein appearing in both (by referenceEntity gene) is the one
    # being modified, and its free-form network nodes are the correct
    # depletion targets — NOT the assembled complex that appears as the
    # literal reaction input.

    # Collect all Reactome reaction ids in this pathway from catalyst_map
    # (each catalyst row has a reaction_id and reaction_uuid).
    rxn_uuid_to_rstid: Dict[str, str] = {}
    if not catalyst_map.empty:
        for _, row in catalyst_map.iterrows():
            ru = str(row["reaction_uuid"]); rs = str(row["reaction_id"])
            if ru and rs:
                rxn_uuid_to_rstid[ru] = rs
    unique_rstids = list({rs for rs in rxn_uuid_to_rstid.values() if rs})

    # For each candidate reaction, ask neo4j: is Ub an input? Then collect
    # input/output protein gene names (decomposing complexes/sets to leaves).
    # Returns reaction_stid → (set of substrate genes, set of input-protein stids).
    ubiquitin_subst_by_rstid: Dict[str, Tuple[Set[str], Set[str]]] = {}
    if unique_rstids:
        from src.neo4j_connector import get_graph
        try:
            # Reactions with any Ub stId as input
            ub_rows = get_graph().run(
                "UNWIND $ids AS id "
                "MATCH (rle:ReactionLikeEvent {stId: id})-[:input]->(ub:PhysicalEntity) "
                "WHERE ub.stId IN $ub_stids RETURN DISTINCT id AS rxn",
                ids=unique_rstids,
                ub_stids=list(_UBIQUITIN_STIDS),
            ).data()
            ubiq_rstids = [r["rxn"] for r in ub_rows]
            # For each ubiquitination reaction, gather input-leaf proteins
            # (decomposed through hasComponent/hasMember/hasCandidate) and
            # their referenceEntity genes; do the same for outputs.
            in_rows = get_graph().run(
                "UNWIND $ids AS id "
                "MATCH (rle:ReactionLikeEvent {stId: id})-[:input]->(inp:PhysicalEntity) "
                "WHERE NOT inp.stId IN $ub_stids "
                "OPTIONAL MATCH (inp)-[:hasComponent|hasMember|hasCandidate*0..3]->(leaf:PhysicalEntity) "
                "OPTIONAL MATCH (leaf)-[:referenceEntity]->(re:ReferenceEntity) "
                "RETURN id AS rxn, leaf.stId AS leaf_stid, re.geneName AS genes",
                ids=ubiq_rstids,
                ub_stids=list(_UBIQUITIN_STIDS),
            ).data() if ubiq_rstids else []
            out_rows = get_graph().run(
                "UNWIND $ids AS id "
                "MATCH (rle:ReactionLikeEvent {stId: id})-[:output]->(o:PhysicalEntity) "
                "WHERE NOT o.stId IN $ub_stids "
                "OPTIONAL MATCH (o)-[:hasComponent|hasMember|hasCandidate*0..3]->(leaf:PhysicalEntity) "
                "OPTIONAL MATCH (leaf)-[:referenceEntity]->(re:ReferenceEntity) "
                "RETURN id AS rxn, leaf.stId AS leaf_stid, re.geneName AS genes",
                ids=ubiq_rstids,
                ub_stids=list(_UBIQUITIN_STIDS),
            ).data() if ubiq_rstids else []
            # deltasignal specs/089: the ligase's own leaves, which a
            # ubiquitination carries through rather than modifies.
            ligase_by_rxn = _ub_ligase_leaves(ubiq_rstids) \
                if ubiq_rstids and env_flag("LNG_UB_LIGASE_UNIT") else {}
            in_by_rxn: Dict[str, List[Tuple[Optional[str], Optional[List[str]]]]] = {}
            for r in in_rows:
                in_by_rxn.setdefault(r["rxn"], []).append((r["leaf_stid"], r["genes"]))
            out_by_rxn: Dict[str, Set[str]] = {}
            out_leaves_by_rxn: Dict[str, Set[str]] = {}
            for r in out_rows:
                if r.get("leaf_stid"):
                    out_leaves_by_rxn.setdefault(r["rxn"], set()).add(r["leaf_stid"])
                g = r["genes"]
                if g:
                    for gn in g:
                        out_by_rxn.setdefault(r["rxn"], set()).add(gn)
            for rxn in ubiq_rstids:
                subst_genes, subst_stids = _ub_substrates(
                    in_by_rxn.get(rxn, []), out_by_rxn.get(rxn, set()),
                    out_leaves_by_rxn.get(rxn, set()), ligase_by_rxn.get(rxn, set()))
                if subst_stids:
                    ubiquitin_subst_by_rstid[rxn] = (subst_genes, subst_stids)
        except Exception as exc:
            # Raise: carrying on dropped every ubiquitin depletion edge from
            # logic_network.csv with only a warning (code review 2026-10-02).
            logger.error(f"Ubiquitin topology lookup failed: {exc}")
            raise

    # Build network stid → list of UUIDs index from pathway_logic_network_data,
    # so we can target the substrate's NETWORK NODES (not just the leaf
    # protein stId, which may not be a direct node).
    stid_to_uuids_in_net: Dict[str, List[str]] = {}
    seen_uuids: Set[str] = set()
    for edge in pathway_logic_network_data:
        for uid in (edge.get("source_id"), edge.get("target_id")):
            if not uid or uid in seen_uuids: continue
            seen_uuids.add(uid)
            sid = reactome_id_to_uuid.get(uid, "")
            if sid:
                stid_to_uuids_in_net.setdefault(sid, []).append(uid)

    # LNG_SET_POOL (specs/033): a pooled set catalyst depletes through its pool
    # node, but the "a catalyst does not deplete itself" guards below compare
    # stIds, and the pool's stId is the SET's. Without this a pool would deplete
    # its own member (an E3-ligase set containing the substrate gene), closing a
    # member -> pool -| member cycle the unpooled network did not have (review).
    pool_members: Dict[str, Tuple[Set[str], Set[str]]] = {}
    for edge in pathway_logic_network_data:
        if edge.get("edge_type") == "set_member":
            uu, ss = pool_members.setdefault(edge["target_id"], (set(), set()))
            uu.add(edge["source_id"])
            ss.add(reactome_id_to_uuid.get(edge["source_id"], ""))

    def _pool_contains(cat_uuid: str, uid: str, sid: str) -> bool:
        uu, ss = pool_members.get(cat_uuid, (set(), set()))
        return uid in uu or (bool(sid) and sid in ss)

    # Emit depletion edges. For phosphatase reactions: catalyst → input
    # (free substrate IS the input). For ubiquitin reactions: catalyst →
    # all network UUIDs of the substrate protein stId (free form, not the
    # complex that's the literal reaction input).
    seen_edges: set = set()
    n_emitted_phos = 0
    n_emitted_ub = 0
    first_depletion = len(pathway_logic_network_data)
    # specs/046: which curated catalyst each (reaction copy, catalyst node)
    # came from, so the variants of ONE catalyst are pooled even when, as for
    # a bare set, their ids share no prefix (review of vn6: 6 DUSP members of
    # one set each depleted the MAPK3 dimer).
    origin_of: Dict[Tuple[str, str], str] = {}
    if env_flag("LNG_VARIANT_NODES") and "participant" in catalyst_map.columns:
        for _, row in catalyst_map.iterrows():
            origin_of[(str(row["reaction_uuid"]), str(row["entity_id"]))] = str(row["participant"])

    def _origin(rxn_uuid: str, cat_uuid: str) -> Dict[str, str]:
        o = origin_of.get((rxn_uuid, reactome_id_to_uuid.get(cat_uuid, "")))
        return {"_origin": o} if o else {}
    # Phosphatase pass — existing behavior.
    for rxn_uuid in phosphatase_rxn_uuids:
        catalyst_uuids = by_target_catalysts.get(rxn_uuid, [])
        inputs = by_target_inputs.get(rxn_uuid, [])
        if not catalyst_uuids or not inputs:
            continue
        # specs/036: a capped input set arrives as a pool; deplete its members,
        # which is where the substrate's own nodes are (as before pooling).
        expanded: List[str] = []
        for inp in inputs:
            expanded.extend(sorted(pool_members[inp][0]) if inp in pool_members else [inp])
        inputs = expanded
        for cat_uuid in catalyst_uuids:
            cat_stid = reactome_id_to_uuid.get(cat_uuid, "")
            for inp_uuid in inputs:
                if cat_uuid == inp_uuid:
                    continue
                inp_stid = reactome_id_to_uuid.get(inp_uuid, "")
                if inp_stid == cat_stid and inp_stid:
                    continue  # same biological entity at different positions
                if _pool_contains(cat_uuid, inp_uuid, inp_stid):
                    continue  # a pooled set catalyst does not deplete its own member
                if inp_stid in _cofactor_stids():
                    continue
                key = (cat_uuid, inp_uuid)
                if key in seen_edges:
                    continue
                seen_edges.add(key)
                pathway_logic_network_data.append({
                    "source_id": cat_uuid,
                    "target_id": inp_uuid,
                    "pos_neg": "neg",
                    "and_or": "and",
                    "edge_type": "depletion",
                    "stoichiometry": 1.0,
                    **_origin(rxn_uuid, cat_uuid),
                })
                n_emitted_phos += 1

    # Ubiquitin pass — emit catalyst → free-substrate-UUIDs depletion edges.
    # For each VR uuid corresponding to a ubiquitin reaction, get its
    # catalysts, then for each substrate stid, look up all network UUIDs of
    # that substrate (free TP53 nodes, not the assembled complex) and emit.
    for ru, rs in rxn_uuid_to_rstid.items():
        info = ubiquitin_subst_by_rstid.get(rs)
        if info is None:
            continue
        _, subst_stids = info
        catalyst_uuids = by_target_catalysts.get(ru, [])
        if not catalyst_uuids:
            continue
        for cat_uuid in catalyst_uuids:
            cat_stid = reactome_id_to_uuid.get(cat_uuid, "")
            for subst_stid in subst_stids:
                if subst_stid == cat_stid: continue
                if _pool_contains(cat_uuid, "", subst_stid): continue
                if subst_stid in _cofactor_stids(): continue
                target_uuids = stid_to_uuids_in_net.get(subst_stid, [])
                for tgt_uuid in target_uuids:
                    if tgt_uuid == cat_uuid: continue
                    if _pool_contains(cat_uuid, tgt_uuid, ""): continue
                    key = (cat_uuid, tgt_uuid)
                    if key in seen_edges: continue
                    seen_edges.add(key)
                    pathway_logic_network_data.append({
                        "source_id": cat_uuid,
                        "target_id": tgt_uuid,
                        "pos_neg": "neg",
                        "and_or": "and",
                        "edge_type": "depletion",
                        "stoichiometry": 1.0,
                        **_origin(ru, cat_uuid),
                    })
                    n_emitted_ub += 1
    if env_flag("LNG_VARIANT_NODES"):
        _pool_variant_depleters(pathway_logic_network_data, first_depletion,
                                reactome_id_to_uuid)
    logger.info(
        f"Emitted {n_emitted_phos + n_emitted_ub} substrate-depletion edges "
        f"({len(phosphatase_rxn_uuids)} phosphatase reactions, "
        f"{len(ubiquitin_subst_by_rstid)} ubiquitin-ligase reactions with "
        f"identified substrate; topology-based)"
    )


_handoff_leaf_cache: Dict[str, frozenset] = {}


def _node_leaves(node_id: str) -> frozenset:
    """Non-cofactor terminal leaf stIds contained in a node id.

    variant node → the leaves encoded after ``::variant::``; simple complex →
    its terminal components; anything else → itself. Cofactors and ubiquitin are
    excluded so they can't act as spurious connectivity carriers.
    """
    if node_id in _handoff_leaf_cache:
        return _handoff_leaf_cache[node_id]
    if node_id.endswith("::pool"):
        _handoff_leaf_cache[node_id] = _node_leaves(node_id[:-len("::pool")])
        return _handoff_leaf_cache[node_id]
    if "::variant::" in node_id:
        from src.variant_keys import variant_parts, variant_leaves
        if "=" in node_id:     # specs/046 key: members may be complexes
            s = {m for m in variant_leaves(node_id) if m.startswith("R-")}
        else:
            s = {m for m in variant_parts(node_id)[1] if m.startswith("R-")}
    else:
        try:
            from src.neo4j_connector import get_labels
            s = set(get_terminal_components(node_id)) if "Complex" in get_labels(node_id) else {node_id}
        except Exception:
            s = {node_id}
    leaves = frozenset(s - _cofactor_stids() - _UBIQUITIN_STIDS)
    _handoff_leaf_cache[node_id] = leaves
    return leaves


def _emit_precedingevent_handoff_edges(
    pathway_logic_network_data: List[Dict[str, Any]],
    reaction_connections: pd.DataFrame,
    reactome_to_vr: Dict[str, List[str]],
    vr_entities: Dict[str, tuple],
    entity_uuid_registry: Dict[tuple, str],
) -> None:
    """Restore curator-intended connectivity dropped by complex bundling.

    A ``precedingEvent`` is the curator asserting that at least one entity flows
    from the preceding reaction to the following one. The generator realizes that
    only when the two reactions share a *whole* entity. But a molecule is often
    handed off as a *component* — bound in a complex on one side, free/other-
    complex on the other — so bundling makes them different nodes and the link is
    lost. This is NOT a heuristic: the ``precedingEvent`` edge is in Neo4j.

    The rule: for each precedingEvent pair, do nothing if the reactions are
    ALREADY connected by a shared whole entity (the curator's asserted entity is
    represented). Only when they share no whole entity — yet the curator says
    they're connected — add ONE bridge, between the output/input nodes that share
    the most non-cofactor components (the most likely real carrier). "Skip already-
    connected pairs" + "one bridge per gap" keeps this bounded by the number of
    precedingEvent gaps (hundreds), not the variant×variant blow-up.
    """
    # Carrier specificity: a leaf that appears in many nodes is a promiscuous
    # subunit (e.g. RBL2, a pocket protein in many complexes). Bridging on such a
    # hub spreads a perturbation to readouts it doesn't affect (false positives).
    # Count how many distinct nodes each leaf appears in; only leaves appearing
    # in <= HUB_MAX nodes are allowed to act as the transferred carrier.
    HUB_MAX = _int_env("LNG_HANDOFF_HUB_MAX", "3")
    leaf_nodes: Dict[str, set] = {}
    all_node_ids: Set[str] = set()
    for (ins_, outs_, _si, _so) in vr_entities.values():
        all_node_ids.update(ins_); all_node_ids.update(outs_)
    for nid in all_node_ids:
        for lf in _node_leaves(nid):
            leaf_nodes.setdefault(lf, set()).add(nid)
    specific = {lf for lf, ns in leaf_nodes.items() if len(ns) <= HUB_MAX}

    existing = {(e["source_id"], e["target_id"]) for e in pathway_logic_network_data}
    seen: Set[tuple] = set()
    n = 0
    for _, conn in reaction_connections.iterrows():
        pre = conn.get("preceding_reaction_id"); fol = conn.get("following_reaction_id")
        if pd.isna(pre) or pd.isna(fol):
            continue
        # Gather (node_id, uuid) for the preceding reaction's outputs and the
        # following reaction's inputs, across all their virtual reactions.
        outs = []
        for p_vr in reactome_to_vr.get(pre, []):
            for on in vr_entities.get(p_vr, ([], [], {}, {}))[1]:
                u = entity_uuid_registry.get((on, p_vr, "output"))
                if u:
                    outs.append((on, u))
        ins = []
        for f_vr in reactome_to_vr.get(fol, []):
            for inn in vr_entities.get(f_vr, ([], [], {}, {}))[0]:
                u = entity_uuid_registry.get((inn, f_vr, "input"))
                if u:
                    ins.append((inn, u))
        if not outs or not ins:
            continue
        # Already connected? (whole-entity match -> Phase 2 gave a shared UUID)
        if {u for _, u in outs} & {u for _, u in ins}:
            continue
        # Otherwise bridge the single best output/input node pair, scored by the
        # number of shared SPECIFIC (non-hub) carrier components. A pair sharing
        # only hub subunits scores 0 and is not bridged.
        best = None; best_n = 0
        for on, ou in outs:
            lon = _node_leaves(on) & specific
            if not lon:
                continue
            for inn, iu in ins:
                if ou == iu:
                    continue
                sh = len(lon & _node_leaves(inn))
                if sh > best_n:
                    best_n = sh; best = (ou, iu)
        if best and best_n > 0 and best[0] != best[1] and best not in existing and best not in seen:
            seen.add(best)
            pathway_logic_network_data.append({
                "source_id": best[0],
                "target_id": best[1],
                "pos_neg": "pos",
                "and_or": "or",
                "edge_type": "handoff",
                "stoichiometry": 1,
                "edge_reaction_id": None,
            })
            n += 1
    logger.info(
        f"Emitted {n} precedingEvent hand-off edges "
        f"(one bridge per otherwise-disconnected precedingEvent gap)"
    )


def _emit_diagram_set_member_edges(
    pathway_logic_network_data: List[Dict[str, Any]],
    reactome_id_to_uuid: Dict[str, str],
    set_member_pairs: Optional[Set[Tuple[str, str]]],
) -> int:
    """Connect a specific complex to the generic one the DIAGRAM says it realises.

    Curators sometimes draw a realisation relationship between two entities
    that Reactome stores with no containment between them — a generic complex
    holding a DefinedSet component, and the specific complexes that instantiate
    it. `SMAD7:SMURF2` -> `SMAD7:SMURF/NEDD4L` is the worked example. Without
    this the two are unconnected nodes and a perturbation of the specific form
    never reaches the generic one.

    Direction is member -> set: more of the specific means more of the generic
    pool. `or` because any member realises it, so the edge never imposes
    AND-completeness on the target.

    OFF BY DEFAULT, and the reason is worth stating. The target already carries
    `and` assembly edges to every constituent protein, and DeltaSignal combines
    an AND cluster with an OR cluster as `max(and, or)`, so a DECREASE arriving
    on this edge is discarded while an increase is not: measured on TGF-beta,
    driving the members down leaves the generic at 1.0, driving them up reaches
    80.0. An edge that propagates one direction only is worse than no edge,
    because it looks like it works. Enable together with DS_OR_COMBINE=gate,
    never alone.

    Both endpoints must already be nodes. A link whose other end is absent
    means the entity participates in no curated reaction here, and inventing a
    node for it is a much larger change (issue #41).
    """
    if not set_member_pairs:
        return 0
    by_stid: Dict[str, List[str]] = {}
    for node_uuid, stid in reactome_id_to_uuid.items():
        by_stid.setdefault(str(stid), []).append(str(node_uuid))
    seen = {(e["source_id"], e["target_id"]) for e in pathway_logic_network_data}

    # ONE edge per stable-id pair, not the cartesian product of occurrences.
    # Positional decomposition gives an entity many uuids, so all-pairs turns
    # two curated relationships into 48 edges in EPH-Ephrin alone — the same
    # blow-up that made the all-pairs silo bridge unusable. Connect the
    # best-connected occurrence on each side, which is where follow-on signal
    # has somewhere to go.
    degree: Dict[str, int] = {}
    for e in pathway_logic_network_data:
        degree[e["source_id"]] = degree.get(e["source_id"], 0) + 1
        degree[e["target_id"]] = degree.get(e["target_id"], 0) + 1

    # Ties are common (several occurrences each with degree 1) and a uuid4 is
    # regenerated every run, so breaking ties on the uuid STRING would attach
    # the edge to a different occurrence run to run — defeating the
    # reproducibility the pinned PYTHONHASHSEED exists to give. Break on
    # insertion order instead, which follows the deterministic build.
    ordinal = {u: i for i, u in enumerate(reactome_id_to_uuid)}

    emitted = 0
    for member_stid, set_stid in sorted(set_member_pairs):
        srcs = by_stid.get(member_stid, [])
        tgts = by_stid.get(set_stid, [])
        if not srcs or not tgts:
            continue
        src = max(srcs, key=lambda u: (degree.get(u, 0), -ordinal.get(u, 0)))
        tgt = max(tgts, key=lambda u: (degree.get(u, 0), -ordinal.get(u, 0)))
        if src == tgt or (src, tgt) in seen:
            continue
        seen.add((src, tgt))
        pathway_logic_network_data.append({
            "source_id": src,
            "target_id": tgt,
            "pos_neg": "pos",
            "and_or": "or",
            "edge_type": "diagram_set_member",
            "stoichiometry": 1,
        })
        emitted += 1
    return emitted


def _emit_composition_edges(
    pathway_logic_network_data: List[Dict[str, Any]],
    reactome_id_to_uuid: Dict[str, str],
) -> None:
    """Emit ``composition`` edges: complex node -> node of a complex that CONTAINS it.

    Reactome joins some entities by composition alone. Cytosolic ISGF3 is
    consumed by no reaction; it is a component of ISGF3:KPNA1, which is a
    component of ISGF3:KPNA1:KPNB1, and only then does translocation appear. A
    curator crosses that in their head. A reaction-only network cannot, and the
    result on Interferon alpha/beta is that the live ISGF3 node's only outgoing
    edges are four dissociation sinks: the entire nuclear branch is severed at
    one node, and IFNAR2 or JAK1 knockouts reach none of the ISGF3 targets.

    This is NOT the leaf-subunit bridge that lost four times (-15pp; silo
    bridges -73/-77). Those reconnected a released SUBUNIT to its functional
    node, whose fan-out is ~112: a broadcast. This connects a COMPLEX to the
    complexes it sits inside, and a complex sits inside few complexes
    (measured median 1, max 2). Two hops, because an intermediate complex may
    exist only as a set member and have no node (ISGF3:KPNA1 has none).

    Simulated at uuid level before this was written: severed curator routes
    392 -> 43 in Interferon, 462 -> 165 in Mitotic G1 (specs/016 in
    deltasignal). Reachability is necessary, not sufficient -- the held-out A/B
    decides it, on ONE catalog via DS_SKIP_EDGE_TYPES=composition.

    Off by default (LNG_COMPOSITION_EDGES=1 enables). Dissociation sinks are
    never sources: they are readout handles, not species that flow.
    """
    from collections import defaultdict
    from src.neo4j_connector import get_labels, get_containing_complexes

    sink_uuids: Set[str] = set()
    existing: Set[tuple] = set()
    for e in pathway_logic_network_data:
        s_, t_ = str(e.get("source_id")), str(e.get("target_id"))
        existing.add((s_, t_))
        if e.get("edge_type") == "dissociation":
            sink_uuids.add(t_)

    base_to_uuids: Dict[str, List[str]] = defaultdict(list)
    for u, stid in reactome_id_to_uuid.items():
        if u in sink_uuids or not str(stid).startswith("R-"):
            continue
        base_to_uuids[str(stid).split("::variant::")[0]].append(str(u))

    n_edges = 0
    fan: List[int] = []
    for base, uuids in base_to_uuids.items():
        try:
            labels = get_labels(base)
        except (IndexError, KeyError):
            # unknown stId (get_labels does .data()[0]); a connection error must
            # NOT be swallowed here -- it would silently drop this complex's
            # edges while the next lookup aborts the pathway anyway.
            labels = []
        if "Complex" not in labels:
            continue
        containers = get_containing_complexes(base, 2)
        targets = [(y, uy) for y in containers for uy in base_to_uuids.get(y, [])]
        if not targets:
            continue
        fan.append(len({y for y, _ in targets}))
        for ux in uuids:
            for _y, uy in targets:
                if ux == uy or (ux, uy) in existing:
                    continue
                existing.add((ux, uy))
                pathway_logic_network_data.append({
                    "source_id": ux,
                    "target_id": uy,
                    "pos_neg": "pos",
                    "and_or": "and",
                    "edge_type": "composition",
                    "stoichiometry": 1,
                })
                n_edges += 1
    if fan:
        fan_sorted = sorted(fan)
        logger.info(
            f"Composition edges: {n_edges} edges from {len(fan)} complexes; "
            f"containing-complex fan-out median {fan_sorted[len(fan_sorted)//2]}, max {fan_sorted[-1]}"
        )
    else:
        logger.info("Composition edges: none (no complex node sits inside another complex node here)")


def _emit_boundary_decomposition_edges(
    pathway_logic_network_data: List[Dict[str, Any]],
    reactome_id_to_uuid: Dict[str, str],
) -> None:
    n_before = len(pathway_logic_network_data)
    try:
        _emit_boundary_decomposition_edges_inner(pathway_logic_network_data, reactome_id_to_uuid)
    finally:
        # Every edge this pass adds is derived from structure, not curated:
        # tag it so the export can keep it out of logic_network.csv.
        for e in pathway_logic_network_data[n_before:]:
            e["_boundary"] = True


def _emit_boundary_decomposition_edges_inner(
    pathway_logic_network_data: List[Dict[str, Any]],
    reactome_id_to_uuid: Dict[str, str],
) -> None:
    """Expose the members of every root-input and terminal-output complex.

    Under LNG_BOUNDARY_HIERARCHY=1 (the default since deltasignal specs/030) the
    ROOT side is decomposed one hasComponent level at a time (see below); the
    TERMINAL side is still flat. A produced species that the hierarchy joins
    to a root keeps the dissociation sinks it was given as a terminal: they are
    redundant readouts, harmless.

    Boundary membership is decided **positionally, per network occurrence** —
    not by a global stId set difference. A node is a *root input* if it is a
    source but never a target (no reaction produces it); a *terminal output* if
    it is a target but never a source (no reaction consumes it). The same
    complex stId can appear at several positions: the occurrences that are root
    inputs get decomposed, the occurrence sitting intermediate between two
    reactions is left intact — exactly as a real species should be.

    (The previous implementation used ``all_input_eids - all_output_eids`` over
    the whole pathway, which removed a complex's stId entirely the moment it was
    produced *anywhere*, leaving its genuine root-input occurrences undecomposed.
    Curator perturbations target individual proteins, so those proteins must be
    addressable wherever they enter or leave the pathway.)

    The two boundary directions produce deliberately OPPOSITE kinds of node:

    * **Assembly** (root input): for complex C with members {A, B, ...} emit
      ``A → C``, ``B → C`` (``edge_type='assembly'``). Members are *shared*
      upstream perturbation handles — a member reuses any UUID it already has in
      the network (else one freshly-minted UUID shared across occurrences). So a
      complex appearing as a root input at 15 positions gives member A one node
      with 15 assembly edges; knocking out A then propagates into all of them
      (the complex requires A — a real forward dependency).

    * **Dissociation** (terminal output): for complex C emit ``C → A``, ``C → B``
      (``edge_type='dissociation'``) where each member is a FRESH, SEPARATE
      readout node — one per (terminal-complex occurrence, member), carrying the
      member's stId, value inherited from the complex, and with NO outgoing
      edges. These are downstream *sinks*, NOT shared with the member's
      functional/assembly node. A terminal output is by definition consumed by
      nothing, so its members carry no forward signal; sharing them with the
      functional protein would (wrongly) inject the complex's activity into every
      other reaction that protein touches. Keeping them separate lets you measure
      how affected each member is *at that location* (read the sink; aggregate
      across a member's sinks for an overall figure) without any cross-talk.
    """
    variant_nodes = env_flag("LNG_VARIANT_NODES")
    from src.neo4j_connector import get_labels

    # Positional roots / terminals from the current edge list, IGNORING
    # depletion edges.
    #
    # A root is "produced by no reaction in this pathway", which is what makes
    # it a boundary complex worth decomposing into subunits. A depletion edge is
    # not production: it is our own modelling inference, catalyst -> consumed
    # input, emitted earlier in this same function. Counting it as an incoming
    # edge makes a boundary complex look produced, so it silently loses its
    # assembly decomposition and a knockout of one of its subunits stops
    # reaching it.
    #
    # Found by extending phosphatase detection to non-cytosolic compartments:
    # three MAPK dimers in R-HSA-450294 (p-MAPK1/3/7 -> dimer) lost their
    # assembly edges purely because a new depletion edge landed on them. The
    # same thing already happens wherever a cytosolic depletion edge lands on a
    # boundary complex, so this is a pre-existing bug, not one the compartment
    # change introduced.
    sources: Set[str] = set()
    targets: Set[str] = set()
    for edge in pathway_logic_network_data:
        if edge.get("edge_type") == "depletion":
            continue
        sources.add(edge["source_id"])
        targets.add(edge["target_id"])
    root_uuids = sources - targets       # produced by no reaction in this pathway
    terminal_uuids = targets - sources   # consumed by no reaction in this pathway

    # stId → existing UUID, so a member reuses the node it already has elsewhere
    # (free protein, regulator, catalyst) rather than becoming a disconnected dup.
    # A root complex's subunit leaf is a boundary INPUT. Reusing an existing
    # node for it is right whenever that node is NOT downstream of the root
    # complex: a free protein that is itself a root, a catalyst, a regulator,
    # or a copy produced by an unrelated reaction (that last case is a real
    # feed-forward link Reactome joins only by hasComponent -- severing it cost
    # Mitotic G1 28 cases). Reusing a node the root complex can REACH welds a
    # cycle Neo4j never had: root complex -> reactions -> ... -> produced
    # protein -> (assembly) -> root complex. On the v97 catalog 1,994 of the
    # 2,077 cycle-carrying assembly edges were exactly that shape; removing them
    # takes TP53's strongly connected component from 836 nodes to 56 and DSB's
    # from 1,127 to ~290 (deltasignal specs/018). Reachability is computed over
    # every edge emitted so far (bridges and depletion edges included).
    #
    # This is unconditional. The LNG_BOUNDARY_LEAF_REUSE escape hatch that
    # restored the welding behaviour was removed once the question it existed
    # to ask was answered (held-out +173, p<1e-4).
    #
    # SCOPE OF THE RULE, stated precisely: a leaf is refused if the root
    # complex can reach it *at the moment that leaf is chosen*. `_succ` is a
    # snapshot taken before the loop and is NOT updated as this function
    # appends its own assembly edges, so a later root complex can still be
    # handed a leaf that became reachable through an edge emitted for an
    # earlier one. That residual weld is a real pre-existing bug -- it exists
    # identically on both sides of the flag removal -- and it is tracked
    # separately rather than fixed here, because fixing it changes emitted
    # networks and would invalidate the measurement this rule rests on.
    from collections import defaultdict
    _reject_removed_env()
    _succ: Dict[str, List[str]] = defaultdict(list)
    for e in pathway_logic_network_data:
        _succ[str(e.get("source_id"))].append(str(e.get("target_id")))
    _reach_cache: Dict[str, Set[str]] = {}
    def _downstream_of(root_uuid: str) -> Set[str]:
        if root_uuid not in _reach_cache:
            seen: Set[str] = set(); stack = [root_uuid]
            while stack:
                u = stack.pop()
                for v in _succ.get(u, ()):
                    if v not in seen:
                        seen.add(v); stack.append(v)
            _reach_cache[root_uuid] = seen
        return _reach_cache[root_uuid]
    # stId -> every existing node carrying it, in registry order (deterministic)
    stid_to_existing_uuids: Dict[str, List[str]] = defaultdict(list)
    for existing_uuid, stid in reactome_id_to_uuid.items():
        stid_to_existing_uuids[stid].append(existing_uuid)
    leaf_uuid_registry: Dict[str, str] = {}

    def _leaf_uuid(leaf_stid: str, root_uuid: str) -> str:
        candidates = stid_to_existing_uuids.get(leaf_stid, [])
        downstream = _downstream_of(root_uuid)
        for cand in candidates:
            if cand not in downstream:
                return cand
        if leaf_stid not in leaf_uuid_registry:
            leaf_uuid_registry[leaf_stid] = str(uuid.uuid4())
            reactome_id_to_uuid[leaf_uuid_registry[leaf_stid]] = leaf_stid
        return leaf_uuid_registry[leaf_stid]

    def _is_complex(entity_id: str) -> bool:
        # Synthetic variant IDs (from negative-regulator variant decomposition)
        # are not in Neo4j and shouldn't be further decomposed at the boundary.
        # Tolerate any other unknown stIds too (e.g., entities added by other
        # synthetic emissions) — if the lookup fails, assume it's not a complex
        # and skip decomposition rather than crashing.
        if entity_id.endswith("::pool"):
            return False    # specs/046: a pool is fed by its variants, never decomposed
        if "::variant::" in entity_id:
            # specs/046 variant keys of complexes are decomposed through the
            # members their copy chose; legacy variant ids are not.
            from src.variant_keys import is_variant_key, variant_parts
            if not is_variant_key(entity_id):
                return False
            entity_id = variant_parts(entity_id)[0]
        if variant_nodes:
            # Under variant nodes, catalyst and regulator members bring in
            # entities the pathway's cache prefetch never covered, and the
            # connector's primed caches report those as unlabelled leaves
            # (PIP3: KIT complex R-HSA-205310 became a leaf, so KIT had no
            # root). Read structure directly (specs/046).
            from src.variant_keys import is_complex as _vk_is_complex
            return _vk_is_complex(entity_id)
        try:
            return "Complex" in get_labels(entity_id)
        except IndexError:
            return False

    def _components_of(entity_id: str):
        from src.variant_keys import _components, is_variant_key, variant_components
        if is_variant_key(entity_id):
            return variant_components(entity_id)
        if variant_nodes:
            return _components(entity_id)
        return get_complex_components(entity_id) or {}

    def _leaves_of(entity_id: str):
        from src.variant_keys import is_variant_key, terminal_components, variant_leaves
        if is_variant_key(entity_id):
            return variant_leaves(entity_id)
        if variant_nodes:
            return terminal_components(entity_id)
        return get_terminal_components(entity_id)

    # Boundary expansion emits SYNTHETIC causal edges from a structural fact:
    # assembly (leaf -> root complex, so a subunit can be perturbed) and
    # dissociation (terminal complex -> a freshly minted readout sink, so a
    # subunit can be read). Together they are 23.3% of every edge in the
    # catalog, and dropping them at solve time measured +205 cases on the
    # held-out curator split.
    #
    # A consumer does not need them to reach a subunit: nodes.csv carries
    # member_leaves, so a gene already resolves to every node containing it,
    # and containment.csv ships the same fact keyed by stable id. The edges are
    # a second, causal encoding of something already available structurally.
    #
    # Default ON pending the measurement that decides it.
    boundary_expansion = env_flag("LNG_BOUNDARY_EXPANSION")
    # LNG_BOUNDARY_HIERARCHY=1 (deltasignal specs/030): decompose a root complex
    # ONE hasComponent level at a time instead of straight to its base leaves.
    # A component that already exists as a node -- e.g. ISGF3 [cytosol], which
    # the pathway produces -- is joined to the complex and not descended into;
    # a nested complex that does not exist (ISGF3:KPNA1) is BUILT as a node and
    # decomposed in turn; everything else falls back to its terminal leaves as
    # before. Flat decomposition skipped every intermediate complex, so a
    # species the pathway produces never reached the root complex that
    # contains it: Reactome has no ISGF3 + KPNA1 + KPNB1 binding reaction, the
    # root ISGF3:KPNA1:KPNB1 is translocated to the nucleus, and every IFN
    # alpha/beta perturbation upstream of ISGF3 was severed there (200 held-out
    # cases). The downstream-reuse rule (specs/018) applies unchanged.
    hierarchy = env_flag("LNG_BOUNDARY_HIERARCHY")   # default since deltasignal specs/030 (held-out +197, re-measured)
    from src.neo4j_connector import get_complex_components, get_set_members
    nested_registry: Dict[tuple, str] = {}
    seen_edges: Set[tuple] = set()
    assembly_count = 0
    nested_built = 0

    # A ROOT copy (the one the benchmark's root-pinning protocol perturbs) is
    # preferred over a produced copy of the same species. Joining the first
    # eligible copy linked PDGF A/B heterodimer to a produced PDGFB copy while
    # the pinned root copy fed only the processing reaction, so a PDGFB
    # knockdown never reached the complex. "Root" is `targets` above: produced
    # by no reaction of the pathway, depletion not counting as production. A
    # live in-degree (review of PR #97) also counted the joins this function
    # emits, so a root complex stopped being a root once it had been
    # decomposed and the choice followed stid sort order; and it counted
    # depletion edges, which root detection deliberately ignores.
    def _existing_upstream(comp_stid: str, root_uuid: str):
        downstream = _downstream_of(root_uuid)
        ok = [c for c in stid_to_existing_uuids.get(comp_stid, [])
              if c not in downstream and c != root_uuid]
        if not ok:
            return None
        roots = [c for c in ok if c not in targets]
        return (roots or ok)[0]

    def _emit(src: str, dst: str, kind: str = "assembly") -> None:
        nonlocal assembly_count
        if (src, dst) in seen_edges:
            return
        seen_edges.add((src, dst))
        pathway_logic_network_data.append({
            "source_id": src, "target_id": dst, "pos_neg": "pos",
            "and_or": "or" if kind == "set_member" else "and",
            "edge_type": kind, "stoichiometry": 1,
        })
        assembly_count += 1
        if hierarchy:
            # Keep the downstream test current: without this, two joins that
            # each pass against the pre-loop snapshot can close a cycle
            # together (review of PR #97: a 162-node SCC in DSB Repair).
            _succ[src].append(dst)
            _reach_cache.clear()

    def _decompose_hier(container_uuid: str, container_stid: str, root_uuid: str, depth: int) -> None:
        nonlocal nested_built
        for comp in sorted(_components_of(container_stid)):
            existing = _existing_upstream(comp, root_uuid)
            if existing is not None:
                _emit(existing, container_uuid)          # a species the network already has
            elif _is_complex(comp) and depth < 6:
                # Built once PER ROOT: its inputs are chosen against that root's
                # downstream set, so a copy built for another root may join a
                # node that is not valid here, or miss one that is.
                key = (root_uuid, comp)
                if key not in nested_registry:
                    nested_registry[key] = str(uuid.uuid4())
                    reactome_id_to_uuid[nested_registry[key]] = comp
                    nested_built += 1
                    _decompose_hier(nested_registry[key], comp, root_uuid, depth + 1)
                _emit(nested_registry[key], container_uuid)
            elif _is_set(comp) and depth < 6:
                _emit(_set_node(comp, root_uuid, depth), container_uuid)
            else:
                for leaf in sorted(_leaves_of(comp)):
                    _emit(_existing_upstream(leaf, root_uuid) or _leaf_uuid(leaf, root_uuid), container_uuid)

    # A SET component is "any one of its members" (LNG code review F7,
    # deltasignal specs/044). It used to be flattened into its members, each a
    # required AND input of the complex, so losing one alternative removed the
    # complex. It is now one node, fed by its members over `set_member` (OR)
    # edges, and that node is the complex's input. The consumer's set-pool rule
    # (deltasignal specs/033) decides how members combine. Members are built
    # the way components are: a node the network already has, a nested complex,
    # a nested set, or a leaf. Modifier-isoform sets stay atomic, as before.
    def _set_node(set_stid: str, root_uuid: str, depth: int) -> str:
        nonlocal nested_built
        key = (root_uuid, set_stid)
        if key in nested_registry:
            return nested_registry[key]
        set_uuid = nested_registry[key] = str(uuid.uuid4())
        reactome_id_to_uuid[set_uuid] = set_stid
        nested_built += 1
        if variant_nodes:
            from src.variant_keys import _members as _vk_members
            _set_members = _vk_members(set_stid)
        else:
            _set_members = sorted(get_set_members(set_stid) or {})
        for m in _set_members:
            existing = _existing_upstream(m, root_uuid)
            if existing is not None:
                _emit(existing, set_uuid, "set_member")
            elif _is_complex(m) and depth < 5:
                mkey = (root_uuid, m)
                if mkey not in nested_registry:
                    nested_registry[mkey] = str(uuid.uuid4())
                    reactome_id_to_uuid[nested_registry[mkey]] = m
                    nested_built += 1
                    _decompose_hier(nested_registry[mkey], m, root_uuid, depth + 2)
                _emit(nested_registry[mkey], set_uuid, "set_member")
            elif _is_set(m) and depth < 5:
                _emit(_set_node(m, root_uuid, depth + 1), set_uuid, "set_member")
            else:
                for leaf in sorted(get_terminal_components(m)):
                    _emit(_existing_upstream(leaf, root_uuid) or _leaf_uuid(leaf, root_uuid),
                          set_uuid, "set_member")
        return set_uuid

    def _is_set(entity_id: str) -> bool:
        if ("::variant::" in entity_id or entity_id.endswith("::pool")
                or entity_id in modifier_isoform_set_ids()):
            return False
        if variant_nodes:
            from src.variant_keys import is_set as _vk_is_set
            return _vk_is_set(entity_id)
        try:
            labels = get_labels(entity_id)
        except IndexError:
            return False
        return any(t in labels for t in ("EntitySet", "DefinedSet", "CandidateSet", "OpenSet"))

    # Deterministic order under the hierarchy: with the downstream test now
    # updated as edges are emitted, which of two jointly cycle-closing joins
    # survives depends on order, and set order of uuid4 strings is not stable.
    # Copies of one stid are ordered by insertion, NOT by uuid string: a uuid4
    # is new every run, so a string tiebreak picked a different copy run to
    # run (review of PR #97; _emit_diagram_set_member_edges has the same rule).
    _ordinal = {u: i for i, u in enumerate(reactome_id_to_uuid)}
    root_order = (sorted(root_uuids, key=lambda u: (reactome_id_to_uuid.get(u) or "",
                                                    _ordinal.get(u, len(_ordinal))))
                  if hierarchy else root_uuids)
    for complex_uuid in (root_order if boundary_expansion else ()):
        stid = reactome_id_to_uuid.get(complex_uuid) or ""
        if not stid or not _is_complex(stid):
            continue
        if hierarchy:
            _decompose_hier(complex_uuid, stid, complex_uuid, 0)
            continue
        leaves = _leaves_of(stid)
        if leaves == {str(stid)}:  # nothing below the complex to expose
            continue
        for leaf in leaves:
            leaf_uuid = _leaf_uuid(leaf, complex_uuid)
            if (leaf_uuid, complex_uuid) in seen_edges:
                continue
            seen_edges.add((leaf_uuid, complex_uuid))
            pathway_logic_network_data.append({
                "source_id": leaf_uuid,
                "target_id": complex_uuid,
                "pos_neg": "pos",
                "and_or": "and",
                "edge_type": "assembly",
                "stoichiometry": 1,
            })
            assembly_count += 1

    dissociation_count = 0
    for complex_uuid in (terminal_uuids if boundary_expansion else ()):
        stid = reactome_id_to_uuid.get(complex_uuid) or ""
        if not stid or not _is_complex(stid):
            continue
        leaves = _leaves_of(stid)
        if leaves == {str(stid)}:
            continue
        for leaf in leaves:
            # Fresh per-occurrence readout sink — NOT _leaf_uuid (which would
            # share the member's functional node and re-introduce cross-talk).
            readout_uuid = str(uuid.uuid4())
            reactome_id_to_uuid[readout_uuid] = leaf
            pathway_logic_network_data.append({
                "source_id": complex_uuid,
                "target_id": readout_uuid,
                "pos_neg": "pos",
                "and_or": "and",
                "edge_type": "dissociation",
                "stoichiometry": 1,
            })
            dissociation_count += 1

    if hierarchy:
        logger.info(f"Boundary hierarchy: {nested_built} nested complexes built")
    if assembly_count or dissociation_count:
        logger.info(
            f"Boundary expansion (positional): {assembly_count} assembly edges "
            f"(shared member handles), {dissociation_count} dissociation edges "
            f"(separate readout sinks), {len(leaf_uuid_registry)} new assembly leaves"
        )

    # Composition hierarchy (LNG_COMPOSITION_EDGES). Runs after boundary
    # expansion so dissociation sinks are known and excluded as sources.
    if env_flag("LNG_COMPOSITION_EDGES"):
        _emit_composition_edges(pathway_logic_network_data, reactome_id_to_uuid)


def append_regulators(
    catalyst_map: pd.DataFrame,
    negative_regulator_map: pd.DataFrame,
    positive_regulator_map: pd.DataFrame,
    pathway_logic_network_data: List[Dict[str, Any]],
    reactome_id_to_uuid: Dict[str, str],
    entity_uuid_registry: Optional[Dict[tuple, str]] = None,
    produced_by_eid: Optional[Dict[str, List[Tuple[str, str]]]] = None,
    preceding_by_reaction: Optional[Dict[str, Set[str]]] = None,
) -> None:
    """Append regulatory relationships to the pathway network.

    Decomposes Complex/EntitySet catalysts and regulators to their terminal
    members so that perturbation of individual subunits can be traced through
    the network.

    When entity_uuid_registry is provided, reuses existing UUIDs for entities
    that already appear in the pathway (e.g., a protein that is both an input
    and a catalyst). This prevents the same protein from appearing as two
    disconnected nodes.
    """
    # Build stId → UUID lookup. Seeded from entity_uuid_registry so that a
    # protein appearing both as a regular VR input and as a regulator shares
    # one UUID. We also UPDATE this map when minting fresh UUIDs below, so
    # the same regulator entity used across multiple regulator-rows (e.g.
    # MDM2 regulating R1 and R2) shares a single UUID across emissions
    # rather than getting disconnected duplicate nodes per emission.
    stid_to_existing_uuid: Dict[str, str] = {}
    if entity_uuid_registry:
        for (entity_dbId, _reaction_uuid, _role), entity_uuid in entity_uuid_registry.items():
            if entity_dbId not in stid_to_existing_uuid:
                stid_to_existing_uuid[entity_dbId] = entity_uuid

    set_pool_uuids: Dict[str, str] = {}   # set stId -> its pool node (LNG_SET_POOL)

    def _existing(member_id: str, reaction_id: str) -> Optional[str]:
        """The node a regulator reads. By default the first registry entry
        for the entity, which is registration order and can be a copy nothing
        produces. With ``produced_by_eid`` (LNG_VARIANT_NODES, specs/046): the
        copy a curated preceding reaction produces, else any produced copy,
        else the default. Traced on PTEN catalysing R-HSA-199456: the first
        entry was an unfed copy that read 10x under a PTEN knockout."""
        if produced_by_eid:
            cands = produced_by_eid.get(member_id)
            if cands:
                pre = (preceding_by_reaction or {}).get(reaction_id, ())
                for u, prx in cands:
                    if prx in pre:
                        return u
                return cands[0][0]
        return stid_to_existing_uuid.get(member_id)

    regulator_configs = [
        (catalyst_map, "pos", "catalyst"),
        (negative_regulator_map, "neg", "regulator"),
        (positive_regulator_map, "pos", "regulator"),
    ]

    for map_df, pos_neg, edge_type in regulator_configs:
        # ALL regulators (catalysts, positive and negative) use VARIANT
        # decomposition: a complex is kept as a single node (split only into one
        # node per internal-EntitySet variant), NEVER broken into its individual
        # subunit proteins. This matches the complex-as-node treatment of
        # reaction inputs and is the biologically faithful representation.
        #
        # HOWEVER it is OFF BY DEFAULT (opt-in via LNG_CATALYST_BUNDLE=1). Bundling
        # is more faithful, but it EXPOSES a pre-existing UUID-silo defect: a
        # complex that is produced by one reaction and catalyses/regulates another
        # is stored as separate, un-unified nodes (compounded by set-variant
        # mismatches and non-deterministic set-member selection), so the curated
        # "produce → catalyse" chain doesn't carry signal (e.g. ATM→p-p53:FAS-gene
        # →FAS expression breaks). Subunit decomposition accidentally MASKS this
        # via spurious shared-protein hub paths, so it scores ~1.2pp higher on the
        # experimental set — not because it's more correct, but because the hubs
        # happen to reconnect what the silo severs. Until the silo × set-variant
        # entity-identity problem is redesigned, subunit decomposition stays the
        # default. See memory project_uuid_silo_bug / the catalyst-handling notes.
        # Strict complex-as-node: bundle EVERY regulator complex (catalyst, pos,
        # neg) to its plain stId so it matches the produced/consumed occurrence's
        # node id and unifies instead of siloing. Subsumes the older opt-in
        # LNG_CATALYST_BUNDLE (pos-only).
        complex_as_node = env_flag("LNG_COMPLEX_AS_NODE")
        bundle_on = env_flag("LNG_CATALYST_BUNDLE")
        variant_decomposition = (pos_neg == "neg") and not complex_as_node
        bundle_complex = complex_as_node or ((pos_neg == "pos") and bundle_on)
        # Emit set-derived positive regulator members as OR alternatives
        # (see the and_or comment below). Opt-in while it is being A/B'd.
        set_members_or = env_flag("LNG_SET_MEMBERS_OR")
        # deltasignal specs/033: a bare EntitySet regulator becomes ONE pool node
        # (the set itself) fed by its members, instead of every member wired
        # onto every reaction copy as a separate required (or blocking) term.
        # Default ON since specs/033's arms (held-out +6, tuning +10, exp +3 with
        # DS_SET_POOL_MODE=product); "0" restores the member fan-out.
        set_pool = env_flag("LNG_SET_POOL")
        from src.neo4j_connector import get_labels, get_set_members

        for _, row in map_df.iterrows():
            entity_id = str(row["entity_id"])

            terminal_members = _decompose_regulator_entity(
                entity_id, variant_decomposition=variant_decomposition,
                bundle_complex=bundle_complex,
            )

            # and_or expresses reaction-level requirement, not within-entity
            # decomposition logic. Anything that contributes to a reaction
            # proceeding (catalyst, positive regulator) is "and"; anything
            # that blocks it (negative regulator) is "or" because any one
            # blocker suffices. The Complex/EntitySet decomposition tree
            # is preserved in decomposed_uid_mapping.csv.
            and_or = "and" if pos_neg == "pos" else "or"

            # LNG_SET_MEMBERS_OR: the reasoning above holds ACROSS distinct
            # regulators but inverts the curation WITHIN a single set-valued one.
            # An EntitySet regulator means "any one of these plays this role", so
            # flattening it to N members all marked "and" asserts that every
            # isoform is simultaneously required. Concretely, catalyst
            # R-HSA-5622009 "ITPR tetramers" (a DefinedSet of the ITPR1/2/3
            # tetramers) on reaction R-HSA-169680 emits three pos/and edges —
            # "all three isoforms required" — where the curator said any one
            # catalyses it. Downstream that is systematic signal dilution: a
            # perturbation of one isoform is gated by its unperturbed paralogs.
            # Members of a Complex stay "and": those genuinely are co-required.
            #
            # Only positive edges need this; negative regulators are already
            # "or". Sets treated atomically (modifier isoforms) decompose to a
            # single member and are unaffected by the length guard.
            if set_members_or and pos_neg == "pos" and len(terminal_members) > 1:
                labels = get_labels(entity_id) or []
                if (
                    "EntitySet" in labels
                    or "DefinedSet" in labels
                    or "CandidateSet" in labels
                ):
                    # Only mark "or" when the decomposition produced exactly one
                    # entry per set MEMBER. `terminal_members` is a flattened
                    # leaf list: under LNG_COMPLEX_AS_NODE=0 a member that is
                    # itself a Complex is shattered into its co-required
                    # subunits, and marking those "or" would assert the opposite
                    # of the curation (727 sets / 977 reactions have that shape).
                    members = get_set_members(entity_id)
                    if len(members) > 1 and len(terminal_members) == len(members):
                        and_or = "or"

            if (set_pool and complex_as_node and len(terminal_members) > 1
                    and entity_id not in modifier_isoform_set_ids()
                    and any(x in (get_labels(entity_id) or [])
                            for x in ("EntitySet", "DefinedSet", "CandidateSet"))):
                # One pool node per set per pathway, keyed apart from any node
                # the same stId has as a produced/consumed entity, so a pool
                # never mixes its members with a producing reaction. Members
                # reach every reaction the set serves exactly as before, so
                # reachability (and every cycle) is unchanged.
                pool_uuid = set_pool_uuids.get(entity_id)
                if pool_uuid is None:
                    pool_uuid = str(uuid.uuid4())
                    set_pool_uuids[entity_id] = pool_uuid
                    reactome_id_to_uuid[pool_uuid] = entity_id
                    for member_id, member_stoich in terminal_members:
                        found = _existing(member_id, str(row["reaction_id"]))
                        if found is not None:
                            member_uuid = found
                        else:
                            member_uuid = str(uuid.uuid4())
                            stid_to_existing_uuid[member_id] = member_uuid
                        pathway_logic_network_data.append({
                            "source_id": member_uuid,
                            "target_id": pool_uuid,
                            "pos_neg": "pos",
                            "and_or": "or",
                            "edge_type": "set_member",
                            "stoichiometry": member_stoich,
                        })
                        reactome_id_to_uuid[member_uuid] = member_id
                # The pool IS the "any one member" semantics, so its edge keeps
                # the role's reaction-level flag (pos AND, neg OR) even under
                # LNG_SET_MEMBERS_OR, which would otherwise make the pool an OR
                # alternative that bypasses the reaction's AND inputs (review).
                pathway_logic_network_data.append({
                    "source_id": pool_uuid,
                    "target_id": row["reaction_uuid"],
                    "pos_neg": pos_neg,
                    "and_or": "and" if pos_neg == "pos" else "or",
                    "edge_type": edge_type,
                    "stoichiometry": 1,
                })
                continue

            for member_id, member_stoich in terminal_members:
                found = _existing(member_id, str(row["reaction_id"]))
                if found is not None:
                    member_uuid = found
                else:
                    member_uuid = str(uuid.uuid4())
                    stid_to_existing_uuid[member_id] = member_uuid
                pathway_logic_network_data.append({
                    "source_id": member_uuid,
                    "target_id": row["reaction_uuid"],
                    "pos_neg": pos_neg,
                    "and_or": and_or,
                    "edge_type": edge_type,
                    "stoichiometry": member_stoich,
                })
                reactome_id_to_uuid[member_uuid] = member_id


def _calculate_reaction_statistics(reaction_connections: pd.DataFrame) -> None:
    """Calculate and print statistics about reactions without preceding events."""
    reactions_without_preceding_events = reaction_connections[
        ~reaction_connections["following_reaction_id"].isin(
            reaction_connections["preceding_reaction_id"]
        )
    ]
    
    num_reactions_without_preceding = len(reactions_without_preceding_events)
    num_total_reactions = len(reaction_connections)

    if num_total_reactions > 0:
        percentage_without_preceding = (num_reactions_without_preceding / num_total_reactions) * 100
        logger.info(
            f"Percentage of reactions without preceding events: {percentage_without_preceding:.1f}%"
        )


def _print_regulator_statistics(
    positive_regulator_map: pd.DataFrame,
    negative_regulator_map: pd.DataFrame,
    catalyst_map: pd.DataFrame
) -> None:
    """Log statistics about regulators and catalysts."""
    logger.info(
        f"Regulator statistics - "
        f"Positive: {len(positive_regulator_map)}, "
        f"Negative: {len(negative_regulator_map)}, "
        f"Catalysts: {len(catalyst_map)}"
    )


def _emit_vr_inputs(vr_uid: str, input_ids, input_stoich: Dict[str, int], pools: Dict[str, dict],
                    entity_uuid_registry: Dict[tuple, str], reactome_id_to_uuid: Dict[str, str],
                    pathway_logic_network_data: List[Dict[str, Any]], reaction_stid) -> None:
    """Phase 3 input edges of one virtual reaction, with specs/036 cap pools."""
    # specs/036: a capped set input becomes ONE pool node feeding the
    # reaction once. Each alternative with one leaf feeds the pool directly
    # (set_member, OR); an alternative with several leaves (a complex member)
    # is an AND unit: leaves -> alternative node (assembly) -> pool.
    pooled: Set[str] = set()
    for set_stid, spec in sorted(pools.items()):
        pool_uuid = str(uuid.uuid4())
        reactome_id_to_uuid[pool_uuid] = set_stid
        pathway_logic_network_data.append({
            "source_id": pool_uuid, "target_id": vr_uid, "pos_neg": "pos",
            "and_or": "and", "edge_type": "input",
            "stoichiometry": spec["stoich"], "edge_reaction_id": reaction_stid,
        })
        for mem, leaves in sorted(spec["alts"].items()):
            if len(leaves) == 1:
                feed = pool_uuid
                alt_uuid = None
            else:
                alt_uuid = str(uuid.uuid4())
                reactome_id_to_uuid[alt_uuid] = mem
                pathway_logic_network_data.append({
                    "source_id": alt_uuid, "target_id": pool_uuid, "pos_neg": "pos",
                    "and_or": "or", "edge_type": "set_member", "stoichiometry": 1,
                    "edge_reaction_id": reaction_stid,
                })
                feed = alt_uuid
            for leaf in sorted(leaves):
                pathway_logic_network_data.append({
                    "source_id": entity_uuid_registry[(leaf, vr_uid, "input")],
                    "target_id": feed, "pos_neg": "pos",
                    "and_or": "or" if alt_uuid is None else "and",
                    "edge_type": "set_member" if alt_uuid is None else "assembly",
                    "stoichiometry": 1, "edge_reaction_id": reaction_stid,
                })
                pooled.add(leaf)

    for eid in input_ids:
        input_uuid = entity_uuid_registry[(eid, vr_uid, "input")]
        if eid in pooled:
            continue      # it reaches the reaction through its pool
        pathway_logic_network_data.append({
            "source_id": input_uuid,
            "target_id": vr_uid,
            "pos_neg": "pos",
            "and_or": "and",
            "edge_type": "input",
            "stoichiometry": input_stoich.get(eid, 1),
            "edge_reaction_id": reaction_stid,
        })


def create_pathway_logic_network(
    decomposed_uid_mapping: pd.DataFrame,
    reaction_connections: pd.DataFrame,
    best_matches: Any,
    diagram_bridge_pairs: Optional[Set[Tuple[str, str]]] = None,
    diagram_set_member_pairs: Optional[Set[Tuple[str, str]]] = None,
    pathway_reaction_ids: Optional[Sequence[str]] = None,
) -> PathwayResult:
    """Create a pathway logic network from decomposed UID mappings and reaction connections.

    This function generates a logic network with position-aware UUIDs. Entities at different
    pathway positions get different UUIDs, while entities in the same connected component
    share UUIDs (via union-find algorithm). This minimizes self-loops while maintaining
    proper entity tracking.

    Args:
        decomposed_uid_mapping: DataFrame containing mappings from hashes to physical entities.
            Required columns: 'uid', 'reactome_id', 'input_or_output_reactome_id'
        reaction_connections: DataFrame containing connections between reactions.
            Required columns: 'preceding_reaction_id', 'following_reaction_id'
        best_matches: DataFrame containing pairings of input/output hashes.
            Required columns: 'incomming', 'outgoing'

    Returns:
        PathwayResult containing:
            - logic_network: DataFrame with edges between physical entities
            - uuid_mapping: Dict[str, str] mapping UUIDs to Reactome database IDs
            - catalyst_regulator_map: DataFrame with catalyst and regulator information
            - reaction_id_map: DataFrame mapping reaction UIDs to Reactome IDs

    Raises:
        ValueError: If input DataFrames are empty or missing required columns.

    Notes:
        - Uses entity_uuid_registry to track (entity_dbId, reaction_uuid, role) -> UUID mappings
        - Union-find algorithm merges UUIDs for entities in same connected component
        - See docs/UUID_DESIGN.md for detailed design documentation
    """
    logger.debug("Adding reaction pairs to pathway_logic_network")

    # Validate inputs
    if decomposed_uid_mapping.empty:
        raise ValueError("decomposed_uid_mapping cannot be empty")

    required_mapping_cols = {'uid', 'reactome_id', 'input_or_output_reactome_id'}
    missing_cols = required_mapping_cols - set(decomposed_uid_mapping.columns)
    if missing_cols:
        raise ValueError(
            f"decomposed_uid_mapping is missing required columns: {missing_cols}. "
            f"Available columns: {list(decomposed_uid_mapping.columns)}"
        )

    if reaction_connections.empty:
        raise ValueError("reaction_connections cannot be empty")

    required_connection_cols = {'preceding_reaction_id', 'following_reaction_id'}
    missing_cols = required_connection_cols - set(reaction_connections.columns)
    if missing_cols:
        raise ValueError(
            f"reaction_connections is missing required columns: {missing_cols}. "
            f"Available columns: {list(reaction_connections.columns)}"
        )

    # best_matches can be a DataFrame or other iterable
    if isinstance(best_matches, pd.DataFrame):
        if best_matches.empty:
            raise ValueError("best_matches cannot be empty")

        required_match_cols = {'incomming', 'outgoing'}
        missing_cols = required_match_cols - set(best_matches.columns)
        if missing_cols:
            raise ValueError(
                f"best_matches is missing required columns: {missing_cols}. "
                f"Available columns: {list(best_matches.columns)}"
            )

    logger.info(
        f"Input validation passed: {len(decomposed_uid_mapping)} mappings, "
        f"{len(reaction_connections)} connections, "
        f"{len(best_matches)} matches"
    )

    # Initialize data structures
    columns = {
        "source_id": pd.Series(dtype="Int64"),
        "target_id": pd.Series(dtype="Int64"),
        "pos_neg": pd.Series(dtype="str"),
        "and_or": pd.Series(dtype="str"),
        "edge_type": pd.Series(dtype="str"),
        "stoichiometry": pd.Series(dtype="Int64"),
        "edge_reaction_id": pd.Series(dtype="str"),
    }
    pathway_logic_network_data: List[Dict[str, Any]] = []
    
    # Calculate and print statistics
    _calculate_reaction_statistics(reaction_connections)
    
    # Create mappings and connections
    # deltasignal specs/046: under LNG_VARIANT_NODES the reaction copies and
    # their entities come from variant keys (src/variant_emission.py), with
    # catalysts and regulators expanded per copy. Phases 1-3 below are shared.
    variant_nodes = env_flag("LNG_VARIANT_NODES")
    graph = get_graph()
    if variant_nodes:
        from src.variant_emission import STATS as _variant_stats, build_variant_reactions
        # The pathway's reactions are the ones the matching layer decomposed:
        # the same set the canonical path builds copies from. The
        # reaction_connections reaching this function is the reduced
        # connectivity table, and building from it dropped every reaction with
        # no preceding/following event (PIP3: 66 of 89 reactions, taking the
        # RTK catalyst sets with them; specs/046 research, first catalog arm).
        # Every reaction of the pathway: the full list the pathway generator
        # fetched (pathway_reaction_ids). The connectivity table reaching this
        # function omits reactions with no preceding/following event, and
        # decomposed_uid_mapping's reactome_id holds entity ids; building from
        # either dropped reactions (PIP3: 8 of 89, among them R-HSA-2316434
        # with the RTK catalyst set). specs/046 research, first catalog arm.
        if pathway_reaction_ids is None:
            from src.reaction_generator import reaction_ids_from_connections
            pathway_reaction_ids = reaction_ids_from_connections(reaction_connections)
        _variant_rids = sorted({str(r) for r in pathway_reaction_ids if r and str(r) != "nan"})
        (reaction_id_map, _variant_vr_entities, catalyst_map,
         negative_regulator_map, positive_regulator_map) = build_variant_reactions(graph, _variant_rids)
        logger.info(f"Variant nodes: {len(_variant_rids)} reactions given; "
                    f"{reaction_id_map['reactome_id'].nunique()} emitted; {len(reaction_id_map)} copies")
        logger.info(f"Variant nodes: {dict(_variant_stats)}")
    else:
        reaction_id_map = create_reaction_id_map(decomposed_uid_mapping, best_matches)
        catalyst_map = get_catalysts_for_reaction(reaction_id_map, graph)
        negative_regulator_map = get_negative_regulators_for_reaction(reaction_id_map, graph)
        positive_regulator_map = get_positive_regulators_for_reaction(reaction_id_map, graph)
        if env_flag("LNG_SUMMATION_REGULATIONS"):
            from src.summation_regulations import summation_regulations
            regs = summation_regulations(graph, list(reaction_id_map["reactome_id"].dropna().astype(str).unique()))
            extra: Dict[str, List[dict]] = {"pos": [], "neg": []}
            for _, row in reaction_id_map.iterrows():
                for sign, ids in regs.get(str(row["reactome_id"]), {}).items():
                    for e in ids:
                        extra[sign].append({"reaction_id": row["reactome_id"], "entity_id": e,
                                            "edge_type": "regulator", "uuid": str(uuid.uuid4()),
                                            "reaction_uuid": row["uid"]})
            positive_regulator_map = pd.concat([positive_regulator_map, pd.DataFrame(extra["pos"], columns=_CAT_REG_COLUMNS)], ignore_index=True)
            negative_regulator_map = pd.concat([negative_regulator_map, pd.DataFrame(extra["neg"], columns=_CAT_REG_COLUMNS)], ignore_index=True)

    # Print regulator statistics
    _print_regulator_statistics(positive_regulator_map, negative_regulator_map, catalyst_map)

    # 3-Phase entity UUID assignment for inter-reaction connectivity
    entity_uuid_registry: Dict[tuple, str] = {}
    reactome_id_to_uuid: Dict[str, str] = {}

    # Pre-build index for fast UID resolution (O(1) lookups instead of O(N) DataFrame scans)
    uid_index = _build_uid_index(decomposed_uid_mapping)
    logger.debug(f"Built UID index with {len(uid_index)} entries")

    # Resolve VR entities and build reactome-to-VR map
    vr_entities = (_variant_vr_entities if variant_nodes
                   else _resolve_vr_entities(reaction_id_map, uid_index))
    reactome_to_vr = _build_reactome_to_vr_map(reaction_id_map)

    logger.debug(f"Processing {len(vr_entities)} virtual reactions in 3 phases")

    # Pre-compute boundary entity sets for UUID caching.
    # Root inputs (never produced as output) and terminal outputs (never consumed
    # as input) should share one UUID per stId within their role.
    all_input_eids: Set[str] = set()
    all_output_eids: Set[str] = set()
    for vr_uid, (input_ids, output_ids, *_) in vr_entities.items():
        all_input_eids.update(input_ids)
        all_output_eids.update(output_ids)
    root_input_eids = all_input_eids - all_output_eids
    terminal_output_eids = all_output_eids - all_input_eids
    root_input_uuid_cache: Dict[str, str] = {}
    terminal_output_uuid_cache: Dict[str, str] = {}

    logger.debug(
        f"Boundary entities: {len(root_input_eids)} root inputs, "
        f"{len(terminal_output_eids)} terminal outputs"
    )

    # Phase 1: Register entities with correct role keys
    # Each entity gets a unique UUID per (entity, reaction, role) triple.
    # No cross-role keys are created (unlike the old self-loop approach).
    # Boundary entities (root inputs / terminal outputs) share one UUID per stId.
    # The same entity in the same role across the VARIANTS of one Reactome
    # reaction shares one UUID (see _register_phase1). This was the
    # LNG_SHARE_VARIANT_NODES flag; it is now unconditional, and setting the
    # variable is an error rather than a no-op so a stale value in a script is
    # not silently ignored.
    _reject_removed_env()
    _register_phase1(
        vr_entities, entity_uuid_registry,
        root_input_eids, root_input_uuid_cache,
        terminal_output_eids, terminal_output_uuid_cache,
        vr_to_reaction=dict(zip(reaction_id_map["uid"].astype(str),
                                reaction_id_map["reactome_id"].astype(str))),
    )

    logger.debug(f"Phase 1 complete: {len(entity_uuid_registry)} registry entries")

    # Phase 2: Merge UUIDs based on reaction topology
    # For each (preceding, following) connection, find shared entities
    # (preceding VR's outputs ∩ following VR's inputs) and merge their UUIDs.
    # Merges accumulate in a union-find map; we canonicalize the registry
    # once after the loop instead of scanning every entry on every merge.
    uuid_unions: Dict[str, str] = {}
    merge_count = 0
    for _, conn in reaction_connections.iterrows():
        if pd.isna(conn["preceding_reaction_id"]) or pd.isna(conn["following_reaction_id"]):
            continue
        preceding_rid = conn["preceding_reaction_id"]
        following_rid = conn["following_reaction_id"]

        preceding_vr_uids = reactome_to_vr.get(preceding_rid, [])
        following_vr_uids = reactome_to_vr.get(following_rid, [])

        for p_vr in preceding_vr_uids:
            p_outputs = set(vr_entities.get(p_vr, ([], [], {}, {}))[1])
            for f_vr in following_vr_uids:
                f_inputs = set(vr_entities.get(f_vr, ([], [], {}, {}))[0])
                shared = p_outputs & f_inputs
                for eid in shared:
                    _get_or_create_entity_uuid(
                        eid, p_vr, f_vr, entity_uuid_registry, uuid_unions,
                    )
                    merge_count += 1

    _canonicalize_registry(entity_uuid_registry, uuid_unions)
    logger.debug(f"Phase 2 complete: {merge_count} merges performed")

    # Phase 3: Create edges using merged UUIDs
    # Look up the now-merged UUIDs from the registry and create
    # input→VR + VR→output edges.
    # Output edges get "or" when the entity is produced by multiple VRs.
    entity_producer_count = _build_entity_producer_count(vr_entities)

    # vr_uid -> Reactome reaction stId, for edge provenance (edge_reaction_id).
    vr_to_reaction: Dict[str, str] = dict(
        zip(reaction_id_map["uid"].astype(str), reaction_id_map["reactome_id"].astype(str))
    )

    # A reaction was skipped unless it had BOTH inputs and outputs. That guard
    # is right for a genuinely empty reaction and wrong for two real classes,
    # and it silently removed every one of them from every network:
    #
    #   degradation  — input, NO output. "Degradation of ubiquitinated SMAD2",
    #                  "PRICKLE1 is degraded by the proteasome", "26S Proteasome
    #                  degrades polyubiquitinated BRCA1". Producing nothing IS
    #                  the point; it is how a pathway turns a signal off.
    #   expression   — NO input, output. "Expression of HSP90B1", driven by its
    #                  regulator rather than by a consumed substrate.
    #
    # Measured on the 81 scored pathways at Release97: 16 reactions absent from
    # the catalog, ALL of them BlackBoxEvents (2.1% of the 770), against 0 of
    # 3,139 plain Reactions — because only BlackBoxEvents have a one-sided
    # shape. 14 were degradation, 1 expression. The expression one cost 18
    # benchmark cases directly: HSP90B1 is a curator readout and had no node at
    # all. This is issue #59.
    #
    # Emitting them is faithful rather than inventive: each gets exactly the
    # edges it has, and the loops below already emit nothing for an empty side.
    #
    # NOTE what this does and does not do. An expression reaction gains
    # reaction->output, so its product becomes addressable and its regulators
    # reach it. A degradation reaction gains input->reaction and is then a
    # SINK: it appears in the network and can be regulated, but it does not
    # consume its substrate, so on its own it changes no prediction. Modelling
    # the consumption needs a depletion edge back onto the input, and depletion
    # is currently emitted for phosphatase reactions only. That is a separate
    # decision and is deliberately not bundled here.
    emit_one_sided = env_flag("LNG_EMIT_ONE_SIDED")
    for vr_uid, (input_ids, output_ids, input_stoich, output_stoich) in vr_entities.items():
        if not input_ids and not output_ids:
            continue  # genuinely empty: nothing to say about it
        if (not input_ids or not output_ids) and not emit_one_sided:
            continue
        reaction_stid = vr_to_reaction.get(str(vr_uid))

        _emit_vr_inputs(vr_uid, input_ids, input_stoich, _vr_input_pools.get(vr_uid, {}),
                        entity_uuid_registry, reactome_id_to_uuid,
                        pathway_logic_network_data, reaction_stid)

        for eid in output_ids:
            output_uuid = entity_uuid_registry[(eid, vr_uid, "output")]
            # 'or' when this entity is produced by multiple VRs (any one
            # source can supply it). None for single-producer outputs:
            # there's no AND/OR relationship to express, the entity simply
            # IS produced. None > "" because "" silently leaks into CSV
            # as an inconsistent empty string distinct from NaN.
            and_or = "or" if entity_producer_count.get(eid, 0) > 1 else None
            pathway_logic_network_data.append({
                "source_id": vr_uid,
                "target_id": output_uuid,
                "pos_neg": "pos",
                "and_or": and_or,
                "edge_type": "output",
                "stoichiometry": output_stoich.get(eid, 1),
                "edge_reaction_id": reaction_stid,
            })

    # Phase 3b (optional): additive diagram bridges. For each diagram-drawn
    # (producer, consumer) reaction pair, connect their shared entity by ADDING
    # an edge from the producer's output-copy to the consumer's input-copy
    # instead of MERGING the two copies (Phase 2). This preserves every node and
    # edge — nothing is unified or dropped — while still giving the
    # producer -> entity_out -> entity_in -> consumer path. Pairs already merged
    # via precedingEvent (same canonical uuid) are skipped. Layout-filtered pairs
    # only (cofactor hubs already excluded by the caller). See #39.
    if diagram_bridge_pairs:
        n_bridges = 0
        # Emit bridges ONLY where the curator left no precedingEvent.
        #
        # A pair the curator DID annotate is already connected, in Phase 2, by
        # merging the shared product into one node. Bridging it as well adds
        # every CROSS-variant pairing on top of a connection that already
        # exists: the `src == tgt` guard below only skips the single
        # combination the merge happened to collapse, so an annotated pair with
        # n and m variant instances still emits up to n*m-1 spurious edges.
        #
        # This is not a corner case. 61.7% of diagram pairs are already
        # annotated, and the cartesian emission averages ~35 edges per pair
        # (174 in the worst pathway), which is how diagram_bridge grew to 14.3%
        # of every edge in the catalog while being, by design, a fallback for
        # under-annotated pathways only.
        annotated_pairs: Set[Tuple[str, str]] = set()
        if reaction_connections is not None and not reaction_connections.empty:
            for _, rc in reaction_connections.iterrows():
                if str(rc.get("event_status", "")) != "Has Preceding Event":
                    continue
                pre, post = rc.get("preceding_reaction_id"), rc.get("following_reaction_id")
                if pre and post and str(post) != "nan":
                    annotated_pairs.add((str(pre), str(post)))
        n_skipped = 0
        # Hoisted: this was a module constant before the set became
        # derived, and rebuilding a ~256-element union per
        # (pair x producer_vr x consumer_vr) triple is 10^5-10^6
        # allocations on a variant-expanded pathway.
        bridge_excluded = _bridge_excluded_stids()
        for a_rid, b_rid in diagram_bridge_pairs:
            if (a_rid, b_rid) in annotated_pairs:
                n_skipped += 1
                continue
            for p_vr in reactome_to_vr.get(a_rid, []):
                p_outputs = set(vr_entities.get(p_vr, ([], [], {}, {}))[1])
                for f_vr in reactome_to_vr.get(b_rid, []):
                    f_inputs = set(vr_entities.get(f_vr, ([], [], {}, {}))[0])
                    for eid in (p_outputs & f_inputs) - bridge_excluded:
                        src = entity_uuid_registry.get((eid, p_vr, "output"))
                        tgt = entity_uuid_registry.get((eid, f_vr, "input"))
                        # Skip if missing or already the same node (already
                        # connected via a precedingEvent merge).
                        if not src or not tgt or src == tgt:
                            continue
                        pathway_logic_network_data.append({
                            "source_id": src,
                            "target_id": tgt,
                            "pos_neg": "pos",
                            "and_or": None,
                            "edge_type": "diagram_bridge",
                            "stoichiometry": 1,
                            "edge_reaction_id": None,
                        })
                        n_bridges += 1
        logger.info(
            f"Diagram bridges: +{n_bridges} additive edges from "
            f"{len(diagram_bridge_pairs) - n_skipped} unannotated pairs "
            f"({n_skipped} pairs skipped - already connected by precedingEvent)")

    # Log UUID registry statistics
    unique_uuids = set(entity_uuid_registry.values())
    unique_entities = set(key[0] for key in entity_uuid_registry.keys())
    logger.info(
        f"Position-aware UUID registry: {len(entity_uuid_registry)} position entries, "
        f"{len(unique_uuids)} unique UUIDs, {len(unique_entities)} unique entities"
    )

    # Build UUID -> stId mapping for export from the entity_uuid_registry
    for (entity_dbId, reaction_uuid, role), entity_uuid in entity_uuid_registry.items():
        reactome_id_to_uuid[entity_uuid] = entity_dbId

    # Pre-fetch decomposition data for catalyst/regulator entities
    cat_reg_entity_ids: Set[str] = set()
    for _, row in pd.concat(
        [catalyst_map, negative_regulator_map, positive_regulator_map]
    ).iterrows():
        if pd.notna(row.get("entity_id")):
            cat_reg_entity_ids.add(str(row["entity_id"]))

    if cat_reg_entity_ids:
        from src.neo4j_connector import prefetch_entity_decomposition_data
        prefetch_entity_decomposition_data(list(cat_reg_entity_ids))

    # specs/046: under variant nodes a regulator reads the copy of its entity
    # that a curated preceding reaction produces (see append_regulators).
    produced_by_eid: Optional[Dict[str, List[Tuple[str, str]]]] = None
    preceding_by_reaction: Optional[Dict[str, Set[str]]] = None
    if variant_nodes:
        produced_by_eid = {}
        for (eid, vr_uid, role), node_uuid in entity_uuid_registry.items():
            if role != "output":
                continue
            prx = vr_to_reaction.get(str(vr_uid), "")
            lst = produced_by_eid.setdefault(str(eid), [])
            if all(u != node_uuid or r != prx for u, r in lst):
                lst.append((node_uuid, prx))
        preceding_by_reaction = {}
        for _, conn in reaction_connections.iterrows():
            if pd.isna(conn["preceding_reaction_id"]) or pd.isna(conn["following_reaction_id"]):
                continue
            preceding_by_reaction.setdefault(str(conn["following_reaction_id"]), set()).add(
                str(conn["preceding_reaction_id"]))
    append_regulators(
        catalyst_map,
        negative_regulator_map,
        positive_regulator_map,
        pathway_logic_network_data,
        reactome_id_to_uuid,
        entity_uuid_registry=entity_uuid_registry,
        produced_by_eid=produced_by_eid,
        preceding_by_reaction=preceding_by_reaction,
    )

    # Substrate-depletion edges: for each catalytic reaction, emit edges
    # `catalyst → input` with edge_type="depletion". These capture the
    # biology that a catalyst REMOVES its substrate (PTEN dephosphorylates
    # PIP3, MDM2 ubiquitinates TP53, etc.). The deltasignal solver applies
    # divide-form inhibition to these edges specifically, so catalyst-knockout
    # boosts the substrate via de-repression. Skips small-molecule cofactor
    # inputs (ATP/H2O/Pi/etc.) to avoid noise.
    _emit_substrate_depletion_edges(
        pathway_logic_network_data=pathway_logic_network_data,
        reactome_id_to_uuid=reactome_id_to_uuid,
        catalyst_map=catalyst_map,
    )
    if variant_nodes:
        _wire_variant_pool_refs(pathway_logic_network_data, reactome_id_to_uuid)
        following_by_reaction: Dict[str, Set[str]] = {}
        for _, conn in reaction_connections.iterrows():
            if pd.notna(conn["preceding_reaction_id"]) and pd.notna(conn["following_reaction_id"]):
                following_by_reaction.setdefault(str(conn["preceding_reaction_id"]), set()).add(
                    str(conn["following_reaction_id"]))
        _wire_capped_outputs(pathway_logic_network_data, reactome_id_to_uuid,
                             following_by_reaction, vr_to_reaction)

    # Boundary expansion: every root-input and terminal-output complex
    # occurrence gets synthetic assembly / dissociation edges to its member
    # proteins, so individual subunits are perturbable / readable wherever
    # they enter or leave the pathway. Decided positionally per occurrence
    # (a complex that is also intermediate elsewhere keeps that intermediate
    # node intact). See docs/DESIGN_DECISIONS.md, "Two layers of decomposition."
    _emit_boundary_decomposition_edges(
        pathway_logic_network_data=pathway_logic_network_data,
        reactome_id_to_uuid=reactome_id_to_uuid,
    )

    # Realisation links the DIAGRAM draws between a specific complex and the
    # generic one it instantiates, where Reactome stores no containment. See
    # _emit_diagram_set_member_edges.
    n_set_member = _emit_diagram_set_member_edges(
        pathway_logic_network_data=pathway_logic_network_data,
        reactome_id_to_uuid=reactome_id_to_uuid,
        set_member_pairs=diagram_set_member_pairs,
    )
    if n_set_member:
        logger.info(f"Diagram set-member links: +{n_set_member} edges")

    # Restore curator-intended connectivity that complex-bundling drops: two
    # precedingEvent-linked reactions that hand off a shared COMPONENT (bound in
    # a complex on one side, free/other-complex on the other) share no whole
    # entity, so they were left disconnected. Honoring the curated precedingEvent
    # by bridging on the shared component was tried three ways (naive / max-shared
    # / hub-guarded) and was net-NEGATIVE on the benchmark every time: the bridge
    # injects roughly as much spurious coupling as real signal it recovers (same
    # reason the member-exploded network tied set-variant at ~69%). Kept for
    # future work but OFF by default. See memory project_complex_as_node_result.
    if env_flag("LNG_HANDOFF_EDGES"):
        _emit_precedingevent_handoff_edges(
            pathway_logic_network_data=pathway_logic_network_data,
            reaction_connections=reaction_connections,
            reactome_to_vr=reactome_to_vr,
            vr_entities=vr_entities,
            entity_uuid_registry=entity_uuid_registry,
        )

    # Drop fully-identical duplicate edges. Distinct virtual reactions of one
    # curated reaction can canonicalize (union-find) to the same target node, and
    # a catalyst/regulator attached to each then yields exact-duplicate rows
    # (same source, target, sign, type, reaction). These are redundant — a
    # catalyst does not catalyze the same reaction twice — and the solver would
    # double-weight the duplicated parent in its activator aggregation. Collapse
    # to one row each. (Observed: Pre-NOTCH 40,548 -> 27,552 edges; 39 pathways
    # affected across the catalog.)
    _pre_dedup = len(pathway_logic_network_data)
    _seen_edges: Set[tuple] = set()
    _deduped: List[Dict[str, Any]] = []
    for _e in pathway_logic_network_data:
        _k = (_e["source_id"], _e["target_id"], _e["pos_neg"],
              _e["and_or"], _e["edge_type"], _e.get("edge_reaction_id", ""))
        if _k in _seen_edges:
            continue
        _seen_edges.add(_k)
        _deduped.append(_e)
    if len(_deduped) < _pre_dedup:
        logger.info(
            f"Dropped {_pre_dedup - len(_deduped)} duplicate edges "
            f"({_pre_dedup} -> {len(_deduped)})"
        )
    pathway_logic_network_data = _deduped

    # Create final DataFrame
    pathway_logic_network = pd.DataFrame(pathway_logic_network_data, columns=list(columns.keys()))
    boundary_mask = [bool(e.get("_boundary")) for e in pathway_logic_network_data]
    # Coerce stoichiometry to nullable Int64 — emission sites use a mix of
    # int (`1`) and float (`1.0`) literals, which makes pandas infer float64
    # for the column and serialize as `1.0` in the CSV. Force integer so the
    # column reads as a clean whole-number count (Reactome's stoichiometries
    # are all integers for the pathways we care about; if a fractional value
    # ever appears it will surface as a parse error rather than silent loss).
    if not pathway_logic_network.empty:
        pathway_logic_network["stoichiometry"] = (
            pathway_logic_network["stoichiometry"].astype("Int64")
        )
    
    # Find root inputs and terminal outputs
    root_inputs = find_root_inputs(pathway_logic_network)
    terminal_outputs = find_terminal_outputs(pathway_logic_network)

    logger.info(
        f"Generated network with {len(pathway_logic_network)} edges, "
        f"{len(root_inputs)} root inputs, {len(terminal_outputs)} terminal outputs"
    )

    # Combine catalyst and regulator maps for export
    catalyst_regulator_uuid_map = pd.concat([
        catalyst_map,
        negative_regulator_map,
        positive_regulator_map
    ], ignore_index=True)

    return PathwayResult(
        logic_network=pathway_logic_network,
        uuid_mapping=reactome_id_to_uuid,
        catalyst_regulator_map=catalyst_regulator_uuid_map,
        reaction_id_map=reaction_id_map,
        entity_uuid_registry=entity_uuid_registry,
        boundary_mask=boundary_mask,
    )

def find_root_inputs(pathway_logic_network: pd.DataFrame) -> List[Any]:
    """Return distinct UUIDs that appear as a source but never as a target."""
    sources = pathway_logic_network["source_id"].dropna()
    targets = set(pathway_logic_network["target_id"].dropna().unique())
    return sources[~sources.isin(targets)].unique().tolist()


def find_terminal_outputs(pathway_logic_network: pd.DataFrame) -> List[Any]:
    """Return distinct UUIDs that appear as a target but never as a source."""
    targets = pathway_logic_network["target_id"].dropna()
    sources = set(pathway_logic_network["source_id"].dropna().unique())
    return targets[~targets.isin(sources)].unique().tolist()


def export_uuid_to_reactome_mapping(
    pathway_logic_network: pd.DataFrame,
    reaction_id_map: pd.DataFrame,
    reactome_id_to_uuid: Dict[str, str],
    catalyst_regulator_map: pd.DataFrame,
    output_file: str
) -> None:
    """Export mapping from UUIDs in logic network to Reactome stable IDs.

    Creates a simple two-column mapping file for all UUIDs that appear in the logic network.

    Args:
        pathway_logic_network: DataFrame with the logic network edges
        reaction_id_map: DataFrame with reaction UIDs and their Reactome IDs
        reactome_id_to_uuid: Dictionary mapping Reactome IDs to entity UUIDs
        catalyst_regulator_map: DataFrame with catalyst/regulator information
        output_file: Path to save the mapping CSV file

    Output CSV columns:
        - uuid: The UUID used in the logic network
        - stable_id: The Reactome stable ID (e.g., R-HSA-12345)
    """
    # Get all UUIDs from the logic network
    all_uuids: set[str] = set()
    all_uuids.update(pathway_logic_network['source_id'].dropna().unique())
    all_uuids.update(pathway_logic_network['target_id'].dropna().unique())

    # Create reverse mapping: UUID -> reactome_id
    uuid_to_reactome = {}

    # 1. Add entity UUIDs
    # With position-aware UUIDs, we iterate the other direction
    # The passed dict might be stId->UUID or UUID->stId, check first entry
    if reactome_id_to_uuid:
        sample_key = next(iter(reactome_id_to_uuid.keys()))
        # If key looks like a UUID (contains dashes), it's already uuid->stId
        if '-' in str(sample_key):
            # Already UUID -> stId mapping
            for entity_uuid, reactome_id in reactome_id_to_uuid.items():
                if entity_uuid in all_uuids:
                    uuid_to_reactome[entity_uuid] = str(reactome_id)
        else:
            # Old format: stId -> UUID mapping (may miss some UUIDs with position-awareness)
            for reactome_id, entity_uuid in reactome_id_to_uuid.items():
                if entity_uuid in all_uuids:
                    uuid_to_reactome[entity_uuid] = str(reactome_id)

    # 2. Add reaction UUIDs (from reaction_id_map)
    for _, row in reaction_id_map.iterrows():
        reaction_uuid = row['uid']
        if reaction_uuid in all_uuids:
            uuid_to_reactome[reaction_uuid] = str(row['reactome_id'])

    # 3. Add catalyst and regulator UUIDs (from catalyst_regulator_map)
    for _, row in catalyst_regulator_map.iterrows():
        cat_reg_uuid = row['uuid']
        if cat_reg_uuid in all_uuids and pd.notna(row.get('entity_id')):
            uuid_to_reactome[cat_reg_uuid] = str(row['entity_id'])

    # Create DataFrame and save
    mapping_rows = [{'uuid': uuid, 'stable_id': stable_id}
                    for uuid, stable_id in uuid_to_reactome.items()]

    mapping_df = pd.DataFrame(mapping_rows, columns=['uuid', 'stable_id'])
    mapping_df = mapping_df.sort_values('uuid')  # Sort for easier lookup

    mapping_df.to_csv(output_file, index=False)
    logger.info(f"Exported UUID to Reactome stable ID mapping with {len(mapping_df)} entries")


def _copy_writes(written_stids, entity: str) -> bool:
    """A reaction copy writes `entity`: one of its output nodes is the entity, a variant of it, or (for a set) one
    of its members or a variant of one."""
    from src import variant_keys as vk
    owners = {entity}
    try:
        if vk.is_set(entity):
            owners |= set(vk.flat_members(entity))
    except Exception:
        pass
    return any(vk.variant_parts(w)[0] in owners for w in written_stids if w)


def export_entity_reaction_proxy_mapping(
    pathway_logic_network: pd.DataFrame,
    reaction_id_map: pd.DataFrame,
    reactome_id_to_uuid: Dict[str, str],
    pathway_id: str,
    output_file: str,
) -> None:
    """Map curated species absent from the UUID mapping to a reaction-flux proxy.

    Complexes/EntitySets that contain an EntitySet are expanded into virtual
    variants when the logic network is built (see docs/DESIGN_DECISIONS.md,
    "EntitySet expansion produces multiple virtual reactions"). The variants get
    their own UUIDs but the *parent's* stId is not preserved anywhere in
    ``stid_to_uuid_mapping.csv`` — so a consumer that knows a curated species by
    its Reactome stId (e.g. MP-BioPath key-outputs, which are predominantly
    Complexes) can't find it, even though the reaction that produces it *is* in
    the network.

    The right proxy for "is species S present?" is the flux through the reaction
    that produces it: if S is the output of reaction R, then R's node activity is
    a direct, tight readout of S's production. Mapping S to its *terminal
    components* instead would be far too lax — a hub protein like β-catenin
    appears in dozens of reaction contexts, so a max over its component UUIDs
    reads "active" almost everywhere and discriminates nothing.

    For each PhysicalEntity that participates in the pathway but is not directly
    present in the UUID mapping, we therefore record the UUIDs of the reactions
    that **output** it (the producing reactions). If a species has no producing
    reaction in the network we fall back to reactions that **consume** it as an
    input — its presence is still implied by that reaction's activity.

    The primary ``stid_to_uuid_mapping.csv`` is intentionally left untouched: it
    keeps its one-row-per-UUID identity contract, and this supplementary file
    carries the (many-to-many) species → proxy-reaction relationship.

    Output CSV columns:
        - entity_stable_id: a species stId absent from the UUID mapping
        - proxy_uuid: a reaction UUID present in the network whose flux proxies it
        - proxy_role: 'producing' (entity is the reaction's output) or
                      'consuming' (entity is the reaction's input)
    """
    from src.neo4j_connector import (
        get_pathway_participating_entities,
        get_pathway_entity_reactions,
    )

    network_uuids: Set[str] = set()
    network_uuids.update(pathway_logic_network['source_id'].dropna().unique())
    network_uuids.update(pathway_logic_network['target_id'].dropna().unique())

    # stable_id of every entity directly addressable in the mapping.
    present_stids: Set[str] = set()
    uuid_keyed = True
    if reactome_id_to_uuid:
        sample_key = next(iter(reactome_id_to_uuid.keys()))
        uuid_keyed = '-' in str(sample_key)
        for k, v in reactome_id_to_uuid.items():
            entity_uuid, stid = (k, v) if uuid_keyed else (v, k)
            if entity_uuid in network_uuids:
                present_stids.add(str(stid))

    # reaction stId -> [reaction UUIDs present in the network]
    reaction_stid_to_uuids: Dict[str, List[str]] = {}
    for _, row in reaction_id_map.iterrows():
        ruuid = str(row['uid'])
        if ruuid in network_uuids:
            reaction_stid_to_uuids.setdefault(str(row['reactome_id']), []).append(ruuid)

    participating = get_pathway_participating_entities(pathway_id)
    missing = {e for e in participating if e not in present_stids}
    if not missing:
        pd.DataFrame(columns=['entity_stable_id', 'proxy_uuid', 'proxy_role']).to_csv(
            output_file, index=False)
        logger.info("Entity-reaction proxy mapping: no missing species to proxy")
        return

    # entity stId -> {'output': [reaction stIds], 'input': [reaction stIds]}
    entity_reactions = get_pathway_entity_reactions(pathway_id, list(missing))

    # deltasignal specs/186 amendment 2: under LNG_GENE_PRODUCT_BINDING a copy writes only the outputs its gene
    # encodes, so a producing copy proxies a species only when it writes that species (the entity, a variant of
    # it, or a member of it). Before, every copy wrote every output and the filter changes nothing.
    writes: Optional[Dict[str, Set[str]]] = None
    # A frame without edge types (the unit fixtures) says nothing about what a copy writes: no filter then.
    if env_flag("LNG_GENE_PRODUCT_BINDING") and 'edge_type' in pathway_logic_network.columns:
        uuid_to_stid = {str(k): str(v) for k, v in reactome_id_to_uuid.items()} if uuid_keyed else \
            {str(v): str(k) for k, v in reactome_id_to_uuid.items()}
        writes = {}
        out_edges = pathway_logic_network[pathway_logic_network['edge_type'] == 'output']
        for src, tgt in zip(out_edges['source_id'], out_edges['target_id']):
            writes.setdefault(str(src), set()).add(uuid_to_stid.get(str(tgt), ''))

    rows: List[Dict[str, str]] = []
    for entity_stid in missing:
        roles = entity_reactions.get(entity_stid, {})
        # Prefer producing reactions; fall back to consuming if none are present.
        for role_name, rel_key in (('producing', 'output'), ('consuming', 'input')):
            proxy_uuids: List[str] = []
            for rxn_stid in roles.get(rel_key, []):
                proxy_uuids.extend(reaction_stid_to_uuids.get(str(rxn_stid), []))
            if writes is not None and role_name == 'producing' and proxy_uuids:
                kept = [u for u in proxy_uuids if _copy_writes(writes.get(u, ()), str(entity_stid))]
                proxy_uuids = kept or proxy_uuids      # no copy names it: keep them all, as before
            if proxy_uuids:
                for puuid in dict.fromkeys(proxy_uuids):  # de-dup, keep order
                    rows.append({'entity_stable_id': str(entity_stid),
                                 'proxy_uuid': puuid,
                                 'proxy_role': role_name})
                break  # don't also emit consuming rows once producing matched

    out_df = pd.DataFrame(rows, columns=['entity_stable_id', 'proxy_uuid', 'proxy_role'])
    if not out_df.empty:
        out_df = out_df.sort_values(['entity_stable_id', 'proxy_uuid'])
    out_df.to_csv(output_file, index=False)
    n_entities = out_df['entity_stable_id'].nunique() if not out_df.empty else 0
    logger.info(
        f"Exported entity-reaction proxy mapping: {len(out_df)} rows "
        f"covering {n_entities} of {len(missing)} missing species"
    )


# ---------------------------------------------------------------------------
# Schema-backed provenance exports (see schema/logic_network.linkml.yaml)
# ---------------------------------------------------------------------------
def _uuid_to_stable_id_map(pathway_logic_network: pd.DataFrame,
                           uuid_mapping: Dict[str, str]) -> Dict[str, str]:
    """uuid -> node string id (stId or ``{parent}::variant::{members}``).

    ``uuid_mapping`` (reactome_id_to_uuid) can be stored either direction; detect
    it the same way :func:`export_uuid_to_reactome_mapping` does.
    """
    all_uuids: Set[str] = set()
    all_uuids.update(pathway_logic_network["source_id"].dropna().astype(str).unique())
    all_uuids.update(pathway_logic_network["target_id"].dropna().astype(str).unique())
    out: Dict[str, str] = {}
    if uuid_mapping:
        sample = next(iter(uuid_mapping.keys()))
        uuid_keyed = isinstance(sample, str) and sample.count("-") >= 4 and "::" not in sample
        if uuid_keyed:
            for u, s in uuid_mapping.items():
                if str(u) in all_uuids:
                    out[str(u)] = str(s)
        else:
            for s, u in uuid_mapping.items():
                if str(u) in all_uuids:
                    out[str(u)] = str(s)
    return out


_sets_chosen_cache: Dict[str, tuple] = {}


def _derive_sets_and_chosen(parent_complex: str, member_leaves: Set[str]) -> tuple:
    """(source_set_ids, chosen_member_ids) for a set_variant, from Neo4j."""
    if parent_complex in _sets_chosen_cache:
        sets, chooser = _sets_chosen_cache[parent_complex]
    else:
        from src.neo4j_connector import get_labels, get_complex_components, get_set_members
        sets = []
        chooser = {}
        try:
            comps = get_complex_components(parent_complex)
        except Exception:
            comps = {}
        for m in comps:
            try:
                labels = get_labels(m)
            except Exception:
                continue
            if any(lbl in labels for lbl in ("EntitySet", "DefinedSet", "CandidateSet")):
                sets.append(str(m))
                for sm in get_set_members(m):
                    chooser.setdefault(str(m), []).append(
                        (str(sm), frozenset(get_terminal_components(sm)))
                    )
        _sets_chosen_cache[parent_complex] = (sets, chooser)
    chosen: List[str] = []
    for _set_id, options in chooser.items():
        for sm_id, sm_leaves in options:
            if sm_leaves & member_leaves:
                chosen.append(sm_id)
    return sets, chosen


_NODE_COLUMNS = ["uuid", "node_kind", "diagram_entity_id", "compartment",
                 "member_leaves", "source_sets", "chosen_members"]


def export_nodes(pathway_logic_network: pd.DataFrame,
                 reaction_id_map: pd.DataFrame,
                 uuid_mapping: Dict[str, str],
                 output_file: str) -> None:
    """Write nodes.csv — one row per node (see schema class ``Node``)."""
    rows = node_rows(pathway_logic_network, reaction_id_map, uuid_mapping)
    pd.DataFrame(rows, columns=_NODE_COLUMNS).to_csv(output_file, index=False)
    logger.info(f"Exported {len(rows)} nodes with provenance: {output_file}")


def node_rows(pathway_logic_network: pd.DataFrame,
              reaction_id_map: pd.DataFrame,
              uuid_mapping: Dict[str, str]) -> List[Dict[str, Any]]:
    """The rows of nodes.csv.

    Provenance is derived post-hoc from the node id string, the edge topology,
    and Neo4j: node_kind, diagram_entity_id (the stId a diagram renders — parent
    complex for a variant), member_leaves, and the set decomposition.
    """
    from src.neo4j_connector import get_labels
    uuid_to_str = _uuid_to_stable_id_map(pathway_logic_network, uuid_mapping)
    vr_uids = set(reaction_id_map["uid"].astype(str))
    vr_to_reaction = dict(zip(reaction_id_map["uid"].astype(str),
                              reaction_id_map["reactome_id"].astype(str)))

    incoming_types: Dict[str, Set[str]] = {}
    has_outgoing: Set[str] = set()
    for _, e in pathway_logic_network.iterrows():
        s, t = e.get("source_id"), e.get("target_id")
        if pd.notna(s):
            has_outgoing.add(str(s))
        if pd.notna(t):
            incoming_types.setdefault(str(t), set()).add(str(e.get("edge_type")))

    all_uuids = set(uuid_to_str) | (vr_uids & (has_outgoing | set(incoming_types)))
    rows: List[Dict[str, Any]] = []
    for u in sorted(all_uuids):
        kind = "other"; diagram = None
        members: List[str] = []; sets: List[str] = []; chosen: List[str] = []
        if u in vr_uids and u not in uuid_to_str:
            kind, diagram = "reaction", vr_to_reaction.get(u)
        else:
            s = uuid_to_str.get(u)
            if s is None:
                pass
            elif s.endswith("::pool"):
                # specs/046 D5: the entity as a whole, fed by its variants
                kind, diagram = "variant_pool", s[:-len("::pool")]
            elif "::variant::" in s:
                kind = "set_variant"
                from src.variant_keys import is_variant_key, parse_variant_key, variant_leaves, variant_parts
                if is_variant_key(s):
                    # specs/046: member_leaves are the variant's terminal
                    # leaves (what a gene resolves through); the slots and the
                    # members chosen in them are read from the key itself.
                    diagram, choice = parse_variant_key(s)
                    members = sorted(m for m in variant_leaves(s) if m.startswith("R-"))
                    sets, chosen = sorted(choice), sorted(set(choice.values()))
                else:
                    diagram, members = variant_parts(s)
                    members = [m for m in members if m.startswith("R-")]
                    sets, chosen = _derive_sets_and_chosen(diagram, set(members))
            else:
                diagram = s
                inc = incoming_types.get(u, set())
                if "dissociation" in inc and u not in has_outgoing:
                    kind, members = "dissociation_sink", [s]
                elif "set_member" in inc:
                    # LNG_SET_POOL (specs/033): the set itself, fed by its members.
                    kind = "set_pool"
                    try:
                        members = sorted(get_terminal_components(s))
                    except Exception:
                        members = [s]
                else:
                    try:
                        labels = get_labels(s)
                    except Exception:
                        labels = []
                    if "Complex" in labels:
                        kind = "simple_complex"
                        try:
                            members = sorted(get_terminal_components(s))
                        except Exception:
                            members = [s]
                    else:
                        kind, members = "simple_entity", [s]
        rows.append({
            "uuid": u,
            "node_kind": kind,
            "diagram_entity_id": diagram,
            "compartment": None,
            "member_leaves": "|".join(members),
            "source_sets": "|".join(sets),
            "chosen_members": "|".join(chosen),
        })
    return rows


def export_node_reaction_context(entity_uuid_registry: Dict[tuple, str],
                                 reaction_id_map: pd.DataFrame,
                                 catalyst_regulator_map: pd.DataFrame,
                                 output_file: str,
                                 logic_network: Optional[pd.DataFrame] = None) -> None:
    """Write node_reaction_context.csv — (node, reaction, role) location rows.

    Catalyst and regulator rows are read from the emitted network, NOT from
    ``catalyst_regulator_map``. Those fetch rows carry the UNDECOMPOSED PARENT
    entity's uuid, while ``append_regulators`` decomposes each catalyst and
    regulator to its terminal members and wires the edges from the member
    uuids. Exporting the parent therefore named a node that does not exist:
    measured on the ten-pathway catalog, 100% of 2,228 catalyst rows and 100%
    of 1,018 regulator rows were orphaned — 31.3% of the export, and exactly
    the two roles that carry the causality — while input and output were
    clean at 0%. That is issue #67.

    Deriving these rows from the network instead makes the export correct by
    construction: it reports what was actually wired rather than what was
    fetched. Catalyst and regulator edges carry no ``edge_reaction_id``, but
    their TARGET is the virtual-reaction node, so the reaction is recovered
    through ``reaction_id_map`` the same way the input/output rows do it.
    """
    vr_to_reaction = dict(zip(reaction_id_map["uid"].astype(str),
                              reaction_id_map["reactome_id"].astype(str)))
    seen: Set[tuple] = set()
    rows: List[Dict[str, Any]] = []

    for (eid, vr_uid, role), node_uuid in (entity_uuid_registry or {}).items():
        rid = vr_to_reaction.get(str(vr_uid))
        if rid is None or role not in ("input", "output"):
            continue
        key = (str(node_uuid), rid, role)
        if key in seen:
            continue
        seen.add(key)
        rows.append({"context_node": str(node_uuid), "reaction_id": rid, "role": role})

    has_cr = catalyst_regulator_map is not None and not catalyst_regulator_map.empty
    if has_cr and logic_network is None:
        # Falling back to the fetch rows here would silently restore #67.
        raise ValueError(
            "export_node_reaction_context needs the logic network to place "
            "catalyst and regulator nodes; the catalyst_regulator_map holds "
            "undecomposed parent uuids that are absent from the network (#67)."
        )
    if logic_network is not None and not logic_network.empty:
        for _, e in logic_network.iterrows():
            role = str(e.get("edge_type") or "")
            if role not in ("catalyst", "regulator"):
                continue
            # Distinct names from the registry loop above, whose `node_uuid`
            # and `rid` are already narrowed to str; rebinding them with
            # DataFrame values (Any | None) is a type error, not a style
            # preference.
            edge_node = e.get("source_id")
            edge_reaction = vr_to_reaction.get(str(e.get("target_id")))
            if pd.isna(edge_node) or edge_reaction is None:
                continue
            key = (str(edge_node), edge_reaction, role)
            if key in seen:
                continue
            seen.add(key)
            rows.append({"context_node": str(edge_node),
                         "reaction_id": edge_reaction, "role": role})

    # A context row naming a node that is not in the network is meaningless to
    # every consumer, so refuse to write one rather than shipping it quietly.
    if logic_network is not None and not logic_network.empty:
        live = set(logic_network["source_id"].astype(str)) | set(
            logic_network["target_id"].astype(str))
        orphaned = [r for r in rows if r["context_node"] not in live]
        if orphaned:
            by_role = Counter(r["role"] for r in orphaned)
            raise ValueError(
                f"{len(orphaned)} of {len(rows)} context rows name nodes absent "
                f"from the logic network (by role: {dict(by_role)}). Refusing to "
                f"write {output_file}."
            )

    cols = ["context_node", "reaction_id", "role"]
    pd.DataFrame(rows, columns=cols).to_csv(output_file, index=False)
    logger.info(f"Exported {len(rows)} node-reaction-context rows: {output_file}")


def export_containment(reactome_id_to_uuid: Dict[str, str],
                       output_file: str) -> None:
    """Write containment.csv — which entities each node contains.

    A consumer perturbing a gene needs to reach every node that gene is part
    of, and a consumer reading a protein needs every node that protein is part
    of. Today the generator answers that by INVENTING GRAPH: boundary complexes
    get synthetic `assembly` edges so a subunit can be perturbed through one,
    and `dissociation` edges to a freshly minted per-occurrence "readout sink"
    node so a subunit can be read out of one. That sink has no referent in
    Reactome — it is not the protein, it is a stub standing in for it — and the
    pair together are 23.3% of every edge in the catalog.

    Containment is a FACT, not an edge. Reactome records that complex AB has
    component A; it does not assert that A causally drives AB. Shipping the
    fact lets a consumer select nodes by what they contain, and lets the
    generator stop manufacturing causal edges out of structural ones.

    This follows the cofactors.csv precedent exactly: the knowledge travels with
    the bundle, pinned to the release, so nothing downstream keeps a copy that
    silently goes stale.

    Output CSV columns:
        - stable_id: a Reactome entity appearing in this network
        - contains_stable_id: an entity inside it (a complex's components, a
          set's members, recursively to the leaves). Every entity contains
          ITSELF, so "which entities contain X" needs no special case.
        - reactome_release: the release this was derived from

    To reach nodes: join contains_stable_id -> stable_id -> uuid through
    stid_to_uuid_mapping.csv, which ships beside this file.
    """
    from src.reaction_generator import get_terminal_components
    from src.neo4j_connector import get_reactome_release

    release: Optional[int]
    try:
        release = get_reactome_release()
    except Exception:  # noqa: BLE001 - the file is still useful without it
        release = None

    # One Neo4j walk per distinct stable id, not per uuid: a stable id with 40
    # positional copies would otherwise pay 40 times for the same answer.
    leaves_by_stid: Dict[str, Set[str]] = {}
    for stid in {str(v) for v in reactome_id_to_uuid.values() if v}:
        # A failed lookup raises: treating it as "contains only itself" put a
        # wrong row in containment.csv, which the consumer's default model
        # reads (code review 2026-10-02).
        if stid.endswith("::pool"):
            # specs/046 D5: a pool stands for its whole entity
            leaves = get_terminal_components(stid[:-len("::pool")])
        elif "::variant::" in stid and "=" in stid:
            # specs/046: a variant contains only what its copy CHOSE: its
            # chosen members, their leaves, and nothing of the alternatives.
            from src.variant_keys import variant_leaves, variant_parts
            leaves = set(variant_parts(stid)[1]) | variant_leaves(stid)
        else:
            leaves = get_terminal_components(stid)
        leaves_by_stid[stid] = {str(x) for x in leaves} | {stid}

    # Keyed by STABLE ID, not uuid. Containment is a property of the entity, not
    # of where it happens to sit in this pathway, and a stable id with 40
    # positional copies would otherwise repeat the same fact 40 times — the
    # uuid-keyed version of this file was 3.3x the size of the network itself.
    # Consumers join through stid_to_uuid_mapping.csv, which already ships, the
    # same way cofactors.csv is consumed.
    rows = []
    for stid in sorted(leaves_by_stid):
        for contained in sorted(leaves_by_stid[stid]):
            rows.append({"stable_id": stid, "contains_stable_id": contained,
                         "reactome_release": release})
    pd.DataFrame(rows, columns=["stable_id", "contains_stable_id",
                                "reactome_release"]).to_csv(output_file, index=False)
    composite = sum(1 for v in leaves_by_stid.values() if len(v) > 1)
    logger.info(f"Containment: {len(rows)} rows, {composite} composite entities "
                f"of {len(leaves_by_stid)} distinct")


_STRUCTURE_RELATION = {"hasComponent": "component", "hasMember": "member",
                       "hasCandidate": "candidate"}


def export_containment_structure(reactome_id_to_uuid: Dict[str, str],
                                 output_file: str) -> None:
    """Write containment_structure.csv: what each entity is made of, ONE level
    at a time, with the kind of relation (deltasignal specs/044).

    containment.csv flattens to leaves, so it cannot say whether a protein is a
    required component of a complex or one alternative of a set inside it; a
    consumer reading it would make every alternative required (LNG code review
    2026-10-02, F7). This file is Reactome's own structure, unflattened and
    with no generator rule applied (modifier sets are walked like any other):

        - parent_stable_id, parent_type: the container and its class
          (Complex, DefinedSet, CandidateSet, OpenSet, Polymer, ...)
        - child_stable_id
        - relation: component (Complex hasComponent), member (set hasMember),
          candidate (CandidateSet hasCandidate)
        - stoichiometry: for a component; empty for set membership
        - reactome_release

    Every entity in the network and everything below it is walked.
    """
    from src.neo4j_connector import get_graph, get_reactome_release
    release = get_reactome_release()
    graph = get_graph()
    rows = []
    seen: Set[str] = set()
    from src.variant_keys import variant_parts
    roots: Set[str] = set()
    for v in reactome_id_to_uuid.values():
        if v:
            parent, chosen = variant_parts(str(v))
            roots |= {parent, *chosen}
    frontier: List[str] = sorted(roots)
    while frontier:
        seen.update(frontier)
        found = graph.run(
            """UNWIND $ids AS id
               MATCH (p:PhysicalEntity {stId: id})-[r:hasComponent|hasMember|hasCandidate]->(c:PhysicalEntity)
               RETURN p.stId AS parent, [l IN labels(p) WHERE l IN ['Complex','DefinedSet','CandidateSet',
                      'OpenSet','EntitySet','Polymer']] AS ptype,
                      c.stId AS child, type(r) AS rel, r.stoichiometry AS stoich""",
            ids=frontier).data()
        nxt: Set[str] = set()
        for r in found:
            ptype = [t for t in r["ptype"] if t != "EntitySet"] or r["ptype"] or [""]
            relation = _STRUCTURE_RELATION[r["rel"]]
            rows.append({"parent_stable_id": r["parent"], "parent_type": ptype[0],
                         "child_stable_id": r["child"], "relation": relation,
                         "stoichiometry": r["stoich"] if relation == "component" else None,
                         "reactome_release": release})
            if r["child"] not in seen:
                nxt.add(r["child"])
        frontier = sorted(nxt)
    df = pd.DataFrame(rows, columns=["parent_stable_id", "parent_type", "child_stable_id",
                                     "relation", "stoichiometry", "reactome_release"])
    df = df.drop_duplicates().sort_values(["parent_stable_id", "relation", "child_stable_id"])
    df["stoichiometry"] = df["stoichiometry"].astype("Int64")
    df.to_csv(output_file, index=False)
    logger.info(f"Containment structure: {len(df)} rows over {len(seen)} entities")


def export_cofactors(pathway_logic_network: pd.DataFrame,
                     reactome_id_to_uuid: Dict[str, str],
                     output_file: str) -> None:
    """Write cofactors.csv — which nodes in THIS network are metabolic cofactors.

    The network keeps every participant Reactome records, cofactors included:
    the generator represents pathways as curators intended. But a consumer
    deciding whether a perturbation may travel through ATP needs to know which
    nodes those are, and that knowledge must travel WITH the artifacts. A
    consumer holding its own copy of the list is a copy that silently goes
    stale — the generator and DeltaSignal each kept one and they had diverged,
    with six of thirteen entries on this side stale or mislabelled before the
    set was derived rather than typed.

    So the list ships in the bundle. Pull a pathway out of S3 and it carries
    its own answer, pinned to the release it was generated from.

    Output CSV columns:
        - stable_id: the Reactome stable ID of the cofactor species
        - molecule: which cofactor it is (ATP, NAD+, Pi, …)
        - chebi_id: the ChEBI identifier the membership was derived from
        - name: the release's display name, including compartment
        - in_network: 1 if this species appears as a node in this pathway
        - reactome_release: the release this was derived from

    Every known cofactor is listed, not only those present, so a consumer can
    tell an empty intersection from a missing file. The file is written even
    when the pathway contains none.
    """
    from src.neo4j_connector import get_cofactor_species, get_reactome_release

    species = get_cofactor_species()
    release = get_reactome_release()

    # `reactome_id_to_uuid` can be stored in either direction, and one stable
    # id routinely maps to SEVERAL uuids (that is the positional-decomposition
    # silo — GPVI carries four separate GTP nodes). Both facts break a naive
    # `for stable_id, uuid in mapping.items()` scan: the wrong direction marks
    # every row absent, and the right one still undercounts a split entity.
    # `_uuid_to_stable_id_map` already solves both and is what the other
    # exporters use.
    present: set[str] = set()
    if not pathway_logic_network.empty:
        for node_id in _uuid_to_stable_id_map(
                pathway_logic_network, reactome_id_to_uuid).values():
            # A set_variant node is "{parent}::variant::{members}"; a cofactor
            # is always a plain stId, so the split is a cheap exact match.
            present.add(node_id)

    present_count = sum(1 for e in species if e["stable_id"] in present)
    rows = [
        {
            "stable_id": entry["stable_id"],
            "molecule": entry["molecule"],
            "chebi_id": entry["chebi_id"],
            "name": entry["name"],
            "in_network": 1 if entry["stable_id"] in present else 0,
            "reactome_release": release if release is not None else "",
        }
        for entry in species
    ]
    pd.DataFrame(rows, columns=["stable_id", "molecule", "chebi_id", "name",
                                "in_network", "reactome_release"]).to_csv(
        output_file, index=False)
    logger.info(
        f"Exported {len(rows)} cofactor species "
        f"({present_count} present in this network) to {output_file}")


def export_drugs(pathway_logic_network: pd.DataFrame,
                 reactome_id_to_uuid: Dict[str, str],
                 output_file: str) -> None:
    """Write drugs.csv: which entities in THIS network are drug-derived.

    Reactome curates drug actions inside signalling pathways (MAP2K inhibitors
    in the RAF/MAP kinase cascade, PARP inhibitors in DNA repair). The network
    keeps them, since they are curated. A consumer modelling a cell WITHOUT the
    drug needs to know which nodes they are, and, as with cofactors.csv, that
    knowledge travels with the artifacts (deltasignal specs/032).

    Only entities present in the network are listed (a release has thousands).
    The file is written even when there are none, so a consumer can tell "no
    drugs here" from "a bundle that predates this file".

    Output CSV columns: stable_id, schema_class, name, reactome_release.
    """
    from src.neo4j_connector import get_drug_entities
    _export_derived(pathway_logic_network, reactome_id_to_uuid, output_file,
                    get_drug_entities, "drug-derived")


def export_pathogens(pathway_logic_network: pd.DataFrame,
                     reactome_id_to_uuid: Dict[str, str],
                     output_file: str) -> None:
    """Write pathogens.csv: which entities in THIS network are pathogen-derived
    (deltasignal specs/048), by the rule of
    :func:`src.neo4j_connector.get_pathogen_entities`. Reactome curates
    host-pathogen interactions inside human pathways (the SARS-CoV-2
    N:M:PDPK1 complex inhibits AKT T308 phosphorylation in PIP3 signalling); a
    consumer modelling an uninfected cell holds them at baseline, as it holds
    drugs. Same columns, variant resolution and always-written rule as
    drugs.csv.
    """
    from src.neo4j_connector import get_pathogen_entities
    _export_derived(pathway_logic_network, reactome_id_to_uuid, output_file,
                    get_pathogen_entities, "pathogen-derived")


def export_rnas(pathway_logic_network: pd.DataFrame,
               reactome_id_to_uuid: Dict[str, str],
               output_file: str) -> None:
    """Write rnas.csv: which entities in THIS network are RNA species (deltasignal
    specs/100), by :func:`src.neo4j_connector.get_rna_entities`. A consumer joins
    node copies of one RNA (a root mRNA copy reads the copy transcription makes).
    Same columns and always-written rule as drugs.csv and pathogens.csv."""
    from src.neo4j_connector import get_rna_entities
    # only nodes that ARE an RNA species: a variant of a complex that chose an RNA
    # member (a miR-26A RISC) is a complex, not the RNA (the drug rule's member
    # clause would list it; the first variant build listed 2,393 such rows)
    _export_derived(pathway_logic_network, reactome_id_to_uuid, output_file,
                    get_rna_entities, "RNA", by_member=False)


def export_leaf_refs(nodes_file: str, output_file: str) -> None:
    """Write leaf_refs.csv (deltasignal specs/107): every leaf named in the
    ``member_leaves`` of ``nodes_file`` (this bundle's nodes.csv) that has a
    reference entity, with that reference entity's stable id, so a consumer can tell
    that GRIP2 at the plasma membrane and GRIP2 in the cytosol are one protein, and
    the leaf's modified residues (``modifications``, empty when it has none;
    amendment 1), so a consumer can tell a compartment copy from a modified form.
    Always written (a header alone when no leaf has a reference entity), so a
    missing file means an older bundle, not "no references"."""
    from src.neo4j_connector import get_leaf_references, get_leaf_modifications
    leaves: set[str] = set()
    nodes = pd.read_csv(nodes_file, dtype=str, keep_default_na=False)
    for v in nodes.get("member_leaves", pd.Series(dtype=str)):
        leaves.update(x for x in str(v).split("|") if x)
    refs = get_leaf_references(leaves)
    mods = get_leaf_modifications(set(refs)) if refs else {}
    rows = [{"leaf_stid": leaf, "reference_stid": refs[leaf], "modifications": mods.get(leaf, "")}
            for leaf in sorted(refs)]
    pd.DataFrame(rows, columns=["leaf_stid", "reference_stid", "modifications"]).to_csv(output_file, index=False)
    logger.info(f"Exported {len(rows)} leaf references to {output_file}")


def _export_derived(pathway_logic_network: pd.DataFrame,
                    reactome_id_to_uuid: Dict[str, str],
                    output_file: str, finder, label: str, by_member: bool = True) -> None:
    """The node listing shared by drugs.csv and pathogens.csv. ``finder`` maps
    stable ids to {stId: {"schema_class", "name"}} for the derived ones."""
    from src.neo4j_connector import get_reactome_release

    node_ids: set[str] = set()
    if not pathway_logic_network.empty:
        node_ids = {str(n) for n in _uuid_to_stable_id_map(
            pathway_logic_network, reactome_id_to_uuid).values()}

    # A set_variant node id is "{parent}::variant::{m1}_{m2}...", and that exact
    # string is what a consumer reads as the node's stable id
    # (stid_to_uuid_mapping.csv), so it is what must be listed (review of PR
    # #98). A variant is drug-derived if its parent is, or if a member it
    # CHOSE is: a variant that picks the drug out of a mixed set is the drug.
    from src.variant_keys import variant_parts

    def parts(node_id: str):
        return variant_parts(node_id)

    wanted = set()
    for n in node_ids:
        parent, members = parts(n)
        wanted.add(parent)
        wanted.update(members)
    derived = finder(wanted)
    release = get_reactome_release()
    rows = []
    for n in sorted(node_ids):
        parent, members = parts(n)
        hit = parent if parent in derived else \
            (next((m for m in members if m in derived), None) if by_member else None)
        if hit is None:
            continue
        rows.append({"stable_id": n, "schema_class": derived[hit]["schema_class"],
                     "name": derived[hit]["name"],
                     "reactome_release": release if release is not None else ""})
    pd.DataFrame(rows, columns=["stable_id", "schema_class", "name", "reactome_release"]).to_csv(
        output_file, index=False)
    logger.info(f"Exported {len(rows)} {label} entities to {output_file}")


POOL_MAX_STEPS = 6          # a state -> intermediates -> state path longer than this is dropped
POOL_PATH_BUDGET = 20000    # a pool with more paths (node + reaction sequences) than this is dropped and counted
POOL_STATS_KEYS = ("pools", "states", "intermediates", "paths", "multi_step_pools", "long_paths_dropped",
                   "shared_nodes_dropped", "ties", "carriers", "autocat_source", "autocat_product",
                   "autocat_other", "carrier_loops", "no_path_pools", "off_path_intermediates",
                   "off_path_states", "ambiguous_copies", "budget_dropped", "merged_proteins", "copy_rows",
                   "carrier_conflicts", "nonregenerating_paths", "oriented_by_activity", "activity_fallbacks",
                   "carrier_loop_sets", "carrier_loops_closed", "carrier_loop_forms", "carrier_loop_conflicts")


def find_pools(pathway_logic_network: pd.DataFrame, reaction_id_map: pd.DataFrame,
               uuid_mapping: Dict[str, str], steps, profiles: Dict[str, Dict[str, Any]],
               donor_reactions: Optional[Set[str]] = None,
               set_members: Optional[Dict[str, Set[str]]] = None,
               stats: Optional[Dict[str, int]] = None,
               carrier_loops: Optional[List[Tuple]] = None):
    """Modification-cycle pools at NODE level (deltasignal specs/039 amendment 2).

    ``steps`` are the pathway's R-steps at stId level, ``(reaction, R, input
    form, output form, enzyme_driven)``: a reaction whose exactly one input and
    exactly one output contain the reference entity R, both at stoichiometry 1,
    and which differ (see :func:`r_steps`). ``profiles`` is
    :func:`get_form_profiles` over every node's entity (and a variant's chosen
    members); ``set_members`` says which nodes a set-valued participant became.

    A step exists at node level only as a reaction node whose R-containing
    input node and output node map to the step's forms (the node's entity, its
    variant parent, or a member of the step's set). Per R, the R-graph over
    form nodes is condensed. In a strongly connected set with >= 2 forms, the
    CORE is the proteins every form carries; only a form made of exactly the
    core (small molecules allowed) can be a state, and the set is a pool only
    if its core-only forms carry >= 2 modification signatures (amendment 3;
    one signature is a carrier loop: an enzyme's E -> E:S -> E, and a set
    whose forms differ only by what else is bound is not a pool). In each
    signature the core-only forms with the fewest non-small slots are states,
    the rest intermediates. Transitions are
    simple directed paths state -> intermediates* -> another state of at most
    ``POOL_MAX_STEPS`` steps, longer ones dropped and counted. A multi-step
    path is kept only if every non-R entity a step consumes (a non-small input
    other than the step's source form; ubiquitin is a donor) is output again
    by a step of the same path, so the enzyme is regenerated (amendment 5);
    failing paths are dropped and counted (``nonregenerating_paths``), and a
    pool whose remaining states do not reach one another through kept paths,
    or has fewer than two, is dropped and counted (``no_path_pools``). A path's
    identity is its node sequence plus the reaction stId at each step; the
    reaction NODES of that stId between the step's two nodes (variant and set
    copies) are the step's parallel copies and are listed one row each, so a
    consumer reads a step as the mean of its copies and a path as the product
    of its steps. Different reactions between the same two nodes (GEF
    exchange beside intrinsic exchange) stay different paths, since each is
    weighed on its own as enzyme-driven or not. A pool with more than
    ``POOL_PATH_BUDGET`` paths is dropped and counted (``budget_dropped``). The base state is the
    resting, INACTIVE form (amendment 6): a state is active if it has a
    ``catalyst`` or positive ``regulator`` edge into a reaction node that is
    not one of the pool's own steps, directly or through a set-pool node it
    feeds by a ``set_member`` edge (a member of a set-valued catalyst); with exactly one active state the base is
    the other state (two states) or the non-active state furthest from it in
    the state graph (more; a tie falls back). Under ``LNG_POOL_ACTIVE_VIA=
    made_from`` (amendment 7) a state is also active if an input edge from it
    enters a non-step reaction whose output acts that way on another non-step
    reaction. Otherwise amendment 1 decides
    (residues, then the donor-consuming direction, then components; undecided
    pools fall back to the smaller stId and are counted). Counted as
    ``oriented_by_activity`` and ``activity_fallbacks``. Pools identical for
    several R (the members of one set travelling together) are one pool; a node
    claimed by two DIFFERENT pools is removed from both, everything is
    recomputed, and the node is counted. Carriers are the enzyme's free-form
    nodes (a joining input of an enzyme-driven step, containing a protein and
    not R, that a step of the pool releases) with the reaction nodes releasing
    them; a carrier that any pool manages (state, intermediate or step
    node) is excluded and counted (``carrier_conflicts``).

    Returns (forms, transitions, carriers):
      forms:       [(pool_id, node_uuid, stable_id, role, is_base)], role state | intermediate
      transitions: [(pool_id, path_id, step, source_uuid, target_uuid, reaction_uuid, reaction_stid, enzyme_driven)]
                   one row per (path, step, copy): rows sharing (pool_id, path_id, step) have the same
                   source, target and reaction_stid and differ in reaction_uuid. ``enzyme_driven`` is the
                   STEP's flag; a path is enzyme-driven if any step is.
      carriers:    [(pool_id, carrier_uuid, release_reaction_uuid)]
    ``carrier_loops``, when given a list, receives the carrier loops (deltasignal
    specs/049): each R-form set rejected above as a carrier loop on the first
    pass, de-duplicated across R. One row per (loop, free form, loop source):
    ``(loop_id, r, closed, free_uuid, free_stid, loop_source_uuid)``. A free form
    is a loop node whose proteins are exactly the loop's core; a loop source is
    a node inside the loop (a step reaction node, a form of the loop, or a plain
    node a step writes that variant_split hands to a form) with a positive
    in-edge into that free form (any type but input, catalyst and regulator).
    The loop is closed when no form of it has such an in-edge from outside the
    loop. Free forms and conflicts are counted once per node, and a (free form,
    source) pair in several loops is closed if any of them is. A free form that a pool manages (state, intermediate,
    step node or carrier) is not listed (``carrier_loop_conflicts``).
    ``stats`` receives the counts in ``POOL_STATS_KEYS``; the autocatalysis
    counts are distinct (reaction node, catalyst) pairs where a form of the pool
    catalyses a step of its own pool, split by whether the catalyst is the
    step's source form, its product form, or another form.
    """
    import networkx as nx  # type: ignore[import-untyped]
    stats = stats if stats is not None else {}
    for k in POOL_STATS_KEYS:
        stats[k] = 0
    donor_reactions = donor_reactions or set()
    set_members = set_members or {}
    steps = list(steps)
    if pathway_logic_network.empty or not steps:
        return [], [], []
    ent = _uuid_to_stable_id_map(pathway_logic_network, uuid_mapping)
    vr = {str(u): str(r) for u, r in zip(reaction_id_map["uid"], reaction_id_map["reactome_id"])}
    ins: Dict[str, Dict[str, float]] = {}
    outs: Dict[str, Dict[str, float]] = {}
    cats: Dict[str, Set[str]] = {}
    acts: Dict[str, Set[str]] = {}     # node -> reaction nodes it catalyses or positively regulates
    set_pools_of: Dict[str, Set[str]] = {}   # member node -> the set-pool nodes it feeds (specs/033)
    feeds: Dict[str, Set[str]] = {}          # node -> reaction nodes it is an input of
    into: Dict[str, Set[str]] = {}           # entity node -> sources of its entity-level in-edges (specs/049)
    pool_members: Dict[str, Set[str]] = {}   # pool node -> the member nodes feeding it (specs/048 B1)
    split_to: Dict[str, Set[str]] = {}       # plain output node -> the variants it is split to (specs/048 B1)
    join_members = env_flag("LNG_POOL_JOIN_MEMBERS")
    regen_by_protein = pool_regen() == "protein"
    active_via = pool_active_via()
    # deltasignal specs/068: a specialization bridge is the same species under
    # another id, so under `twin` it is not supply that opens a carrier loop
    from src.specialization import EDGE_TYPE as SPECIALIZATION_EDGE, specialization_closed_mode
    spec_twin = specialization_closed_mode() == "twin"
    has_st = "stoichiometry" in pathway_logic_network.columns
    for _, e in pathway_logic_network.iterrows():
        s, t, et = str(e["source_id"]), str(e["target_id"]), e.get("edge_type")
        st = 1.0
        if has_st:
            try:
                st = float(e["stoichiometry"])
            except (TypeError, ValueError):
                st = 1.0
            if st != st:  # NaN
                st = 1.0
        if et == "input" and t in vr:
            ins.setdefault(t, {})[s] = st
        elif et == "output" and s in vr:
            outs.setdefault(s, {})[t] = st
        elif et == "catalyst" and t in vr:
            cats.setdefault(t, set()).add(s)
            acts.setdefault(s, set()).add(t)
        elif et == "regulator" and t in vr and str(e.get("pos_neg", "pos")) == "pos":
            acts.setdefault(s, set()).add(t)
        elif et == "set_member":
            set_pools_of.setdefault(s, set()).add(t)
        if et in ("set_member", "variant_pool"):
            pool_members.setdefault(t, set()).add(s)
        elif et == "variant_split":
            split_to.setdefault(s, set()).add(t)
        if et == "input" and t in vr:
            feeds.setdefault(s, set()).add(t)
        if et not in ("input", "catalyst", "regulator", "depletion") and t not in vr \
                and not (et == SPECIALIZATION_EDGE and spec_twin):
            # every positive in-edge into an entity counts as supply: output,
            # variant_split/variant_pool/set_member, and the flagged derived
            # classes (diagram_bridge, composition, handoff) when present
            into.setdefault(t, set()).add(s)
    copies: Dict[str, List[str]] = {}
    for u, r in vr.items():
        copies.setdefault(r, []).append(u)

    def parts(u: str) -> Tuple[str, List[str]]:
        from src.variant_keys import variant_parts
        return variant_parts(ent.get(u, ""))

    def pe_of(u: str) -> str:
        return parts(u)[0]

    prot_cache: Dict[str, frozenset] = {}

    def proteins(u: str) -> frozenset:
        if u not in prot_cache:
            parent, members = parts(u)
            if not members:
                out = set(profiles.get(parent, {}).get("proteins", ()))
            else:
                out = set(profiles.get(parent, {}).get("fixed", ()))
                for m in members:
                    out |= set(profiles.get(m, {}).get("proteins", ()))
            prot_cache[u] = frozenset(out)
        return prot_cache[u]

    def prof(u: str, key: str, default=0):
        return profiles.get(pe_of(u), {}).get(key, default)

    def sig(u: str, r):
        return profiles.get(pe_of(u), {}).get("sig", {}).get(r, frozenset())

    def maps(u: str, pe: str) -> bool:
        p = pe_of(u)
        return p == pe or p in set_members.get(pe, ())

    # uuid-level steps: (R, in node, out node, reaction node) -> (reaction stId, enzyme_driven)
    ustep: Dict[Tuple[Any, str, str, str], Tuple[str, bool]] = {}
    for rx, r, a, b, enz in steps:
        for rx_u in sorted(copies.get(rx, [])):
            cin = [u for u, st in ins.get(rx_u, {}).items() if st == 1 and maps(u, a) and r in proteins(u)]
            if join_members:
                # specs/048 B1: a step reading a pool node (variant_pool or
                # set_member target) starts from the pool's members that carry
                # R, so a cycle closed through the pool (MAPK3 released by
                # DUSPs re-entering R-HSA-169291::pool) is visible here as it
                # is to the solver.
                cin = sorted({m for u in cin for m in (
                    [m for m in sorted(pool_members[u]) if r in proteins(m)]
                    if u in pool_members else [u])})
            cout = [u for u, st in outs.get(rx_u, {}).items() if st == 1 and maps(u, b) and r in proteins(u)]
            if join_members:
                # and a step writing a plain node that variant_split edges hand
                # to its variants (a capped reaction's output) ends at those
                # variants that carry R: R-HSA-5672980 releases R-HSA-169289,
                # split to p-MAPK1 and p-MAPK3.
                cout = sorted({m for u in cout for m in (
                    [m for m in sorted(split_to[u]) if r in proteins(m)]
                    if u in split_to else [u])})
            if len(cin) != 1 or len(cout) != 1:
                if len(cin) > 1 or len(cout) > 1:
                    stats["ambiguous_copies"] += 1
                continue
            if cin[0] != cout[0]:
                ustep[(r, cin[0], cout[0], rx_u)] = (rx, bool(enz))
    if not ustep:
        return [], [], []
    first_loops: List[Tuple[Any, frozenset, frozenset, Set[str]]] = []   # (R, forms, core, step reaction nodes)

    def build(removed: Set[str]):
        local = {k: 0 for k in POOL_STATS_KEYS}

        def regenerates(path) -> bool:
            """Every non-R entity a step of the path consumes (a non-small input
            other than the step's source form; ubiquitin is a donor) is output
            again by a step of the path, compared by entity id so a released
            copy the uuids separated still counts. Small molecules are exempt
            as cofactors (ATP in, ADP out is a modification, not a partner
            lost)."""
            consumed: Set[str] = set()
            produced: Set[str] = set()
            for a_u, _, _, _, cp in path:
                for rx_u in cp:
                    eaten = [j for j in ins.get(rx_u, {})
                             if j != a_u and not prof(j, "small", False) and pe_of(j) not in _UBIQUITIN_STIDS
                             and not (join_members and a_u in pool_members.get(j, ()))]
                    if regen_by_protein:
                        # specs/048 B2: by the proteins carried, in any form
                        consumed |= {p for j in eaten for p in proteins(j)}
                        produced |= {p for o in outs.get(rx_u, {}) for p in proteins(o)}
                    else:
                        consumed |= {ent.get(j, "") for j in eaten}
                        produced |= {ent.get(o, "") for o in outs.get(rx_u, {})}
            if consumed <= produced:
                return True
            local["nonregenerating_paths"] += 1
            return False
        by_r: Dict[Any, List[Tuple[str, str, str, str, bool]]] = {}
        for (r, a_u, b_u, rx_u), (rs, enz) in ustep.items():
            if a_u in removed or b_u in removed or rx_u in removed:
                continue
            by_r.setdefault(r, []).append((a_u, b_u, rx_u, rs, enz))
        pools: Dict[tuple, Dict[str, Any]] = {}
        for r in sorted(by_r):
            g = nx.DiGraph()
            g.add_edges_from((a_u, b_u) for a_u, b_u, _, _, _ in by_r[r])
            for scc in nx.strongly_connected_components(g):
                if len(scc) < 2:
                    continue
                # amendment 3: the core is the proteins every form of the set carries;
                # only a form made of exactly the core (small molecules allowed) can
                # be a state, and the set is a pool only if such forms carry >= 2
                # signatures. An enzyme's loop has one core-only form: not a pool.
                core = frozenset.intersection(*(proteins(u) for u in scc))
                by_sig: Dict[frozenset, List[str]] = {}
                for u in scc:
                    if proteins(u) == core:
                        by_sig.setdefault(sig(u, r), []).append(u)
                if len(by_sig) < 2:
                    local["carrier_loops"] += 1
                    if not removed:
                        first_loops.append((r, frozenset(scc), core,
                                            {x for a_u, b_u, x, _, _ in by_r[r] if a_u in scc and b_u in scc}))
                    continue
                states: Set[str] = set()
                for members in by_sig.values():
                    fewest = min(prof(u, "slots") for u in members)
                    states |= {u for u in members if prof(u, "slots") == fewest}
                # a step is (source node, target node, reaction stId); the reaction
                # nodes of that stId between those nodes are its parallel copies
                copies_of: Dict[Tuple[str, str, str], List[str]] = {}
                enz_of: Dict[Tuple[str, str, str], bool] = {}
                for a_u, b_u, rx_u, rs, enz in sorted(by_r[r]):
                    if a_u in scc and b_u in scc:
                        copies_of.setdefault((a_u, b_u, rs), []).append(rx_u)
                        enz_of[(a_u, b_u, rs)] = enz_of.get((a_u, b_u, rs), False) or enz
                adj: Dict[str, List[Tuple[str, str]]] = {}
                for a_u, b_u, rs in sorted(copies_of):
                    adj.setdefault(a_u, []).append((b_u, rs))
                paths: List[Tuple[Tuple[str, str, str, bool, Tuple[str, ...]], ...]] = []
                over_budget = False

                def walk(u, so_far, seen):
                    nonlocal over_budget
                    for v, rs in adj.get(u, ()):
                        if over_budget:
                            return
                        if v in seen:
                            continue
                        new = so_far + ((u, v, rs, enz_of[(u, v, rs)], tuple(copies_of[(u, v, rs)])),)
                        if v in states:
                            if len(new) > POOL_MAX_STEPS:
                                local["long_paths_dropped"] += 1   # a whole path, not a prefix
                            else:
                                paths.append(new)
                            if len(paths) + local["long_paths_dropped"] > POOL_PATH_BUDGET:
                                over_budget = True
                                return
                            continue
                        walk(v, new, seen | {v})
                for s0 in sorted(states):
                    walk(s0, (), {s0})
                if over_budget:
                    local["budget_dropped"] += 1
                    continue
                # amendment 5: a multi-step path is an enzyme cycle only if every
                # non-R entity a step consumes comes back out of the same path
                paths = [p for p in paths if len(p) == 1 or regenerates(p)]
                if not paths:
                    local["no_path_pools"] += 1
                    continue
                # the states that remain must reach one another through the kept
                # paths; a pool left with fewer than two such states is dropped
                sg = nx.DiGraph()
                sg.add_nodes_from(states)
                sg.add_edges_from((p[0][0], p[-1][1]) for p in paths)
                connected = max(nx.strongly_connected_components(sg), key=lambda c: (len(c), sorted(c)))
                paths = [p for p in paths if p[0][0] in connected and p[-1][1] in connected]
                on_path: Set[str] = {n for p in paths for st in p for n in (st[0], st[1])}
                kept_states = states & on_path
                if len(kept_states) < 2 or len({sig(u, r) for u in kept_states}) < 2:
                    local["no_path_pools"] += 1
                    continue
                inter = (scc - states) & on_path
                local["off_path_states"] += len(states - on_path)
                local["off_path_intermediates"] += len(scc - states - on_path)
                key = (frozenset(kept_states), frozenset(inter),
                       frozenset(tuple((a_u, b_u, rs, cp) for a_u, b_u, rs, _, cp in p) for p in paths))
                if key in pools:
                    pools[key]["r"].add(r)
                    local["merged_proteins"] += 1
                else:
                    pools[key] = {"r": {r}, "states": kept_states, "inter": inter, "paths": paths,
                                  "nodes": kept_states | inter | {c for p in paths for st in p for c in st[4]}}
        return list(pools.values()), local

    removed: Set[str] = set()
    dropped_shared = 0
    keep_shared = env_flag("LNG_POOL_SHARED")
    while True:
        pools, local = build(removed)
        claimed: Dict[str, int] = {}
        for p in pools:
            for n in p["nodes"]:
                claimed[n] = claimed.get(n, 0) + 1
        shared = {n for n, c in claimed.items() if c > 1}
        if keep_shared:
            # deltasignal specs/049: an intermediate or step reaction node that
            # two pools pass through (MAPK1 and MAPK3 through one capped
            # RAF:MAP2K:MAPKs complex) stays in both; the consumer writes it from
            # the flux of every pool through it. A shared STATE still goes.
            shared = {n for n in shared if any(n in p["states"] for p in pools)}
        if not shared:
            break
        removed |= shared
        dropped_shared += len(shared)
    stats.update(local)
    managed: Set[str] = set().union(*(p["nodes"] for p in pools)) if pools else set()
    stats["shared_nodes_dropped"] = dropped_shared

    def path_key(p):
        return tuple((ent.get(a, ""), a, ent.get(b, ""), b, rs) for a, b, rs, _, _ in p)

    def modified_side(x, y, xy, yx):
        """The state a pair marks as modified, or None when undecidable."""
        mx, my = prof(x, "mods"), prof(y, "mods")
        if mx != my:
            return y if my > mx else x
        fd = any(rs in donor_reactions for p in xy for _, _, rs, _, _ in p)
        rd = any(rs in donor_reactions for p in yx for _, _, rs, _, _ in p)
        if fd != rd:
            return y if fd else x
        cx, cy = prof(x, "comps"), prof(y, "comps")
        if cx != cy:
            return y if cy > cx else x
        return None

    forms: List[Tuple] = []
    transitions: List[Tuple] = []
    carriers: List[Tuple] = []
    pools.sort(key=lambda p: min(ent.get(u, "") + u for u in p["states"]))
    for i, p in enumerate(pools, start=1):
        pid = f"pool{i}"
        states, inter, paths, rset = p["states"], p["inter"], sorted(p["paths"], key=path_key), p["r"]
        between: Dict[Tuple[str, str], List[tuple]] = {}
        for path in paths:
            between.setdefault((path[0][0], path[-1][1]), []).append(path)
        marked: Dict[str, int] = {}
        for x in sorted(states):
            for y in sorted(states):
                if x >= y or not (between.get((x, y)) or between.get((y, x))):
                    continue
                side = modified_side(x, y, between.get((x, y), []), between.get((y, x), []))
                if side is not None:
                    marked[side] = marked.get(side, 0) + 1
        # amendment 6: phi0 is the share of the ACTIVE form. A state is active if it
        # acts downstream of the pool (a catalyst or positive regulator edge into a
        # reaction node that is not one of the pool's own steps). With exactly one
        # active state the base is the other one (two states) or the non-active
        # state furthest from it in the state graph (more); otherwise, or on a
        # tie, the residue / donor / component rule decides.
        step_nodes = {c for path in paths for st in path for c in st[4]}

        def acts_on(u: str) -> Set[str]:
            # a member of a set-valued catalyst reaches the reaction through the
            # set's pool node (specs/033), so the pool node's edges are the member's
            out = set(acts.get(u, set()))
            for sp in set_pools_of.get(u, ()):
                out |= acts.get(sp, set())
            return out
        active = {u for u in states if acts_on(u) - step_nodes}
        if active_via == "made_from":
            # amendment 7: the state the catalytic form is made from. An input
            # edge into a non-step reaction whose output acts (as above) on
            # another non-step reaction, within two reactions.
            for u in states - active:
                for rx1 in feeds.get(u, set()) - step_nodes:
                    if any(acts_on(x) - step_nodes - {rx1} for x in outs.get(rx1, {})):
                        active.add(u)
                        break
        base = None
        if len(active) == 1:
            a0 = next(iter(active))
            if len(states) == 2:
                base = next(u for u in states if u != a0)
            else:
                sg = nx.Graph()
                sg.add_nodes_from(states)
                sg.add_edges_from((x, y) for x, y in between)
                dist = nx.single_source_shortest_path_length(sg, a0)
                far = max(dist.get(u, -1) for u in states if u != a0)
                furthest = [u for u in states if u != a0 and dist.get(u, -1) == far]
                if len(furthest) == 1:
                    base = furthest[0]
        if base is not None:
            stats["oriented_by_activity"] += 1
        else:
            stats["activity_fallbacks"] += 1
            base = min(states, key=lambda u: (marked.get(u, 0), prof(u, "mods"), prof(u, "comps"), ent.get(u, ""), u))
            if not marked:
                stats["ties"] += 1
        for u in sorted(states | inter, key=lambda u: (ent.get(u, ""), u)):
            forms.append((pid, u, ent.get(u, ""), "state" if u in states else "intermediate", u == base))
        for path_no, path in enumerate(paths, start=1):
            for step_no, (a_u, b_u, rs, enz, cp) in enumerate(path, start=1):
                for rx_u in sorted(cp):
                    transitions.append((pid, f"{pid}_p{path_no}", step_no, a_u, b_u, rx_u, rs, enz))
        rx_on_paths = sorted({c for path in paths for st in path for c in st[4]})
        found: Set[Tuple[str, str]] = set()
        autocat: Set[Tuple[str, str, str]] = set()
        for path in paths:
            for a_u, b_u, _, enz, cp in path:
                for rx_u in cp:
                    for c in cats.get(rx_u, ()):
                        if c in p["nodes"]:   # a form of the pool catalyses a step of its own pool
                            autocat.add((rx_u, c, "autocat_source" if c == a_u else "autocat_product" if c == b_u
                                         else "autocat_other"))
                    if not enz:
                        continue
                    for j in ins.get(rx_u, {}):
                        if j == a_u or j in p["nodes"] or pe_of(j) in _UBIQUITIN_STIDS:
                            continue
                        pj = proteins(j)
                        if not pj or pj & rset:
                            continue
                        for rel in rx_on_paths:
                            if j in outs.get(rel, {}):
                                found.add((j, rel))
        # a carrier that a pool manages (a state, an intermediate or a step node of
        # any pool) is not a carrier: its value is that pool's to write
        conflicts = {j for j, _ in found if j in managed}
        stats["carrier_conflicts"] += len(conflicts)
        found = {(j, rel) for j, rel in found if j not in conflicts}
        carriers.extend((pid, j, rel) for j, rel in sorted(found, key=lambda t: (ent.get(t[0], ""), t[0], t[1])))
        for _, _, kind in autocat:
            stats[kind] += 1
        stats["pools"] += 1
        stats["states"] += len(states)
        stats["intermediates"] += len(inter)
        stats["paths"] += len(paths)
        stats["copy_rows"] += sum(len(cp) for path in paths for *_, cp in path)
        stats["multi_step_pools"] += int(any(len(path) > 1 for path in paths))
        stats["carriers"] += len({j for j, _ in found})
    if carrier_loops is not None:
        # deltasignal specs/049: a carrier loop's free form reads its supply, not
        # its own release; the consumer drops these in-edges (all of them for a
        # closed loop, whose free form then reads baseline)
        pool_carriers = {c for _, c, _ in carriers}
        merged: Dict[frozenset, Tuple[Any, frozenset, Set[str]]] = {}
        for r, scc, core, rx in first_loops:
            if scc in merged:
                merged[scc][2].update(rx)
            else:
                merged[scc] = (r, core, set(rx))
        # one row per (free form, loop source); a pair in several loops (one per
        # R) keeps the first loop's id and is closed if ANY of its loops is
        rows: Dict[Tuple[str, str], List[Any]] = {}
        loop_conflicts: Set[str] = set()
        order = sorted(merged, key=lambda f: min(ent.get(u, "") + u for u in f))
        for i, scc in enumerate(order, start=1):
            r, core, rx = merged[scc]
            # a step that writes a plain node handing on to the loop's forms by
            # variant_split (a capped release, under LNG_POOL_JOIN_MEMBERS) is
            # inside the loop, and so is that plain node
            inside = set(scc) | rx | {pn for x in rx for pn in outs.get(x, {}) if split_to.get(pn, set()) & scc}
            closed = not any(into.get(u, set()) - inside for u in scc)
            stats["carrier_loop_sets"] += 1
            stats["carrier_loops_closed"] += int(closed)
            for u in sorted(scc, key=lambda u: (ent.get(u, ""), u)):
                if proteins(u) != core:
                    continue
                if u in managed or u in pool_carriers:
                    loop_conflicts.add(u)
                    continue
                for src in sorted(into.get(u, set()) & inside):
                    if (u, src) in rows:
                        rows[(u, src)][2] = rows[(u, src)][2] or closed
                    else:
                        rows[(u, src)] = [f"loop{i}", r, closed, u, ent.get(u, ""), src]
        stats["carrier_loop_conflicts"] = len(loop_conflicts)
        stats["carrier_loop_forms"] = len({u for u, _ in rows})
        carrier_loops.extend(tuple(v) for v in rows.values())
    return forms, transitions, carriers


def r_steps(participants, profiles: Dict[str, Dict[str, Any]], ubiquitin_stids=()) -> List[Tuple[str, Any, str, str, bool]]:
    """The R-steps of a pathway at stId level (deltasignal specs/039 amendment
    2), from :func:`get_reaction_participants` rows: for each reaction and each
    reference entity R, the reaction is a step if exactly one input and exactly
    one output contain R, both at stoichiometry 1, and they differ. A step is
    enzyme-driven if a catalyst or a joining input (another input; ubiquitin
    is a co-substrate) contains a protein and does not contain R: a catalyst
    that is itself a form of R (RAS:GTP's intrinsic hydrolysis, curated with
    the set p21 RAS:GTP as its own catalyst) is self-catalysis, which counts as
    non-enzyme. Returns sorted ``(reaction, R, input, output, enzyme_driven)``."""
    by_rx: Dict[str, Dict[str, List[Tuple[str, int]]]] = {}
    for rx, role, pe, st in participants:
        by_rx.setdefault(rx, {}).setdefault(role, []).append((pe, st))
    out = []
    for rx in sorted(by_rx):
        roles = by_rx[rx]
        rs: Set[Any] = set()
        for pe, _ in roles.get("input", []):
            rs |= set(profiles.get(pe, {}).get("proteins", ()))
        for r in sorted(rs):
            a = [(pe, st) for pe, st in roles.get("input", []) if r in profiles.get(pe, {}).get("proteins", ())]
            b = [(pe, st) for pe, st in roles.get("output", []) if r in profiles.get(pe, {}).get("proteins", ())]
            if len(a) != 1 or len(b) != 1 or a[0][1] != 1 or b[0][1] != 1 or a[0][0] == b[0][0]:
                continue
            helpers = [pe for pe, _ in roles.get("catalyst", [])]
            helpers += [pe for pe, _ in roles.get("input", []) if pe != a[0][0] and pe not in ubiquitin_stids]
            enz = any(profiles.get(pe, {}).get("proteins") and r not in profiles[pe]["proteins"] for pe in helpers)
            out.append((rx, r, a[0][0], b[0][0], enz))
    return out


RECYCLE_MAX_REACTIONS = 4   # deltasignal specs/081: longest route from a starting complex back to the free copy


def find_recycle_pools(pathway_logic_network: pd.DataFrame, reaction_id_map: pd.DataFrame,
                       uuid_mapping: Dict[str, str], profiles: Dict[str, Dict[str, Any]],
                       claimed: Optional[Set[str]] = None, stats: Optional[Dict[str, int]] = None):
    """Recycle pools (deltasignal specs/081): a modified protein's return to the
    complex it starts in, which Reactome does not curate as a reaction.

    p130 (RBL2) starts in RBL2:E2F4,E2F5:TFDP1,TFDP2, a ROOT complex the boundary
    expansion builds from its own starting copy of RBL2. Cyclin D:CDK4
    phosphorylates it out of the complex and PP2A makes free RBL2 again, but that
    free copy leads nowhere, so the cycle is never closed. A candidate is:

    - P, a node of a single protein (one reference entity R) that a reaction
      produces (an ``output`` in-edge) and that has no out-edge;
    - B, another node of the same entity that feeds a complex C by ``assembly``;
    - a route C -> ... -> P of at most ``RECYCLE_MAX_REACTIONS`` reactions (input to
      output), through forms that carry R;
    - on that route a form whose modification signature for R (the pool finder's
      ``sig``) differs from P's: the protein is modified on the way. A partner
      released unchanged is a carrier (deltasignal specs/077), not this.

    The pool's states are every C the route reaches back to (all resting, base) and
    M, the first modified form on the route; route forms between M and P are
    intermediates. Paths: C -> ... -> M through that C's reaction copies, and
    M -> ... -> C, whose last step is the reaction that makes P. A candidate any of
    whose nodes is in ``claimed`` (an existing pool's forms or step copies) is
    skipped and counted. The edge P -> B (type ``recycle``) closes the cycle for the
    consumer's component detection; it carries no value there.

    Returns (forms, transitions, recycle_edges) in :func:`find_pools`'s row formats,
    the edges as ``(source_uuid, target_uuid)``."""
    from src.variant_keys import variant_parts
    stats = stats if stats is not None else {}
    for k in ("recycle_pools", "recycle_states", "recycle_paths", "recycle_edges", "recycle_claimed",
              "recycle_no_copies"):
        stats[k] = 0
    claimed = claimed or set()
    if pathway_logic_network.empty:
        return [], [], []
    ent = _uuid_to_stable_id_map(pathway_logic_network, uuid_mapping)
    vr = {str(u): str(r) for u, r in zip(reaction_id_map["uid"], reaction_id_map["reactome_id"])}
    inputs_of: Dict[str, Set[str]] = {}     # entity -> reaction nodes it is an input of
    rin: Dict[str, Set[str]] = {}           # reaction node -> its input entities
    rout: Dict[str, Set[str]] = {}          # reaction node -> its output entities
    catalysed: Set[str] = set()
    produced: Set[str] = set(); has_out: Set[str] = set(); assembly: Dict[str, Set[str]] = {}
    for _, e in pathway_logic_network.iterrows():
        s, t, et = str(e["source_id"]), str(e["target_id"]), e.get("edge_type")
        has_out.add(s)
        if et == "input" and t in vr:
            inputs_of.setdefault(s, set()).add(t); rin.setdefault(t, set()).add(s)
        elif et == "output" and s in vr:
            rout.setdefault(s, set()).add(t); produced.add(t)
        elif et == "catalyst" and t in vr:
            catalysed.add(t)
        elif et == "assembly":
            assembly.setdefault(s, set()).add(t)

    def pe_of(u: str) -> str:
        return variant_parts(ent.get(u, ""))[0]

    def proteins(u: str) -> frozenset:
        parent, members = variant_parts(ent.get(u, ""))
        if not members:
            return frozenset(profiles.get(parent, {}).get("proteins", ()))
        out = set(profiles.get(parent, {}).get("fixed", ()))
        for mm in members:
            out |= set(profiles.get(mm, {}).get("proteins", ()))
        return frozenset(out)

    def sig(u: str, r):
        return profiles.get(pe_of(u), {}).get("sig", {}).get(r, frozenset())

    by_pe: Dict[str, List[str]] = {}
    for u in sorted(ent):
        by_pe.setdefault(pe_of(u), []).append(u)

    def route(c: str, p: str, r) -> Optional[List[Tuple[str, str, str]]]:
        """Shortest (prev, reaction node, next) route from c to p through R's forms."""
        prev: Dict[str, Optional[Tuple[str, str]]] = {c: None}; frontier = [c]
        for _ in range(RECYCLE_MAX_REACTIONS):
            nxt = []
            for x in frontier:
                for rx in sorted(inputs_of.get(x, ())):
                    for y in sorted(rout.get(rx, ())):
                        if y in prev or r not in proteins(y):
                            continue
                        prev[y] = (x, rx); nxt.append(y)
                        if y == p:
                            steps: List[Tuple[str, str, str]] = []
                            link = prev[y]
                            while link is not None:
                                a, rr = link; steps.append((a, rr, y)); y = a
                                link = prev[y]
                            return steps[::-1]
            frontier = nxt
        return None

    def copies(a: str, b: str, rx: str) -> List[str]:
        return sorted(u for u in vr if vr[u] == vr[rx] and a in rin.get(u, ()) and b in rout.get(u, ()))

    found: Dict[Tuple[str, str], Dict[str, Any]] = {}
    for p in sorted(produced):
        if p in has_out or p in vr:
            continue
        rs = proteins(p)
        if len(rs) != 1:
            continue
        r = next(iter(rs))
        for b in by_pe.get(pe_of(p), []):
            if b == p or b not in assembly:
                continue
            for c in sorted(assembly[b]):
                st = route(c, p, r)
                if not st or len(st) < 2:
                    continue
                mods = [i for i, (_, _, y) in enumerate(st[:-1]) if sig(y, r) != sig(p, r)]
                if not mods:
                    continue
                km = mods[0]
                m_node = st[km][2]
                g = found.setdefault((p, m_node), {"cs": {}, "bs": set(), "r": r})
                g["cs"][c] = (st, km)
                g["bs"].add(b)
    forms: List[Tuple] = []; transitions: List[Tuple] = []; edges: List[Tuple[str, str]] = []
    n = 0
    for (p, m_node), g in sorted(found.items()):
        nodes = set(g["cs"]) | {m_node}
        rows = []
        for c, (st, k) in sorted(g["cs"].items()):
            fwd = st[:k + 1]
            back = st[k + 1:]
            # forms between C and M (km >= 1) are pool-written too (review 2026-10-22)
            nodes |= {y for _, _, y in fwd[:-1]}
            nodes |= {y for _, _, y in back[:-1]}
            fwd_steps = [(a, y, copies(a, y, rx)) for a, rx, y in fwd]
            back_steps = [(a, y, copies(a, y, rx)) for a, rx, y in back]
            a_last, _, _ = back[-1]
            back_steps[-1] = (a_last, c, back_steps[-1][2])        # the return lands in C
            rows.append((c, fwd_steps, back_steps, [rx for _, rx, _ in st]))
        step_nodes = {u for _, fs, bs, _ in rows for _, _, cs in fs + bs for u in cs}
        if (nodes | step_nodes) & claimed:
            stats["recycle_claimed"] += 1
            continue
        if any(not cs for _, fs, bs, _ in rows for _, _, cs in fs + bs):
            stats["recycle_no_copies"] += 1
            continue
        # an accepted pool claims its nodes, so a later candidate cannot share them
        # (review 2026-10-22; find_release_pools already did this)
        claimed |= nodes | step_nodes
        n += 1
        pid = f"recycle{n}"
        for c in sorted(g["cs"]):
            forms.append((pid, c, ent.get(c, ""), "state", True))
        forms.append((pid, m_node, ent.get(m_node, ""), "state", False))
        inter = sorted(nodes - set(g["cs"]) - {m_node})
        for u in inter:
            forms.append((pid, u, ent.get(u, ""), "intermediate", False))
        for i, (c, fs, bs, _) in enumerate(rows, 1):
            for tag, steps in (("f", fs), ("r", bs)):
                enz = any(u in catalysed for _, _, cs in steps for u in cs)
                for si, (a, b, cs) in enumerate(steps, 1):
                    for u in cs:
                        transitions.append((pid, f"{pid}_{tag}{i}", si, a, b, u, vr[u], enz))
                stats["recycle_paths"] += 1
        for b in sorted(g["bs"]):
            edges.append((p, b))
        stats["recycle_pools"] += 1
        stats["recycle_states"] += len(g["cs"]) + 1
    stats["recycle_edges"] = len(edges)
    return forms, transitions, edges


RELEASE_MAX_REACTIONS = 10   # deltasignal specs/086: beta-catenin's route is 8 reactions


def find_release_pools(pathway_logic_network: pd.DataFrame, reaction_id_map: pd.DataFrame,
                       uuid_mapping: Dict[str, str], profiles: Dict[str, Dict[str, Any]],
                       claimed: Optional[Set[str]] = None, stats: Optional[Dict[str, int]] = None):
    """Release pools (deltasignal specs/086): a protein bound, modified and released by a
    complex, whose released copy carries on downstream.

    beta-catenin in Signaling by WNT: its starting copy S binds the destruction complex;
    CK1 and GSK3 phosphorylate it there, PP2A dephosphorylates it, and the released copy P
    goes on to the nucleus. P's only producer is the release, so the nuclear signal was
    the traffic through the destruction complex, and an APC knockout read DOWN. A candidate:

    - S, a node of a single protein R with no in-edge that is an ``input`` or ``catalyst``
      of a reaction;
    - P, another node of the same entity that a reaction produces and that has an out-edge;
    - a route S -> ... -> P of at most ``RELEASE_MAX_REACTIONS`` reactions (input or
      catalyst to output) through forms that carry R;
    - on that route a form whose modification signature for R differs from S's (a partner
      released unchanged is a carrier, deltasignal specs/077, and is excluded).

    The pool's states are every form M_v a release copy that makes P consumes (one per
    variant of the complex; all bases: at rest the protein is mostly bound), and S; the
    forms between are intermediates (amendment 1). Paths: S -> ... -> M_v along each
    M_v's own route, and M_v -> S through its release. P is the pool's carrier, its
    release steps every release copy, so it reads its other producers; the
    edge S -> P (``released_twin``, OR) makes that S. A structural ``recycle`` edge
    P -> S (specs/081) makes the cycle one component. A candidate any of whose nodes is in
    ``claimed`` is skipped and counted.

    Returns (forms, transitions, carriers, edges) in :func:`find_pools`'s row formats, the
    edges as ``(source_uuid, target_uuid, edge_type)``."""
    from src.variant_keys import variant_parts
    stats = stats if stats is not None else {}
    for k in ("release_pools", "release_paths", "release_claimed"):
        stats[k] = 0
    claimed = claimed or set()
    if pathway_logic_network.empty:
        return [], [], [], []
    ent = _uuid_to_stable_id_map(pathway_logic_network, uuid_mapping)
    vr = {str(u): str(r) for u, r in zip(reaction_id_map["uid"], reaction_id_map["reactome_id"])}
    feeds: Dict[str, Set[str]] = {}      # entity -> reaction nodes it is an input or catalyst of
    rin: Dict[str, Set[str]] = {}        # reaction node -> its input and catalyst entities
    rout: Dict[str, Set[str]] = {}
    catalysed: Set[str] = set()
    produced: Set[str] = set(); has_out: Set[str] = set(); has_in: Set[str] = set()
    for _, e in pathway_logic_network.iterrows():
        s, t, et = str(e["source_id"]), str(e["target_id"]), e.get("edge_type")
        has_out.add(s); has_in.add(t)
        if et in ("input", "catalyst") and t in vr:
            feeds.setdefault(s, set()).add(t); rin.setdefault(t, set()).add(s)
            if et == "catalyst":
                catalysed.add(t)
        elif et == "output" and s in vr:
            rout.setdefault(s, set()).add(t); produced.add(t)

    def pe_of(u: str) -> str:
        return variant_parts(ent.get(u, ""))[0]

    def proteins(u: str) -> frozenset:
        parent, members = variant_parts(ent.get(u, ""))
        if not members:
            return frozenset(profiles.get(parent, {}).get("proteins", ()))
        out = set(profiles.get(parent, {}).get("fixed", ()))
        for mm in members:
            out |= set(profiles.get(mm, {}).get("proteins", ()))
        return frozenset(out)

    def sig(u: str, r):
        return profiles.get(pe_of(u), {}).get("sig", {}).get(r, frozenset())

    by_pe: Dict[str, List[str]] = {}
    for u in sorted(ent):
        by_pe.setdefault(pe_of(u), []).append(u)

    def route(src: str, targets: Set[str], r) -> Optional[List[Tuple[str, str, str]]]:
        prev: Dict[str, Optional[Tuple[str, str]]] = {src: None}
        frontier = [src]
        for _ in range(RELEASE_MAX_REACTIONS):
            nxt = []
            for x in frontier:
                for rx in sorted(feeds.get(x, ())):
                    for y in sorted(rout.get(rx, ())):
                        if y in prev or r not in proteins(y):
                            continue
                        prev[y] = (x, rx); nxt.append(y)
                        if y in targets:
                            steps: List[Tuple[str, str, str]] = []
                            link = prev[y]
                            while link is not None:
                                a, rr = link; steps.append((a, rr, y)); y = a
                                link = prev[y]
                            return steps[::-1]
            frontier = nxt
        return None

    def copies(a: str, b: str, rx: str) -> List[str]:
        return sorted(u for u in vr if vr[u] == vr[rx] and a in rin.get(u, ()) and b in rout.get(u, ()))

    forms: List[Tuple] = []; transitions: List[Tuple] = []; carriers: List[Tuple] = []
    edges: List[Tuple[str, str, str]] = []
    n = 0
    for s_node in sorted(ent):
        if s_node in has_in or s_node in vr or not feeds.get(s_node):
            continue
        rs = proteins(s_node)
        if len(rs) != 1:
            continue
        r = next(iter(rs))
        ps = {u for u in by_pe.get(pe_of(s_node), []) if u != s_node and u in produced and u in has_out}
        if not ps:
            continue
        st = route(s_node, ps, r)
        if not st or len(st) < 2:
            continue
        if not any(sig(y, r) != sig(s_node, r) for _, _, y in st[:-1]):
            continue
        p_node = st[-1][2]
        rel_stid = vr[st[-1][1]]
        # amendment 1: every release copy that makes P, each with its own consumed form
        # M_v and its own route from S (one chain per variant of the complex)
        chains = []
        for rc in sorted(u for u in vr if vr[u] == rel_stid and p_node in rout.get(u, ())):
            for m_node in sorted(x for x in rin.get(rc, ()) if r in proteins(x) and x != s_node):
                cst = route(s_node, {m_node}, r)
                if cst:
                    chains.append((m_node, rc, cst))
        if not chains:
            continue
        nodes = {s_node}
        fwd_by_m: Dict[str, List[Tuple[str, str, List[str]]]] = {}
        rel_by_m: Dict[str, List[str]] = {}
        inter: Set[str] = set()
        for m_node, rc, cst in chains:
            fwd_by_m.setdefault(m_node, [(a, y, copies(a, y, rx)) for a, rx, y in cst])
            rel_by_m.setdefault(m_node, []).append(rc)
            inter |= {y for _, _, y in cst[:-1]}
            nodes |= {m_node}
        inter -= set(fwd_by_m) | {s_node}
        nodes |= inter | {u for f in fwd_by_m.values() for _, _, cs in f for u in cs} | \
                 {u for rs in rel_by_m.values() for u in rs}
        if nodes & claimed or any(not cs for f in fwd_by_m.values() for _, _, cs in f):
            stats["release_claimed"] += 1
            continue
        n += 1
        pid = f"release{n}"
        for m_node in sorted(fwd_by_m):
            forms.append((pid, m_node, ent.get(m_node, ""), "state", True))
        forms.append((pid, s_node, ent.get(s_node, ""), "state", False))
        for u in sorted(inter):
            forms.append((pid, u, ent.get(u, ""), "intermediate", False))
        for i, m_node in enumerate(sorted(fwd_by_m), 1):
            fwd = fwd_by_m[m_node]
            enz = any(u in catalysed for _, _, cs in fwd for u in cs)
            for si, (a, b, cs) in enumerate(fwd, 1):
                for u in cs:
                    transitions.append((pid, f"{pid}_f{i}", si, a, b, u, vr[u], enz))
            for u in sorted(set(rel_by_m[m_node])):
                transitions.append((pid, f"{pid}_r{i}", 1, m_node, s_node, u, vr[u], u in catalysed))
                carriers.append((pid, p_node, u))
            stats["release_paths"] += 2
        edges += [(s_node, p_node, "released_twin"), (p_node, s_node, "recycle")]
        claimed |= nodes
        stats["release_pools"] += 1
    return forms, transitions, carriers, edges


def export_pools(pathway_id: str, pathway_logic_network: pd.DataFrame, reaction_id_map: pd.DataFrame,
                 uuid_mapping: Dict[str, str], pools_file: str, transitions_file: str,
                 carriers_file: str, carrier_loops_file: Optional[str] = None,
                 boundary_file: Optional[str] = None) -> None:
    """Write pools.csv, pool_transitions.csv and pool_carriers.csv (deltasignal
    specs/039 amendment 2): each protein's modification-cycle pool, for a
    consumer that solves it at steady state (pi = pi P) instead of multiplying
    around the loop. All three files are written even when empty, so a consumer
    can tell "no pools" from "no table"."""
    from src.neo4j_connector import (get_reaction_participants, get_form_profiles,
                                     get_donor_reactions, get_set_descendants)
    participants = get_reaction_participants(pathway_id)
    ent = _uuid_to_stable_id_map(pathway_logic_network, uuid_mapping)
    wanted = {pe for _, _, pe, _ in participants}
    for s in ent.values():
        if "::variant::" in s or s.endswith("::pool"):
            from src.variant_keys import variant_parts
            parent, members = variant_parts(s)
            wanted.add(parent)
            wanted.update(members)
        else:
            wanted.add(s)
    profiles = get_form_profiles(wanted)
    steps = r_steps(participants, profiles, _UBIQUITIN_STIDS)
    donors = get_donor_reactions({s[0] for s in steps}, _UBIQUITIN_STIDS)
    set_members = get_set_descendants({x for s in steps for x in (s[2], s[3])})
    stats: Dict[str, int] = {}
    loops: List[Tuple] = []
    forms, transitions, carriers = find_pools(pathway_logic_network, reaction_id_map, uuid_mapping, steps,
                                              profiles, donors, set_members, stats, carrier_loops=loops)
    if env_flag("LNG_RECYCLE_POOLS"):
        # deltasignal specs/081: after the ordinary pools, which keep their nodes
        claimed = {f[1] for f in forms} | {t[5] for t in transitions}
        rstats: Dict[str, int] = {}
        rf, rt, redges = find_recycle_pools(pathway_logic_network, reaction_id_map, uuid_mapping, profiles,
                                            claimed, rstats)
        forms = list(forms) + rf
        transitions = list(transitions) + rt
        if redges:
            if boundary_file is None:
                raise ValueError("LNG_RECYCLE_POOLS found recycle edges but no boundary file to write them to")
            cols = list(pd.read_csv(boundary_file, nrows=0).columns)
            add = pd.DataFrame([{"source_id": a, "target_id": b, "pos_neg": "pos", "and_or": "or",
                                 "edge_type": "recycle", "stoichiometry": 1} for a, b in redges])
            add.reindex(columns=cols).to_csv(boundary_file, mode="a", header=False, index=False)
        logger.info(f"Recycle pools (specs/081): {rstats['recycle_pools']} pools, {rstats['recycle_states']} states, "
                    f"{rstats['recycle_paths']} paths, {rstats['recycle_edges']} recycle edges, "
                    f"{rstats['recycle_claimed']} skipped (nodes claimed by a pool), "
                    f"{rstats['recycle_no_copies']} skipped (no reaction copies)")
    if env_flag("LNG_RELEASE_POOLS"):
        # deltasignal specs/086: after the ordinary and recycle pools, which keep their nodes
        claimed = {f[1] for f in forms} | {t[5] for t in transitions}
        lstats: Dict[str, int] = {}
        lf, lt, lc, ledges = find_release_pools(pathway_logic_network, reaction_id_map, uuid_mapping, profiles,
                                                claimed, lstats)
        forms = list(forms) + lf
        transitions = list(transitions) + lt
        carriers = list(carriers) + lc
        if ledges:
            if boundary_file is None:
                raise ValueError("LNG_RELEASE_POOLS found release pools but no boundary file to write their edges to")
            cols = list(pd.read_csv(boundary_file, nrows=0).columns)
            add = pd.DataFrame([{"source_id": a, "target_id": b, "pos_neg": "pos", "and_or": "or",
                                 "edge_type": t, "stoichiometry": 1} for a, b, t in ledges])
            add.reindex(columns=cols).to_csv(boundary_file, mode="a", header=False, index=False)
        logger.info(f"Release pools (specs/086): {lstats['release_pools']} pools, {lstats['release_paths']} paths, "
                    f"{lstats['release_claimed']} skipped (nodes claimed by a pool or no reaction copies)")
    pd.DataFrame(forms, columns=["pool_id", "node_uuid", "stable_id", "role", "is_base"]).to_csv(pools_file, index=False)
    pd.DataFrame(transitions, columns=["pool_id", "path_id", "step", "source_uuid", "target_uuid", "reaction_uuid",
                                       "reaction_stid", "enzyme_driven"]).to_csv(transitions_file, index=False)
    pd.DataFrame(carriers, columns=["pool_id", "carrier_uuid", "release_reaction_uuid"]).to_csv(carriers_file, index=False)
    if carrier_loops_file is not None:
        pd.DataFrame(loops, columns=["loop_id", "r", "closed", "free_uuid", "free_stid", "loop_source_uuid"]).to_csv(
            carrier_loops_file, index=False)
    logger.info(
        f"Exported {stats['pools']} pools ({stats['states']} states, {stats['intermediates']} intermediates, "
        f"{stats['paths']} paths in {stats['copy_rows']} step-copy rows, {stats['multi_step_pools']} multi-step; "
        f"{len(steps)} R-steps at stId level; "
        f"{stats['long_paths_dropped']} paths over {POOL_MAX_STEPS} steps dropped, "
        f"{stats['nonregenerating_paths']} non-regenerating multi-step paths dropped, "
        f"{stats['shared_nodes_dropped']} shared nodes dropped, {stats['oriented_by_activity']} oriented by the active "
        f"state, {stats['activity_fallbacks']} by residues/donor/components of which {stats['ties']} by tie-break, "
        f"{stats['carriers']} carriers ({stats['carrier_conflicts']} excluded as pool nodes), "
        f"{stats['carrier_loops']} carrier loops ({stats['carrier_loop_sets']} distinct, "
        f"{stats['carrier_loops_closed']} closed, {stats['carrier_loop_forms']} free forms listed, "
        f"{stats['carrier_loop_conflicts']} excluded as pool nodes), "
        f"{stats['merged_proteins']} co-travelling proteins merged, {stats['no_path_pools']} candidates with no path, "
        f"{stats['off_path_states']}/{stats['off_path_intermediates']} states/intermediates off every path, "
        f"{stats['ambiguous_copies']} ambiguous reaction copies, {stats['budget_dropped']} over the path budget; "
        f"autocatalysis by source form {stats['autocat_source']}, by product form {stats['autocat_product']}, "
        f"by another form {stats['autocat_other']}) to {pools_file}")


def export_node_resolution(pathway_id: str,
                           pathway_logic_network: pd.DataFrame,
                           reaction_id_map: pd.DataFrame,
                           uuid_mapping: Dict[str, str],
                           output_file: str,
                           exclusions_file: str) -> None:
    """Write node_resolution.csv and node_exclusions.csv.

    One table answers both directions: grouped by ``stable_id`` it says which
    nodes represent a Reactome entity, grouped by ``uuid`` it says what a node
    stands for. See specs/005-node-identity-mapping in the deltasignal repo.

    The motivating gap is set-valued readouts. EntitySets are split into their
    member species, so a set has no node of its own and nothing recorded the
    link back; that silently cost the benchmark 204 of 847 cases, every one of
    the 20 blocked readouts being a set. ``set_member`` rows are that link.

    Absence is declared rather than silent. ``node_exclusions.csv`` is NOT
    expected to be empty: roughly 182 entries per catalog are the deliberately
    atomic modifier sets (ubiquitin's UBB/UBC repeat units and the rest of
    ``get_modifier_isoform_entity_set_ids``), which are a design decision, and
    the rest are a real gap. The ``reason`` column is the only thing separating
    those two in one list, so it is required and must be specific.
    """
    from src.neo4j_connector import (get_labels, get_pathway_participating_entities,
                                     get_reactome_release, get_set_members,
                                     get_modifier_isoform_entity_set_ids)
    from src.set_resolution import make_neo4j_resolver
    from src.diagram_connectivity import (covering_diagram_stid,
                                          diagram_glyph_positions)

    release = get_reactome_release()
    release_str = str(release) if release is not None else ""
    uuid_to_str = _uuid_to_stable_id_map(pathway_logic_network, uuid_mapping)
    vr_to_reaction = dict(zip(reaction_id_map["uid"].astype(str),
                              reaction_id_map["reactome_id"].astype(str)))

    # (reaction, entity, role) -> glyph ids. A glyph id is unique only within
    # its diagram, so the diagram is recorded with it or neither is written.
    try:
        glyph_positions = diagram_glyph_positions(pathway_id)
        diagram_stid = covering_diagram_stid(pathway_id) or ""
    except Exception:
        logger.warning(f"no diagram glyph positions for {pathway_id}")
        glyph_positions, diagram_stid = {}, ""

    rows: List[Dict[str, Any]] = []
    seen: Set[tuple] = set()

    def add(stable_id: str, node_uuid: str, relation: str, depth: int,
            role: str = "", reaction_stid: str = "") -> None:
        if not stable_id or not node_uuid:
            return
        key = (stable_id, node_uuid, relation, role, reaction_stid)
        if key in seen:
            return
        seen.add(key)
        # The diagram draws an entity once PER REACTION, so naming the
        # reaction and the role identifies the glyph exactly — measured, 0 of
        # 156 triples in R-HSA-1257604 resolve to more than one, while four
        # entities are drawn up to nine times. That is what makes "which of
        # the two ATP glyphs did this uuid come from" answerable.
        glyphs = glyph_positions.get((reaction_stid, stable_id, role), [])
        glyph_id = str(glyphs[0]) if len(glyphs) == 1 else ""
        rows.append({
            "stable_id": stable_id, "uuid": node_uuid, "relation": relation,
            "depth": depth, "role": role, "reaction_stid": reaction_stid,
            "glyph_id": glyph_id,
            "diagram_stid": diagram_stid if glyph_id else "",
            "release": release_str,
        })

    # 1. Reaction nodes.
    for vr_uid, rid in vr_to_reaction.items():
        if vr_uid in uuid_to_str:
            continue  # an entity node that happens to share the id space
        add(rid, vr_uid, "reaction", 0, "", rid)

    # 2. Entity nodes: what each node directly stands for.
    stid_to_uuids: Dict[str, Set[str]] = {}
    for node_uuid, node_str in uuid_to_str.items():
        if node_str.endswith("::pool"):
            # specs/046 D5: recorded, under a relation no readout or gene
            # resolution reads, so resolution is unchanged by pooling
            add(node_str[:-len("::pool")], node_uuid, "variant_pool", 0)
        elif "::variant::" in node_str:
            parent = node_str.split("::variant::")[0]
            add(parent, node_uuid, "variant", 0)
            stid_to_uuids.setdefault(parent, set()).add(node_uuid)
            from src.variant_keys import variant_parts
            for member in variant_parts(node_str)[1]:
                if member.startswith("R-"):
                    add(member, node_uuid, "set_member", 1)
                    stid_to_uuids.setdefault(member, set()).add(node_uuid)
        else:
            add(node_str, node_uuid, "self", 0)
            stid_to_uuids.setdefault(node_str, set()).add(node_uuid)
            try:
                labels = get_labels(node_str)
            except Exception:
                labels = []
            if "Complex" in labels:
                try:
                    for component in sorted(get_terminal_components(node_str)):
                        if component != node_str:
                            add(component, node_uuid, "complex_component", 1)
                except Exception:
                    logger.warning(f"could not decompose complex {node_str}")

    # 3. Reaction position, from the network itself rather than the fetch rows
    #    (see export_node_reaction_context and issue #67).
    for _, e in pathway_logic_network.iterrows():
        etype = str(e.get("edge_type") or "")
        if etype in ("input", "catalyst", "regulator"):
            node_uuid, rxn_uuid = str(e.get("source_id")), str(e.get("target_id"))
        elif etype == "output":
            rxn_uuid, node_uuid = str(e.get("source_id")), str(e.get("target_id"))
        else:
            continue
        edge_rid = vr_to_reaction.get(rxn_uuid)
        edge_node_str = uuid_to_str.get(node_uuid)
        if not edge_rid or not edge_node_str or edge_node_str.endswith("::pool"):
            continue
        base = edge_node_str.split("::variant::")[0]
        add(base, node_uuid,
            "self" if "::variant::" not in edge_node_str else "variant",
            0, etype, edge_rid)

    # 4. THE POINT: set -> the member nodes it was split into.
    excluded: List[Dict[str, str]] = []
    # Both raise on failure: an empty answer silently omitted every set row
    # from node_resolution.csv (code review 2026-10-02).
    participating = get_pathway_participating_entities(pathway_id)
    atomic = set(get_modifier_isoform_entity_set_ids())
    resolve = make_neo4j_resolver(get_set_members, get_labels)

    for stable_id in sorted(participating):
        try:
            labels = get_labels(stable_id)
        except Exception:
            labels = []
        if "EntitySet" not in labels:
            if stable_id not in stid_to_uuids:
                excluded.append({"stable_id": stable_id,
                                 "reason": "participates but no node was generated",
                                 "release": release_str})
            continue
        if stable_id in stid_to_uuids:
            continue  # the set itself is a node; nothing was split
        resolution = resolve(stable_id)
        hits = 0
        for leaf in resolution.leaves:
            for node_uuid in sorted(stid_to_uuids.get(leaf.stable_id, ())):
                add(stable_id, node_uuid, "set_member", leaf.depth)
                hits += 1
        if hits == 0:
            # Name the leaves. "none resolved" is true of a design decision and
            # of a bug alike; the ids are what lets a reader tell them apart.
            leaf_ids = ", ".join(leaf.stable_id for leaf in resolution.leaves[:4]) or "none"
            reason = ("atomic modifier set, deliberately not expanded"
                      if stable_id in atomic else
                      f"set has no node and none of its {len(resolution.leaves)} "
                      f"leaves resolved ({leaf_ids})")
            excluded.append({"stable_id": stable_id, "reason": reason,
                             "release": release_str})
        elif resolution.truncated:
            excluded.append({
                "stable_id": stable_id,
                "reason": f"partially resolved: depth bound hit at "
                          f"{resolution.max_depth_reached}",
                "release": release_str})
        else:
            missing = [leaf.stable_id for leaf in resolution.leaves
                       if leaf.stable_id not in stid_to_uuids]
            if missing:
                # Reported, not silently combined over what did resolve.
                reason = ("atomic modifier set, deliberately not expanded"
                          if stable_id in atomic else
                          f"partially resolved: {len(missing)} of "
                          f"{len(resolution.leaves)} leaves have no node "
                          f"({', '.join(sorted(missing)[:3])})")
                excluded.append({"stable_id": stable_id, "reason": reason,
                                 "release": release_str})

    cols = ["stable_id", "uuid", "relation", "depth", "role", "reaction_stid",
            "glyph_id", "diagram_stid", "release"]
    pd.DataFrame(rows, columns=cols).to_csv(output_file, index=False)
    pd.DataFrame(excluded, columns=["stable_id", "reason", "release"]).to_csv(
        exclusions_file, index=False)
    set_rows = sum(1 for r in rows if r["relation"] == "set_member")
    logger.info(
        f"Exported {len(rows)} node-resolution rows ({set_rows} set_member), "
        f"{len(excluded)} exclusions: {output_file}")
