"""Virtual reactions from variant keys (deltasignal specs/046, LNG_VARIANT_NODES).

Replaces, under the flag, the two structures the emitter is built from:

- ``reaction_id_map``: one row per reaction copy (``uid``, ``reactome_id``);
- ``vr_entities``: ``uid -> (input_ids, output_ids, input_stoich, output_stoich)``,
  where the ids are now variant keys (src/variant_keys.py);

and the catalyst / regulator maps, whose ``entity_id`` per copy is the
participant's variant key under that copy's choice. Everything after that
(Phase 1 sharing per (key, reaction, role), Phase 2 merging across connected
reaction pairs, Phase 3 edges, boundary layer) is unchanged, which is how
decision D1 (identity across connected pairs only) is kept.

Copies (decision D2): one choice per set per reaction, over inputs, outputs,
catalysts and regulators (D4: negative regulators too). An output slot no
input-side participant holds is BOUND to an input-side slot whose members
correspond one to one by isoform-level reference identity; a tie is broken by
sorted rank and counted, never by list position (replaces finding F9). An
output slot that binds to nothing fans out.

Past the cap (more than LNG_MAX_VARIANTS copies) decision D6 applies, in order:
1. a participant none of whose slots reaches an output is read as ONE pool of
   its variants (``<stId>::pool``, wired by the generator, combined by OR:
   decision D5), and the reaction is enumerated over the rest;
2. if still over, every input-side participant with a slot outside the output
   variants is pooled, giving one copy per output variant;
3. if still over, ONE copy reads every slot-bearing input-side participant as
   a pool and writes its outputs by plain stable id (counted).
The first catalog arm used only a plain-id single copy; nothing produced those
plain ids, so a capped reaction was cut from everything upstream (IFN alpha/beta
"Expression of IFN-induced genes": 8 perturbations x 25 readouts).
"""
import uuid
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Sequence, Set, Tuple

import pandas as pd

from src import variant_keys as vk
from src.env_flags import env_flag

# `participant` is the curated catalyst/regulator the row came from (a bare
# set's copies name its MEMBERS in entity_id), read by depleter pooling.
_CAT_REG_COLUMNS = ["reaction_id", "entity_id", "edge_type", "uuid", "reaction_uuid", "participant"]

STATS: Counter = Counter()

_PARTICIPANT_CYPHER = """
UNWIND $rids AS rid
MATCH (r:ReactionLikeEvent {stId: rid})
OPTIONAL MATCH (r)-[i:input]->(ie:PhysicalEntity)
WITH r, collect(DISTINCT [ie.stId, coalesce(i.stoichiometry, 1)]) AS ins
OPTIONAL MATCH (r)-[o:output]->(oe:PhysicalEntity)
WITH r, ins, collect(DISTINCT [oe.stId, coalesce(o.stoichiometry, 1)]) AS outs
OPTIONAL MATCH (r)-[:catalystActivity]->(:CatalystActivity)-[:physicalEntity]->(c:PhysicalEntity)
WITH r, ins, outs, collect(DISTINCT c.stId) AS cats
OPTIONAL MATCH (r)-[:regulatedBy]->(:PositiveRegulation)-[:regulator]->(p:PhysicalEntity)
WITH r, ins, outs, cats, collect(DISTINCT p.stId) AS pos
OPTIONAL MATCH (r)-[:regulatedBy]->(:NegativeRegulation)-[:regulator]->(n:PhysicalEntity)
RETURN r.stId AS rid, ins, outs, cats, pos, collect(DISTINCT n.stId) AS neg
"""


def fetch_participants(graph, reaction_ids: Sequence[str]) -> Dict[str, dict]:
    """reaction stId -> {"in": {stId: stoich}, "out": {...}, "cat": [...],
    "pos": [...], "neg": [...]}, everything sorted for determinism."""
    out: Dict[str, dict] = {}
    rids = sorted(set(str(r) for r in reaction_ids))
    for k in range(0, len(rids), 500):
        for row in graph.run(_PARTICIPANT_CYPHER, rids=rids[k:k + 500]).data():
            def stoich(pairs):
                d: Dict[str, int] = {}
                for s, n in pairs:
                    if s:
                        d[str(s)] = d.get(str(s), 0) + int(n or 1)
                return dict(sorted(d.items()))
            out[row["rid"]] = {
                "in": stoich(row["ins"]), "out": stoich(row["outs"]),
                "cat": sorted(x for x in row["cats"] if x),
                "pos": sorted(x for x in row["pos"] if x),
                "neg": sorted(x for x in row["neg"] if x),
            }
    return out


def _slots_of(participants: Sequence[str]) -> Set[str]:
    out: Set[str] = set()
    for p in participants:
        if vk.is_set(p):
            out.add(p)
        elif vk.is_complex(p) and not vk.is_capped(p):
            out |= set(vk.own_slots(p))
    return out


_sig_cache: Dict[Tuple[str, bool], Tuple[str, ...]] = {}   # keyed by (member, LNG_BIND_STOICH)


def _reference_signature(member: str) -> Tuple[str, ...]:
    """Isoform-level identity of a set member: the sorted multiset of its
    leaves' reference entities (a member complex keeps its leaf multiset)."""
    stoich = env_flag("LNG_BIND_STOICH")
    if (member, stoich) in _sig_cache:
        return _sig_cache[(member, stoich)]
    from src.neo4j_connector import get_reference_entity_id
    from src.reaction_generator import get_terminal_components
    if vk.is_complex(member) and stoich:
        leaves = _leaf_multiset(member)
    else:
        leaves = sorted(get_terminal_components(member)) if vk.is_complex(member) else [member]
    sig = tuple(sorted(str(get_reference_entity_id(x) or x) for x in leaves))
    _sig_cache[(member, stoich)] = sig
    return sig


def _leaf_multiset(entity: str, depth: int = 0) -> List[str]:
    """The leaves of a complex with their stoichiometry, as a multiset
    (deltasignal specs/048 B3). ``get_terminal_components`` returns a set, so a
    homodimer (MAPK1 dimer, R-HSA-5675354) had the signature of its monomer
    (MAPK1, R-HSA-59282), and "Cytosolic DUSPs dephosphorylate MAPKs"
    (R-HSA-5675376) bound p-MAPK1 to the MAPK1 DIMER and the p-MAPK1 dimer to
    the monomer, by sorted rank. Every component, a set included, contributes
    its leaves times its stoichiometry (a set slot with stoichiometry 2 lists
    each member's leaves twice). Input and output signatures go through the
    same rule, so binding compares like with like."""
    from src.neo4j_connector import get_complex_components
    from src.reaction_generator import get_terminal_components
    if depth > 10 or not vk.is_complex(entity):
        return sorted(get_terminal_components(entity)) or [entity]
    out: List[str] = []
    for comp, st in sorted(get_complex_components(entity).items()):
        out.extend(_leaf_multiset(comp, depth + 1) * int(st or 1))
    return sorted(out) or [entity]


def bind_output_slots(input_side: Set[str], output_slots: Set[str]) -> Dict[str, Tuple[str, Dict[str, str]]]:
    """Output-only slot -> (input-side slot, {input member: output member}).

    A binding exists when every member of the output slot has a member of the
    input slot with the same reference signature, one to one. A signature
    shared by several members is paired by sorted rank (counted). The first
    input-side slot, in sorted order, that binds is used."""
    bound: Dict[str, Tuple[str, Dict[str, str]]] = {}
    free_in = sorted(s for s in input_side if s not in output_slots)
    for w in sorted(output_slots - input_side):
        wm = vk.flat_members(w)
        for u in free_in:
            um = vk.flat_members(u)
            if len(um) != len(wm):
                continue
            by_sig_u, by_sig_w = defaultdict(list), defaultdict(list)
            for m in um:
                by_sig_u[_reference_signature(m)].append(m)
            for m in wm:
                by_sig_w[_reference_signature(m)].append(m)
            if sorted((k, len(v)) for k, v in by_sig_u.items()) != \
               sorted((k, len(v)) for k, v in by_sig_w.items()):
                continue
            mapping: Dict[str, str] = {}
            for k, ms in by_sig_u.items():
                if len(ms) > 1:
                    STATS["slot_binding_ties"] += 1
                for a, b in zip(sorted(ms), sorted(by_sig_w[k])):
                    mapping[a] = b
            bound[w] = (u, mapping)
            STATS["output_slots_bound"] += 1
            break
        else:
            STATS["output_slots_free"] += 1
    return bound


OMIT = "__omit_outputs__"     # a choice's outputs NOT written by its copy (deltasignal specs/186 amendment 2)
_gene_name_cache: Dict[str, Tuple[bool, Tuple[str, ...]]] = {}
_GENE_NAME_CYPHER = """
MATCH (e:DatabaseObject {stId: $s})-[:referenceEntity]->(r)
RETURN labels(r) AS labels, r.geneName AS names
"""


def _gene_names(entity: str) -> Tuple[bool, Tuple[str, ...]]:
    """(is a gene, gene names with the primary one first) of a sequence entity, read from its reference entity;
    (False, ()) for anything without one (a complex, a set, a small molecule)."""
    f = vk._lookups.get("gene_names")
    if f is not None:
        return f(entity)
    if vk._lookups:          # lookups are stubbed (offline tests) and none names genes: nothing is a gene
        return (False, ())
    if entity not in _gene_name_cache:
        from src.neo4j_connector import get_graph
        rows = get_graph().run(_GENE_NAME_CYPHER, s=entity).data()
        if not rows or not rows[0]["names"]:
            _gene_name_cache[entity] = (False, ())
        else:
            _gene_name_cache[entity] = ("ReferenceDNASequence" in (rows[0]["labels"] or []),
                                        tuple(str(n).upper() for n in rows[0]["names"]))
    return _gene_name_cache[entity]


def gene_product_map(parts: dict) -> Optional[Tuple[str, Dict[str, Dict[str, List[Tuple[Optional[str], str]]]], List[str]]]:
    """LNG_GENE_PRODUCT_BINDING (deltasignal specs/186 amendment 2): the gene-set shape of a reaction.

    "Expression of IFNG-stimulated genes" (R-HSA-1031716) has ONE input, a set of 74 genes, and 15 outputs: their
    products as sets, single proteins and one complex. Slots are bound by reference entity, and a gene (ENSEMBL) and
    its protein (UniProt) have different ones, so every gene made every product. Both carry the gene's name.

    Returns (gene slot, {output: {gene member: [(slot or None, the output member it encodes)]}}, genes with a
    product), or None when the reaction is not of this shape: exactly one input that is a set of two or more genes,
    and at least one output holding a product of one of them. An output is a product of a gene when it is that
    gene's sequence entity, a set holding it, or a complex with it as a component or as a member of one of its
    sets. A product's gene is found by its primary name among the genes' names, then by the gene's primary name
    among the product's names; a name two genes of the set share pairs nothing. An output no gene of the set
    encodes is left out of the map and written by every copy, as before."""
    slots = []
    for p in parts["in"]:
        if vk.is_set(p):
            ms = vk.flat_members(p)
            if len(ms) >= 2 and all(_gene_names(m)[0] for m in ms):
                slots.append(p)
    if len(slots) != 1:
        return None
    u = slots[0]
    by_any: Dict[str, Optional[str]] = {}
    primary: Dict[str, str] = {}
    for g in vk.flat_members(u):
        names = _gene_names(g)[1]
        if names:
            primary[g] = names[0]
        for n in names:
            by_any[n] = g if n not in by_any else None          # None: shared by two genes

    def gene_of(m: str) -> Optional[str]:
        is_gene, names = _gene_names(m)
        if is_gene or not names:
            return None
        if by_any.get(names[0]):
            return by_any[names[0]]
        hits = {g for g, pn in primary.items() if pn in names}
        return hits.pop() if len(hits) == 1 else None

    mapped: Dict[str, Dict[str, List[Tuple[Optional[str], str]]]] = {}
    for o in parts["out"]:
        enc: Dict[str, List[Tuple[Optional[str], str]]] = defaultdict(list)
        if vk.is_set(o):
            for m in vk.flat_members(o):
                gname = gene_of(m)
                if gname:
                    enc[gname].append((o, m))
        elif vk.is_complex(o) and not vk.is_capped(o):
            for c in vk._components(o):
                if vk.is_set(c):
                    for m in vk.flat_members(c):
                        gname = gene_of(m)
                        if gname:
                            enc[gname].append((c, m))
                else:
                    gname = gene_of(c)
                    if gname:
                        enc[gname].append((None, c))
        else:
            gname = gene_of(o)
            if gname:
                enc[gname].append((None, o))
        if enc:
            mapped[o] = dict(enc)
    if not mapped:
        return None
    return u, mapped, sorted({g for enc in mapped.values() for g in enc})


def _gene_product_choices(parts: dict, limit: int, gp) -> Tuple[List[Dict[str, str]], bool]:
    """One copy per gene that has a product (times the choices of every other participant, and of the slots of
    its own outputs that the gene does not fix): the copy reads that gene and writes only the outputs it encodes,
    plus the outputs the map leaves out."""
    u, mapped, genes = gp
    rest = [p for p in list(parts["in"]) + parts["cat"] + parts["pos"] + parts["neg"] if p != u]
    result: List[Dict[str, str]] = []
    seen: Set[frozenset] = set()
    for base in vk.reaction_choices(rest, limit=limit + 1):
        for g in genes:
            start = dict(base)
            start[u] = g
            kept = [o for o in parts["out"] if o not in mapped or g in mapped[o]]
            omit = [o for o in parts["out"] if o in mapped and g not in mapped[o]]
            if omit:
                start[OMIT] = "|".join(sorted(omit))
            # each slot the gene's product sits in: one alternative per member it encodes there
            fixed: Dict[str, List[str]] = defaultdict(list)
            for o in kept:
                for slot, m in mapped.get(o, {}).get(g, []):
                    if slot is not None and m not in fixed[slot]:
                        fixed[slot].append(m)
            pending = [start]
            for slot in sorted(fixed):
                pending = [{**c, slot: m} for c in pending for m in sorted(fixed[slot])]
            while pending:
                cur = pending.pop()
                extra = _open_slots(kept, cur)
                if extra:
                    pending.extend({**cur, **more} for more in vk.reaction_choices(extra, limit=limit + 1))
                else:
                    key = frozenset(cur.items())
                    if key not in seen:
                        seen.add(key)
                        result.append(cur)
                if len(result) + len(pending) > limit:
                    return result + pending, True
    STATS["gene_product_reactions"] += 1
    STATS["gene_product_unmapped_outputs"] += len(parts["out"]) - len(mapped)
    return result, False


def _choices(parts: dict, limit: int) -> Tuple[List[Dict[str, str]], bool]:
    """All copies of one reaction (choices), and whether the cap was hit."""
    if env_flag("LNG_GENE_PRODUCT_BINDING"):
        gp = gene_product_map(parts)
        if gp is not None:
            return _gene_product_choices(parts, limit, gp)
    input_side = list(parts["in"]) + parts["cat"] + parts["pos"] + parts["neg"]
    outputs = list(parts["out"])
    in_slots, out_slots = _slots_of(input_side), _slots_of(outputs)
    bound = bind_output_slots(in_slots, out_slots)
    # outputs whose slots are all bound contribute no free variable
    free_outputs = [o for o in outputs if not (_slots_of([o]) and _slots_of([o]) <= set(bound))]
    base = list(vk.reaction_choices(input_side + free_outputs, limit=limit + 1))
    result: List[Dict[str, str]] = []
    # An output with one bound slot and one shared slot stays in free_outputs, so
    # its bound slot is enumerated and then overwritten by the binding below:
    # |members| identical choices per real copy (deltasignal week review
    # 2026-10-15: 2,905 duplicate reaction nodes in the canonical build). Keep
    # the first of each identical choice, before the cap is tested.
    seen: Set[frozenset] = set()

    def keep(c: Dict[str, str]) -> None:
        key = frozenset(c.items())
        if key not in seen:
            seen.add(key)
            result.append(c)

    for sig in base:
        sig = dict(sig)
        for w, (u, mapping) in bound.items():
            if u in sig and sig[u] in mapping:
                sig[w] = mapping[sig[u]]
        # a bound member complex may open slots of its own: fan them out
        pending = [sig]
        while pending:
            cur = pending.pop()
            extra = _open_slots(outputs, cur)
            if not extra:
                keep(cur)
                continue
            for more in vk.reaction_choices(extra, limit=limit + 1):
                pending.append({**cur, **more})
            if len(result) + len(pending) > limit:
                for c in pending:
                    keep(c)
                return result, len(result) > limit
        if len(result) > limit:
            return result, True
    return result, len(result) > limit


def _protein_refs(entity: str, sig: Dict[str, str]) -> Set[str]:
    """Reference entities (proteins and RNAs) of a participant's variant under `sig`."""
    from src.neo4j_connector import get_reference_entity_id
    try:
        key = vk.vkey(entity, sig)
    except KeyError:
        return set()
    return {r for r in (get_reference_entity_id(x) for x in vk.variant_leaves(key)) if r}


def balance_choices(parts: dict, choices: List[Dict[str, str]]) -> List[Dict[str, str]]:
    """LNG_BALANCE_CHOICES (deltasignal specs/101): drop copies whose protein content does not balance.

    An output set whose members differ in composition from the input set's (MDM2 forms homo- or
    heterodimers: {MDM2, MDM4} -> {MDM2 dimer, MDM2:MDM4}) is not bound to it, so every input
    member is paired with every output member, and a copy can make MDM4 from MDM2 alone. A copy
    scores d = proteins its outputs gain over its inputs + proteins its inputs lose (reference
    entities; inputs only, not catalysts or regulators). It is dropped when a copy with the same
    outputs AND a copy with the same input-side choice both score lower, so an input member with
    no balanced partner (incomplete curation) keeps its route."""
    if len(choices) < 2:
        return choices
    inputs = sorted(parts["in"])
    input_side = inputs + sorted(parts["cat"]) + sorted(parts["pos"]) + sorted(parts["neg"])
    outputs = sorted(parts["out"])

    def keys(es, sig):
        out = []
        for e in es:
            try:
                out.append(vk.vkey(e, sig))
            except KeyError:
                out.append(e)
        return tuple(out)

    scored = []
    for sig in choices:
        i = set().union(*[_protein_refs(e, sig) for e in inputs]) if inputs else set()
        o = set().union(*[_protein_refs(e, sig) for e in outputs]) if outputs else set()
        scored.append((sig, len(o - i) + len(i - o), keys(input_side, sig), keys(outputs, sig)))
    best_out: Dict[tuple, int] = {}
    best_in: Dict[tuple, int] = {}
    for _, d, ik, ok in scored:
        best_out[ok] = min(d, best_out.get(ok, d))
        best_in[ik] = min(d, best_in.get(ik, d))
    kept = [sig for sig, d, ik, ok in scored if not (d > best_out[ok] and d > best_in[ik])]
    STATS["balance_dropped"] += len(choices) - len(kept)
    if len(kept) < len(choices):
        STATS["balance_reactions"] += 1
    return kept


def _missing_slots(e: str, sig: Dict[str, str], depth: int = 0) -> Set[str]:
    """Slots `e` needs under `sig` that `sig` does not assign, followed
    through chosen members recursively (a bound set's chosen member complex
    can open slots of its own)."""
    if depth > 12:
        return set()
    if vk.is_set(e):
        if e not in sig:
            return {e}
        return _missing_slots(sig[e], sig, depth + 1)
    if vk.is_complex(e) and not vk.is_capped(e):
        return {x for x in vk._complex_slots(e, sig) if x not in sig}
    return set()


def _open_slots(entities: Sequence[str], sig: Dict[str, str]) -> List[str]:
    """Sets still unassigned in `entities` under `sig` (to be fanned out)."""
    out: Set[str] = set()
    for e in entities:
        out |= _missing_slots(e, sig)
    return sorted(out)


POOL_SUFFIX = vk.POOL_SUFFIX


def deep_slots(p: str) -> Set[str]:
    """Every slot a participant can open, through chosen member complexes."""
    out: Set[str] = set()
    todo = list(_slots_of([p]))
    while todo:
        x = todo.pop()
        if x in out:
            continue
        out.add(x)
        for m in vk.flat_members(x):
            if vk.is_complex(m) and not vk.is_capped(m):
                todo += vk.own_slots(m)
    return out


def _without(parts: dict, pooled: Set[str]) -> dict:
    return {"in": {e: n for e, n in parts["in"].items() if e not in pooled},
            "out": parts["out"],
            "cat": [e for e in parts["cat"] if e not in pooled],
            "pos": [e for e in parts["pos"] if e not in pooled],
            "neg": [e for e in parts["neg"] if e not in pooled]}


def capped_fallback(parts: dict, limit: int) -> Tuple[List[Optional[Dict[str, str]]], Set[str], int]:
    """(choices, pooled participants, D6 step) for a reaction over the cap."""
    inside = list(parts["in"]) + parts["cat"] + parts["pos"] + parts["neg"]
    outputs = list(parts["out"])
    out_slots: Set[str] = set()
    for o in outputs:
        out_slots |= deep_slots(o)
    bound = bind_output_slots(_slots_of(inside), _slots_of(outputs))
    reach = out_slots | {u for (u, _) in bound.values()}
    if env_flag("LNG_GENE_PRODUCT_BINDING"):
        gp = gene_product_map(parts)
        if gp is not None:
            reach |= {gp[0]}
    slots = {x: deep_slots(x) for x in inside}
    # Step 1 pools only participants that share no slot with a kept one:
    # pooling A while a kept B fixes A's slot S would let each copy read every
    # S variant of A (decision D2, one choice per set per reaction; review of
    # vn6). Shrink to a fixed point.
    step1 = {x for x in inside if slots[x] and not (slots[x] & reach)}
    while True:
        kept_slots = set().union(*[slots[x] for x in inside if x not in step1]) if inside else set()
        shrink = {x for x in step1 if slots[x] & kept_slots}
        if not shrink:
            break
        step1 -= shrink
    step2 = {x for x in inside if slots[x] and not (slots[x] <= reach)}
    for step, pooled in ((1, step1), (2, step2)):
        choices, over = _choices(_without(parts, pooled), limit)
        if not over and choices:
            return list(choices), set(pooled), step
    return [None], {x for x in inside if slots[x]}, 3


def build_variant_reactions(graph, reaction_ids: Sequence[str]
                            ) -> Tuple[pd.DataFrame, Dict[str, tuple], pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """(reaction_id_map, vr_entities, catalyst_map, negative_regulator_map,
    positive_regulator_map) for LNG_VARIANT_NODES=1."""
    STATS.clear()
    cap = vk._max_variants()
    parts_by_rx = fetch_participants(graph, reaction_ids)
    # specs/102: a summation regulator is read as ONE pool of its variants, added
    # after the copies are chosen, so it never multiplies them or pushes a
    # reaction past the cap (as a curated participant it took the RBL1/RBL2
    # phosphorylations over the cap and broke their recycle pools).
    supplement: Dict[str, Dict[str, List[str]]] = {}
    if env_flag("LNG_SUMMATION_REGULATIONS"):
        from src.summation_regulations import summation_regulations
        supplement = summation_regulations(graph, reaction_ids)
    rows: List[dict] = []
    vr_entities: Dict[str, tuple] = {}
    cat_rows: List[dict] = []; neg_rows: List[dict] = []; pos_rows: List[dict] = []
    for rx in sorted(parts_by_rx):
        parts = parts_by_rx[rx]
        found, over = _choices(parts, cap if cap > 0 else 10 ** 9)
        if found and not over and env_flag("LNG_BALANCE_CHOICES"):
            found = balance_choices(parts, found)
        choices: List[Optional[Dict[str, str]]] = list(found)
        if not found and not over:
            # Never drop a reaction silently: zero copies means a set with no
            # members reached the enumeration, i.e. the structure is wrong.
            raise ValueError(f"{rx}: the variant enumeration produced no copy")
        pooled: Set[str] = set()
        if over:
            STATS["reactions_over_cap"] += 1
            choices, pooled, step = capped_fallback(parts, cap)
            STATS[f"capped_step{step}"] += 1
            STATS["pooled_participants"] += len(pooled)
        STATS["copies"] += len(choices)
        for sig in choices:
            uid = str(uuid.uuid4())

            def name(e, s=sig, pooled=pooled, output=False):
                # pooling applies to the input side only; an output is written
                # by its key (or plain stId in step 3)
                if e in pooled and not output:
                    return e + POOL_SUFFIX
                return e if s is None else vk.vkey(e, s)
            ins: Counter = Counter()
            outs: Counter = Counter()
            for e, n in parts["in"].items():
                ins[name(e)] += n
            omitted = set((sig or {}).get(OMIT, "").split("|")) - {""}
            for e, n in parts["out"].items():
                if e not in omitted:
                    outs[name(e, output=True)] += n
            rows.append({"uid": uid, "reactome_id": rx, "input_hash": None, "output_hash": None})
            vr_entities[uid] = (sorted(ins), sorted(outs), dict(ins), dict(outs))
            for lst, target in ((parts["cat"], cat_rows), (parts["neg"], neg_rows), (parts["pos"], pos_rows)):
                for e in lst:
                    target.append({"reaction_id": rx, "entity_id": name(e),
                                   "edge_type": "catalyst" if target is cat_rows else "regulator",
                                   "uuid": str(uuid.uuid4()), "reaction_uuid": uid,
                                   "participant": e})
            for sign, target in (("neg", neg_rows), ("pos", pos_rows)):
                for e in supplement.get(rx, {}).get(sign, []):
                    target.append({"reaction_id": rx, "entity_id": e + POOL_SUFFIX,
                                   "edge_type": "regulator", "uuid": str(uuid.uuid4()),
                                   "reaction_uuid": uid, "participant": e})
                    STATS["summation_regulator_rows"] += 1
    rid_map = pd.DataFrame(rows, columns=["uid", "reactome_id", "input_hash", "output_hash"])
    mk = lambda r: pd.DataFrame(r, columns=_CAT_REG_COLUMNS)  # noqa: E731
    return rid_map, vr_entities, mk(cat_rows), mk(neg_rows), mk(pos_rows)
