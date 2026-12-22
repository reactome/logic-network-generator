# Pipeline Settings

How to configure the **logic-network-generator (LNG)** + **DeltaSignal** pipeline
when running it. This is aimed at someone standing the pipeline up, not tuning
the model.

## TL;DR

**Do not set the tuning flags.** The `LNG_*` (generator) and `DS_*` (solver)
defaults are the validated winning configuration — they are the correct values
baked into code, and overriding them is only for benchmarking experiments.

The only things you configure for a normal run are **environment settings**:
where Neo4j is, and which Reactome release you're on. Everything else is a
default.

## 1. Settings you MUST set (environment)

### Neo4j connection (LNG)
The generator reads the Reactome graph from Neo4j. Defaults are for a local dev
instance and are almost certainly not yours:

| Variable | Default | Set to |
|---|---|---|
| `NEO4J_URL` | `bolt://localhost:7687` | your Reactome Neo4j bolt URL |
| `NEO4J_USER` | `neo4j` | your user |
| `NEO4J_PASSWORD` | `test` | your password |

### Reactome release alignment (the #1 gotcha)
Everything must be the **same Reactome release**. Current canonical release is
**Release97**. LNG already defaults to 97, so this lines up automatically —
you just must not mix versions:

- The **Neo4j graph** must be the Release97 database.
- The **diagram set** on disk must be the Release97 diagrams (see
  `LNG_DIAGRAM_DIR` below). Diagram connectivity is on by default and reads
  these.
- Any **ground truth** you score against must also be Release97.

Mixing releases (e.g. a v96 diagram set against a v97 graph) does not error —
it silently produces networks that are unscoreable or subtly wrong. If in doubt,
verify all three are Release97 before trusting results.

### Diagram directory (LNG)
| Variable | Default | Set it if |
|---|---|---|
| `LNG_DIAGRAM_DIR` | `~/reactome-diagrams/97` | your Release97 diagram JSON lives elsewhere |

## 2. Settings you MIGHT set (situational)

| Variable | Repo | Default | Set it if |
|---|---|---|---|
| `DS_PATHWAY_CATALOG` | DeltaSignal | `/app/pathway_catalog` | using the `GET /api/pathways` catalog flow — point it at LNG's output directory |
| `DS_REACTOME_ENRICH` | DeltaSignal | `1` (on) | set `0` when running offline or when you don't need Reactome display names — skips reactome.org calls (degrades gracefully either way; this just avoids the latency) |
| `LNG_MAX_VARIANTS` | LNG | `512` | leave it; only change if a specific very large complex still blows up generation |

## 3. Tuning flags — leave at defaults

These encode the validated model/generator behavior. **Do not change them for a
production run** — they are listed here only so you know what you're getting and
what NOT to touch. Overriding is for A/B benchmarking only.

**Generator (LNG):**

| Variable | Default | Meaning |
|---|---|---|
| `LNG_COMPLEX_AS_NODE` | `1` | a Complex is one node (the key connectivity fix) |
| `LNG_SET_EXPAND` | `1` | expand EntitySets to members at matching granularity |
| `LNG_DIAGRAM_CONNECTIVITY` | `1` | union diagram-drawn reaction pairs into connectivity |
| `LNG_DIAGRAM_BRIDGE` | `0` | legacy additive diagram bridges (measured harmful; off) |
| `LNG_BOUNDARY_HIERARCHY` | `1` | decompose a root complex one `hasComponent` level at a time (deltasignal specs/030) |
| `LNG_SET_POOL` | `1` | one OR node per set-valued catalyst or regulator (deltasignal specs/033) |
| `LNG_POOL_ACTIVE_VIA` | `made_from` | how a pool's active form is found (deltasignal specs/039) |
| `LNG_CAP_POOLS` | `1` | past the variant cap, one OR pool per set instead of an all-required bundle (deltasignal specs/045) |
| `LNG_RECYCLE_POOLS` | `1` | write a modified protein's return to the complex it starts in as a pool with several resting states, plus a structural `recycle` edge from the free copy to the starting copy in `boundary_edges.csv` (p130/p107 in Mitotic G1; deltasignal specs/081) |
| `LNG_RELEASE_POOLS` | `1` | a protein bound, modified and released by a complex, whose released copy carries on (beta-catenin and the destruction complex), as a free/bound pool whose released copy reads the free state; writes `released_twin` and `recycle` edges (deltasignal specs/086) |
| `LNG_UB_LIGASE_UNIT` | `1` | a ubiquitination does not deplete its own ligase: a leaf of the catalyst's curated `activeUnit`, or of a complex released unchanged, that leaves the reaction unmodified is not the substrate (CKS1B under SCF(Skp2); deltasignal specs/089) |
| `LNG_BALANCE_CHOICES` | `1` | drop a reaction copy whose chosen set members do not balance (its outputs gain, or its inputs lose, proteins) when better-balanced copies exist with the same outputs and with the same input choice: MDM2 alone no longer makes MDM2:MDM4, p-STAT6 no longer makes the STAT3 dimer (deltasignal specs/101) |
| `LNG_SUMMATION_REGULATIONS` | `1` | a curation supplement: three regulations Reactome states in a reaction's summation but not in its event graph, as structural rules in pathways holding the source reaction (RB1:E2F inhibits E2F1/2/3-stimulated transcription; AKT's p-T-p21/p27 inhibits Cip/Kip binding to cyclin:CDK; the p-Y-Cip/Kip CDK4/6 complex activates CDK4/6 catalysis). Each regulator is one pool of its variants. `0` builds Release 97 alone (deltasignal specs/102) |
| `LNG_GENE_PRODUCT_BINDING` | `1` | where a reaction's one input is a set of two or more genes, each gene gets its own copies, which read that gene and write only the outputs it encodes (its protein, a set holding it, or a complex containing it; paired by gene name). Before, every gene made every product, because a gene and its protein have different reference entities. The readout proxy file lists a producing copy only for the species it writes. `0` restores the earlier networks (deltasignal specs/186 amendment 2: curator held-out 56 fixed / 0 broken, 31 reactions in 15 of 92 pathways) |
| `LNG_SPECIALIZATION_BRIDGE` | `add` | join a generic complex of sets and the specific member combination Reactome curates under another id, ordered by `precedingEvent` (`specialization` OR edges; `replace` \| `off`; deltasignal specs/067) |
| `LNG_SPECIALIZATION_CLOSED` | `twin` | a specialization in-edge does not open a carrier loop (`off`; deltasignal specs/068) |
| `LNG_CATALYST_BUNDLE` | `0` | legacy; subsumed by `LNG_COMPLEX_AS_NODE` |
| `LNG_HANDOFF_EDGES` | `0` | precedingEvent hand-off bridges (net-negative, off) |

A switch takes exactly `0` or `1`; any other value, or an `LNG_*` name the
generator does not read (a typo), stops the run at startup. The boolean
switches and their defaults are `BOOL_FLAGS` in `src/env_flags.py`; the
switches with other values are listed in `OTHER_FLAGS` there, and their
defaults are in the modules that read them (`src/specialization.py` for the two
above).

**Solver (DeltaSignal):** the defaults live in the deltasignal repo's
CLAUDE.md ("Solver Configuration"), which CI keeps in step with the code; they
are not repeated here, because this copy went stale (it gave `DS_AND_MODE`
`hill_log` and `DS_ASSEMBLY_LIMITING` `1`; the defaults are `hill_sat` and `0`).
If you didn't set a `DS_*` variable, it is at the validated default.

## 4. Running the solver

If you drive DeltaSignal over its HTTP API, two things matter:

- **Activity scale is asymmetric.** Send `observations` on the **0–100** scale
  (`0` = none, `1` = normal baseline, `100` = 100× normal). The returned
  `node_activities` are on the **0–1** internal scale — multiply by `100` to put
  them back on the display scale.
- **Parse once, solve many.** For many perturbations against the same pathway,
  call `POST /api/parse` once, keep the returned `network_id`, and pass it to
  each `POST /api/solve` instead of re-shipping the whole network. `network_id`
  is an in-memory, per-process cache, so re-parse if the server restarts.

Full request/response schemas: `deltasignal/docs/API.md`.

## Removed flags

These names are still **read**, and setting one is a hard error rather than a
no-op. A flag is removed once the question it existed to ask has been answered:
the spec keeps the evidence, the code does not keep a second path nobody
measures. Rejecting the name rather than ignoring it means a stale value in a
shell, a compose file or an unversioned benchmark script cannot quietly make a
run measure the default while the operator believes otherwise.

| flag | removed | why |
|---|---|---|
| `LNG_SHARE_VARIANT_NODES` | 2026-09-21 | Variant-node sharing is always on. Edges -21.5%, nodes -34.6% (no-op in 47 of 92 pathways), no pathway gains cyclic nodes, held-out net zero on both axes (deltasignal `specs/020-variant-node-sharing`). |
| `LNG_BOUNDARY_LEAF_REUSE` | 2026-09-21 | Boundary leaves never reuse a node the root complex can reach at the time the leaf is chosen. Held-out +173, p<1e-4 (deltasignal `specs/018-derived-edge-loops`). |
