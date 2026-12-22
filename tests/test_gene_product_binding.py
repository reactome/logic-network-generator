"""deltasignal specs/186 amendment 2: a gene of a gene set makes its own product only (no database)."""
import pytest

from src import variant_emission as ve
from src import variant_keys as vk

GENES = {"gA": ("A",), "gB": ("B", "B_OLD"), "gC": ("C",), "gD": ("D",)}
PRODUCTS = {"pA": ("A",), "pB": ("B_NEW", "B"), "pC": ("C",), "pD": ("D",), "pX": ("X",)}


@pytest.fixture
def world(monkeypatch):
    monkeypatch.setenv("LNG_GENE_PRODUCT_BINDING", "1")
    labels = {"GENES": ["DefinedSet"], "PSET": ["DefinedSet"], "REGSET": ["DefinedSet"], "CPLX": ["Complex"],
              "CSET": ["DefinedSet"], "XSET": ["DefinedSet"]}
    members = {"GENES": ["gA", "gB", "gC", "gD"], "PSET": ["pA", "pB"], "REGSET": ["r1", "r2"], "CSET": ["pC", "pX"],
               "XSET": ["pX", "pY"]}
    vk._lookups.update(labels=lambda s: labels.get(s, ["EntityWithAccessionedSequence"]),
                       components=lambda s: {"CPLX": ["CSET", "pD"]}.get(s, []),
                       members=lambda s: members.get(s, []), atomic_sets=lambda: set(), max_variants=lambda: 512,
                       gene_names=lambda s: (s in GENES, GENES.get(s) or PRODUCTS.get(s) or ()))
    vk.reset_caches()
    ve.STATS.clear()
    ve._sig_cache.clear()
    monkeypatch.setattr(ve, "_reference_signature", lambda m: (m,))     # no database: each entity is its own reference
    yield
    vk._lookups.clear()
    vk.reset_caches()


def parts(outs, pos=()):
    return {"in": {"GENES": 1}, "out": {o: 1 for o in outs}, "cat": [], "pos": list(pos), "neg": []}


def written(p, sig):
    omit = set(sig.get(ve.OMIT, "").split("|")) - {""}
    return sorted(vk.vkey(o, sig) for o in p["out"] if o not in omit)


def test_each_gene_writes_only_its_own_product(world):
    p = parts(["PSET", "pC"])
    choices, over = ve._choices(p, 512)
    assert not over
    assert sorted((c["GENES"], tuple(written(p, c))) for c in choices) == [
        ("gA", ("pA",)), ("gB", ("pB",)), ("gC", ("pC",))]         # gD has no product here: no copy


def test_a_synonym_pairs_a_gene_with_its_product(world):
    # pB's primary name is B_NEW; gB is found by its own primary name B among pB's names
    assert ve.gene_product_map(parts(["PSET"]))[1]["PSET"]["gB"] == [("PSET", "pB")]


def test_a_complex_output_is_written_by_the_genes_of_its_components(world):
    p = parts(["CPLX"])
    choices, _ = ve._choices(p, 512)
    got = sorted((c["GENES"], tuple(written(p, c))) for c in choices)
    assert ("gC", ("CPLX::variant::CSET=pC",)) in got              # the gene fixes its own slot
    assert sorted(w for g, w in got if g == "gD") == [("CPLX::variant::CSET=pC",), ("CPLX::variant::CSET=pX",)]
    assert {g for g, _ in got} == {"gC", "gD"}


def test_other_participants_still_multiply_the_copies(world):
    p = parts(["PSET"], pos=["REGSET"])
    choices, _ = ve._choices(p, 512)
    assert sorted((c["GENES"], c["REGSET"]) for c in choices) == [("gA", "r1"), ("gA", "r2"), ("gB", "r1"), ("gB", "r2")]


def test_an_output_no_gene_encodes_is_written_by_every_copy(world):
    p = parts(["PSET", "XSET"])
    choices, _ = ve._choices(p, 512)
    assert sorted((c["GENES"], tuple(written(p, c))) for c in choices) == [
        ("gA", ("pA", "pX")), ("gA", ("pA", "pY")), ("gB", ("pB", "pX")), ("gB", ("pB", "pY"))]
    assert ve.STATS["gene_product_unmapped_outputs"] == 1


def test_not_the_shape_or_flag_off_is_the_old_enumeration(world, monkeypatch):
    assert ve.gene_product_map({"in": {"PSET": 1}, "out": {"pC": 1}, "cat": [], "pos": [], "neg": []}) is None
    assert ve.gene_product_map(parts(["XSET"])) is None             # no output is a product of a gene of the set
    monkeypatch.setenv("LNG_GENE_PRODUCT_BINDING", "0")
    choices, _ = ve._choices(parts(["PSET"]), 512)
    assert len(choices) == 8 and all(ve.OMIT not in c for c in choices)     # 4 genes x 2 products, as before


def test_the_gene_set_is_never_pooled_past_the_cap(world):
    p = parts(["PSET"], pos=["REGSET"])
    choices, pooled, step = ve.capped_fallback(p, 3)                 # 4 copies > 3
    assert "GENES" not in pooled and pooled == {"REGSET"} and step == 1
    assert sorted(c["GENES"] for c in choices) == ["gA", "gB"]


def test_a_copy_proxies_only_the_species_it_writes(world):
    from src import logic_network_generator as lng
    assert lng._copy_writes({"pA"}, "PSET")                       # a member of the set
    assert not lng._copy_writes({"pC"}, "PSET")
    assert lng._copy_writes({"CPLX::variant::CSET=pC"}, "CPLX")   # a variant of the complex
    assert not lng._copy_writes({"", "pD"}, "CPLX")
