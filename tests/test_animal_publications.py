"""Regression checks for exact producer claims and conservative treatment of reuse."""

import sys
from pathlib import Path

import pytest
from lxml import etree

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from verify_animal_publications import article_evidence  # noqa: E402

ACC = "GCA_000001234.1"
TAXON = "Apis cerana"


@pytest.mark.parametrize(
    "section,statement,approved",
    [
        ("Data availability", f"The final genome assembly was deposited in GenBank under {ACC}.", True),
        ("Introduction", f"Another genome assembly for this species is available in GenBank ({ACC}).", False),
        ("Introduction", f"A draft genome assembly of this species ({ACC}) has been deposited in GenBank.", False),
        ("Data availability", f"The genome assembly downloaded from GenBank is available under {ACC}.", False),
        ("Data availability", f"The genome assembly is available in GenBank under {ACC[:-1]}2.", False),
    ],
)
def test_deposition(section, statement, approved):
    title = f"A chromosome-level genome assembly of {TAXON}"
    root = etree.fromstring(
        f"<article><front><article-meta><abstract><p>We present a new assembly.</p>"
        f"</abstract></article-meta></front><body><sec><title>{section}</title>"
        f"<p>{statement}</p></sec></body></article>"
    )
    found = article_evidence(root, root.find("front/article-meta"), title, {ACC}, {ACC: {"species": TAXON}})
    assert (ACC in found) is approved


def test_two_haplotypes_and_comparison_table():
    alternate = "GCA_000001245.2"
    comparator = "GCA_000001230.3"

    def table(caption, *accessions):
        return (
            f"<table-wrap><caption>{caption}</caption><table><tr><td>Assembly accession</td>"
            + "".join(f"<td>{acc}</td>" for acc in accessions)
            + "</tr></table></table-wrap>"
        )

    tables = table("Genome assembly statistics", ACC, alternate) + table(
        "Comparison of genome assembly statistics", comparator
    )
    root = etree.fromstring(
        "<article><front><article-meta><abstract>We report an assembly.</abstract></article-meta></front><body>"
        + tables
        + "</body></article>"
    )
    inventory = {acc: {"species": TAXON} for acc in (ACC, alternate, comparator)}
    result = article_evidence(
        root, root.find("front/article-meta"), "The genome sequence of " + TAXON, set(inventory), inventory
    )
    assert set(result) == {ACC, alternate}


def test_paper_reporting_an_old_and_a_new_assembly():
    from verify_animal_publications import deposit_index, named_deposits

    old = "GCA_000349665.1"
    new = "GCA_017639785.1"
    meta = "<article-meta><abstract>We generated a chromosome-scale assembly.</abstract></article-meta>"
    paragraph = (
        f"The MesAur1.0 genome assembly is available in the NCBI database under BioProject PRJNA77669 (GenBank accession {old}). "
        f"The new BCM_Maur_2.0 genome assembly is available in NCBI under BioProject PRJNA705675 (GenBank accession {new})."
    )
    root = etree.fromstring(
        f"<article><front>{meta}</front><body><sec><title>Data Availability</title><p>{paragraph}</p></sec></body></article>"
    )
    title = "Construction of a new genome assembly for Mesocricetus auratus"
    inv = {
        acc: dict(
            assembly_name=name, species="Mesocricetus auratus", projects=pid, wgs="", scaffold_n50="", total_length=""
        )
        for acc, name, pid in [(old, "MesAur1.0", "PRJNA77669"), (new, "BCM_Maur_2.0", "PRJNA705675")]
    }
    meta = root.find("front/article-meta")
    assert set(article_evidence(root, meta, title, set(inv), inv)) == {new}
    assert set(named_deposits(root, meta, title, inv, deposit_index(inv))) == {new}


def test_multiple_observations_for_one_version():
    from animal_paper_evidence import excerpt, license_and_credit, mention_contexts

    root = etree.fromstring(f"""<article><front><article-meta><abstract>We present a genome.</abstract>
    <permissions><copyright-statement>Example authors</copyright-statement><license
    xmlns:xlink="http://www.w3.org/1999/xlink" xlink:href="https://creativecommons.org/licenses/by/4.0/"/>
    </permissions></article-meta></front><body><sec><title>Data availability</title>
    <table-wrap><label>Table 1</label><caption>Genome assembly statistics</caption><table>
    <tr><td>Assembly accession</td><td>{ACC}</td></tr></table></table-wrap>
    <p>Our final genome assembly was deposited in GenBank under {ACC}.</p></sec></body>
    <back><ref-list><ref id="r1"><label>4</label><mixed-citation>{ACC}</mixed-citation></ref></ref-list></back></article>""")
    meta = root.find("front/article-meta")
    inv = {ACC: {"species": TAXON}}
    evidence = article_evidence(root, meta, "The genome sequence of " + TAXON, {ACC}, inv)
    assert {obs.kind for obs in evidence[ACC]} == {"producer_table_row", "deposition_statement"}
    assert {obs.kind for _, obs in mention_contexts(root, {ACC})} == {
        "table_mention",
        "text_mention",
        "bibliography_mention",
    }
    for obs in evidence[ACC]:
        assert ACC in excerpt(obs.passage, obs.anchor)
    assert license_and_credit(meta) == ("https://creativecommons.org/licenses/by/4.0/", "Example authors")
    license_node = meta.find("permissions/license")
    license_node.set("{http://www.w3.org/1999/xlink}href", "https://creativecommons.org/licenses/by-nc/4.0/")
    assert license_and_credit(meta) == ("", "")
    assert excerpt("Unrelated words", ACC) == ""
