"""Build the downloadable animal publication index and validate its evidence relationships."""

import argparse
import csv
import gzip
import shutil
import sqlite3
import sys
import tempfile
from pathlib import Path

from animal_publication_supplements import FILES, supplement_url
from review_staged_export import SENSITIVE

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from genbargo import vgp  # noqa: E402
from genbargo.publications import preprint_approvals  # noqa: E402

SPEC = Path(__file__).resolve().parents[1] / "assembly_specifications"
SCHEMA = """
CREATE TABLE metadata(key TEXT PRIMARY KEY, value TEXT NOT NULL);
CREATE TABLE assemblies(accession TEXT PRIMARY KEY, species TEXT, taxid TEXT, assembly_name TEXT,
    genbank TEXT, refseq TEXT, pair_similarity TEXT, biosample TEXT, wgs TEXT, record_date TEXT,
    latest_uid INTEGER);
CREATE TABLE assembly_records(accession TEXT REFERENCES assemblies, assembly_uid TEXT,
    PRIMARY KEY(accession,assembly_uid));
CREATE TABLE projects(assembly_uid TEXT,project_uid TEXT,bioproject TEXT, PRIMARY KEY(assembly_uid,project_uid));
CREATE TABLE papers(paper_id TEXT PRIMARY KEY,doi TEXT,pmid TEXT,pmcid TEXT,title TEXT,archive_pubdate TEXT,
    retracted INTEGER NOT NULL DEFAULT 0);
CREATE TABLE entrez_links(source TEXT, source_uid TEXT, paper_id TEXT REFERENCES papers,
    PRIMARY KEY(source,source_uid,paper_id));
CREATE TABLE species_titles(taxid TEXT, paper_id TEXT REFERENCES papers,PRIMARY KEY(taxid,paper_id));
CREATE TABLE publisher_catalog(doi TEXT PRIMARY KEY,title TEXT,xml_url TEXT,availability TEXT);
CREATE TABLE article_search(pmcid TEXT PRIMARY KEY,has_body INTEGER,archive_status TEXT);
CREATE TABLE assembly_papers(accession TEXT REFERENCES assemblies,paper_id TEXT REFERENCES papers,
    relationship TEXT,locator TEXT,approval_date TEXT,
    PRIMARY KEY(accession,paper_id,relationship,locator));
CREATE TABLE paper_observations(
    accession TEXT NOT NULL REFERENCES assemblies, paper_id TEXT NOT NULL REFERENCES papers,
    evidence_type TEXT NOT NULL, locator TEXT NOT NULL, source_url TEXT NOT NULL,
    excerpt TEXT, license_url TEXT, credit TEXT,
    UNIQUE(accession,paper_id,evidence_type,locator,source_url,excerpt));
CREATE VIEW publication_evidence AS
    SELECT accession,paper_id,evidence_type,
           CASE WHEN evidence_type IN ('text_mention','table_mention','bibliography_mention')
                THEN 'lead' ELSE 'producer' END AS role,
           'assembly_version' AS scope,locator,source_url,excerpt,license_url,credit
    FROM paper_observations
    UNION ALL
    SELECT a.accession,a.paper_id,a.relationship,
           CASE WHEN a.relationship IN ('producer_journal','producer_preprint') THEN 'producer' ELSE 'lead' END,
           CASE a.relationship WHEN 'assembly_pubmed' THEN 'assembly_record'
                WHEN 'bioproject_pubmed' THEN 'bioproject'
                WHEN 'supplement_lead' THEN 'sample_and_project' ELSE 'assembly_version' END,
           a.locator,
           CASE WHEN a.relationship='assembly_pubmed' THEN 'https://www.ncbi.nlm.nih.gov/datasets/genome/'||a.accession||'/'
                WHEN a.relationship='bioproject_pubmed' THEN 'https://www.ncbi.nlm.nih.gov/bioproject/'||a.locator||'/'
                WHEN a.relationship='pubmed_indexed_accession' AND p.pmid<>'' THEN 'https://pubmed.ncbi.nlm.nih.gov/'||p.pmid||'/'
                WHEN a.locator LIKE 'https://%' THEN substr(a.locator,1,instr(a.locator||' ',' ')-1)
                WHEN p.doi<>'' THEN 'https://doi.org/'||p.doi
                WHEN p.pmcid<>'' THEN 'https://pmc.ncbi.nlm.nih.gov/articles/'||p.pmcid||'/'
                WHEN p.pmid<>'' THEN 'https://pubmed.ncbi.nlm.nih.gov/'||p.pmid||'/' END,
           NULL,NULL,NULL
    FROM assembly_papers a JOIN papers p USING(paper_id)
    UNION ALL
    SELECT a.accession,s.paper_id,'species_title','lead','taxon',a.species,
           'https://pubmed.ncbi.nlm.nih.gov/'||p.pmid||'/',NULL,NULL,NULL
    FROM species_titles s JOIN assemblies a USING(taxid) JOIN papers p USING(paper_id);
CREATE INDEX assembly_uid_members ON assembly_records(assembly_uid,accession);
CREATE INDEX project_members ON projects(project_uid,assembly_uid);
CREATE INDEX assembly_papers_type ON assembly_papers(relationship,accession);
CREATE INDEX assembly_papers_paper ON assembly_papers(paper_id);
CREATE INDEX assemblies_taxid ON assemblies(taxid);
CREATE VIEW coverage AS
    SELECT a.accession, CASE
      WHEN EXISTS (SELECT 1 FROM assembly_papers p WHERE p.accession=a.accession AND p.relationship='producer_journal') THEN 'journal'
      WHEN EXISTS (SELECT 1 FROM assembly_papers p WHERE p.accession=a.accession AND p.relationship='producer_preprint') THEN 'preprint_only'
      WHEN EXISTS (SELECT 1 FROM assembly_papers p JOIN papers USING(paper_id) WHERE p.accession=a.accession AND retracted=0) THEN 'assembly_or_project_lead'
      WHEN EXISTS (SELECT 1 FROM species_titles s JOIN papers USING(paper_id) WHERE s.taxid=a.taxid AND retracted=0) THEN 'species_title_only'
      ELSE 'no_candidate' END AS status FROM assemblies a;
"""


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as reader:
        yield from csv.DictReader(reader, delimiter="\t")


def screen_excerpts(db):
    # Published methods can include author-specific filesystem paths. Keep their source locators.
    flagged = [
        (rowid,) for rowid, passage in db.execute("SELECT rowid,excerpt FROM paper_observations WHERE excerpt IS NOT NULL")
        if any(pattern.search(passage) for pattern in SENSITIVE.values())
    ]
    db.executemany("UPDATE paper_observations SET excerpt=NULL WHERE rowid=?", flagged)


def build(snapshot, verified, output, day, *, cohort="txid33208[Organism:exp]", enrich=None):
    with tempfile.TemporaryDirectory() as tmp:
        plain = Path(tmp) / "animal_publications.sqlite"
        db = sqlite3.connect(plain)
        db.execute("PRAGMA foreign_keys=on")
        db.executescript(SCHEMA)
        db.executemany(
            "INSERT INTO metadata VALUES (?,?)",
            [("snapshot_date", day), ("cohort_query", cohort), ("schema_version", "2")],
        )
        inventory = set()
        for r in rows(snapshot / "assemblies.tsv"):
            inventory.add(r["accession"])
            db.execute(
                "INSERT INTO assemblies VALUES (?,?,?,?,?,?,?,?,?,?,?)",
                [
                    r[k]
                    for k in (
                        "accession",
                        "species",
                        "taxid",
                        "assembly_name",
                        "genbank",
                        "refseq",
                        "pair_similarity",
                        "biosample",
                        "wgs",
                        "record_date",
                        "latest_uid",
                    )
                ],
            )
        for r in rows(snapshot / "assembly_records.tsv"):
            db.execute("INSERT INTO assembly_records VALUES (?,?)", (r["accession"], r["uid"]))
            db.executemany(
                "INSERT OR IGNORE INTO projects VALUES (?,?,?)",
                [
                    (r["uid"], pid, acc)
                    for uid_field, acc_field in (
                        ("project_uids", "projects"),
                        ("refseq_project_uids", "refseq_projects"),
                    )
                    for pid, acc in zip(r[uid_field].split(","), r[acc_field].split(","))
                    if pid
                ],
            )
        retired = {r["pmid"] for r in rows(snapshot / "retracted_pmids.tsv")}
        aliases = {}

        def paper(doi, pmid, pmc, title, pubdate):
            doi = doi.strip().lower()
            key = doi or aliases.get(pmid) or aliases.get(pmc) or pmc or "PMID:" + pmid
            if pmid:
                aliases.setdefault(pmid, key)
            if pmc:
                aliases.setdefault(pmc, key)
            db.execute(
                """INSERT INTO papers VALUES (?,?,?,?,?,?,?) ON CONFLICT(paper_id) DO UPDATE SET
                       title=COALESCE(NULLIF(papers.title,''),excluded.title),
                       pmid=COALESCE(NULLIF(papers.pmid,''),excluded.pmid),
                       pmcid=COALESCE(NULLIF(papers.pmcid,''),excluded.pmcid),
                       retracted=MAX(papers.retracted,excluded.retracted)""",
                (key, doi, pmid, pmc, title, pubdate, int(pmid in retired)),
            )
            return key

        for path in [snapshot / "linked_papers.tsv", snapshot / "species_papers.tsv"]:
            for r in rows(path):
                paper(r["doi"], r["pmid"], r["pmcid"], r["title"], r["pubdate"])
        article_keys = {}
        for r in rows(verified / "article_metadata.tsv.gz"):
            article_keys[r["paper_id"]] = paper(r["doi"], r["pmid"], r["pmcid"], r["title"], r["publication_date"])
        db.executemany(
            "INSERT OR IGNORE INTO species_titles VALUES (?,?)",
            ((r["taxid"], aliases[r["pmid"]]) for r in rows(snapshot / "species_titles.tsv")),
        )
        db.executemany(
            "INSERT OR IGNORE INTO entrez_links VALUES (?,?,?)",
            ((r["source"], r["source_uid"], aliases[r["pmid"]]) for r in rows(snapshot / "entrez_links.tsv")),
        )
        db.execute("""INSERT OR IGNORE INTO assembly_papers
                   SELECT a.accession,e.paper_id,'assembly_pubmed','Assembly UID '||a.assembly_uid,''
                   FROM assembly_records a JOIN entrez_links e ON e.source='assembly' AND e.source_uid=a.assembly_uid""")
        db.execute("""INSERT OR IGNORE INTO assembly_papers
                   SELECT a.accession,e.paper_id,'bioproject_pubmed',p.bioproject,''
                   FROM assembly_records a JOIN projects p USING(assembly_uid) JOIN entrez_links e
                   ON e.source='bioproject' AND e.source_uid=p.project_uid""")
        db.executemany(
            "INSERT OR IGNORE INTO assembly_papers VALUES (?,?,?,?,?)",
            (
                (r["accession"], article_keys[r["paper_id"]], "exact_mention", "JATS record", "")
                for r in rows(verified / "article_mentions.tsv.gz")
            ),
        )

        db.executemany(
            "INSERT INTO paper_observations VALUES (?,?,?,?,?,?,?,?)",
            (
                (
                    r["accession"],
                    article_keys[r["paper_id"]],
                    r["kind"],
                    r["locator"],
                    r["source_url"],
                    r["excerpt"] or None,
                    r["license_url"] or None,
                    r["credit"] or None,
                )
                for r in rows(verified / "article_observations.tsv.gz")
            ),
        )

        def evidence(r, kind, loc):
            acc = r["Assembly Accession"]
            if acc in inventory and r.get("PMID", "") not in retired:
                key = paper(r["DOI"], r.get("PMID", ""), "", r["Publication"], r["PublicationDate"])
                db.execute(
                    "INSERT OR IGNORE INTO assembly_papers VALUES (?,?,?,?,?)",
                    (acc, key, kind, loc, r["PublicationDate"] if kind.startswith("producer_") else ""),
                )

        for path in [SPEC / "publication_approvals.tsv", SPEC / "initiative_journal_approvals.tsv", verified / "producer_evidence.tsv.gz"]:
            for r in rows(path):
                evidence(r, "producer_journal", r["Source"] + " " + r["EvidenceLocator"])
        # Preserve reviewed source records independently of the preferred locator for a journal approval.
        supplement_sources = {"10.1038/" + FILES[name][0]: name for name in ("mammals", "birds", "vertebrates")}
        for filename, source_rows in (
            ("supplement", rows(snapshot / "supplement_evidence.tsv")),
            ("curation", rows(SPEC / "animal_reviewed_evidence.tsv")),
        ):
            for r in source_rows:
                acc, doi, loc = r["Assembly Accession"], r["DOI"].lower(), r["EvidenceLocator"]
                if not db.execute(
                    "SELECT 1 FROM assembly_papers WHERE accession=? AND paper_id=? AND relationship='producer_journal'",
                    (acc, doi),
                ).fetchone():
                    continue
                if filename == "supplement":
                    name = supplement_sources[doi]
                    kind = "supplement_build_match" if name == "birds" else "producer_supplement_row"
                    urls = [supplement_url(name)]
                    if name == "birds":
                        urls.extend(
                            [supplement_url("original"), "https://www.ncbi.nlm.nih.gov/datasets/genome/" + acc + "/"]
                        )
                else:
                    kind = "reviewed_build_identification"
                    urls = [r["Source"]]
                db.executemany(
                    "INSERT INTO paper_observations VALUES (?,?,?,?,?,NULL,NULL,NULL)",
                    [(acc, doi, kind, loc, url) for url in urls],
                )
        for r in preprint_approvals().values():
            evidence(r, "producer_preprint", r["ReviewedSource"])
        for acc, r in vgp.phase1_assemblies().items():
            evidence(
                dict(vgp.PHASE1_PAPER, **{"Assembly Accession": acc}), "consortium_listing", vgp.phase1_evidence(r)
            )
        for r in rows(snapshot / "supplement_leads.tsv"):
            db.execute(
                "INSERT OR IGNORE INTO assembly_papers VALUES (?,?,?,?,?)",
                (r["Assembly Accession"], r["DOI"], "supplement_lead", r["EvidenceLocator"], ""),
            )
        db.executemany(
            "INSERT INTO publisher_catalog VALUES (?,?,?,?)",
            (
                tuple(r[k] for k in ("doi", "title", "xml_url", "availability"))
                for r in rows(snapshot / "publisher_catalog.tsv")
            ),
        )
        availability = {}
        for filename in ("article_search.tsv", "title_search.tsv"):
            for r in rows(snapshot / filename):
                pmc = r["pmcid"]
                availability[pmc] = availability.get(pmc, False) or r["availability"] == "retrieved"
        db.executemany(
            "INSERT INTO article_search VALUES (?,0,?)",
            ((pmc, "retrieved" if available else "unavailable") for pmc, available in sorted(availability.items())),
        )
        db.executemany(
            "UPDATE article_search SET has_body=1 WHERE pmcid=?",
            ((r["pmcid"],) for r in rows(verified / "article_bodies.tsv.gz")),
        )
        if enrich:
            enrich(db)
        screen_excerpts(db)
        db.commit()
        if (
            db.execute("PRAGMA integrity_check").fetchone() != ("ok",)
            or db.execute("PRAGMA foreign_key_check").fetchone()
        ):
            raise ValueError("Invalid publication database")
        print(dict(db.execute("SELECT status,count(*) FROM coverage GROUP BY status")), flush=True)
        db.close()
        output.parent.mkdir(parents=True, exist_ok=True)
        temp = output.with_suffix(".tmp")
        with (
            plain.open("rb") as src,
            temp.open("wb") as dest,
            gzip.GzipFile(filename="", mode="wb", fileobj=dest, mtime=0, compresslevel=9) as zipped,
        ):
            shutil.copyfileobj(src, zipped)
        temp.replace(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("verified", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--date", required=True)
    args = parser.parse_args()
    build(args.snapshot, args.verified, args.output, args.date)
