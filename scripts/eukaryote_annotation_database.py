"""Attach policy evidence, scoped publication links and dated decisions to the public index."""

import gzip
import hashlib
import json
import re
import shutil
from collections import defaultdict
from xml.etree import ElementTree as ET

import pandas as pd
from animal_publication_database import rows
from animal_publication_snapshot import Archive, chunks, table
from verify_animal_publications import FIELDS

from genbargo import embargo, initiatives, publications
from genbargo.annotations import notice_digest

SCHEMA = """
CREATE TABLE policy_sources(source_id TEXT PRIMARY KEY, url TEXT NOT NULL, check_status TEXT NOT NULL);
CREATE TABLE assembly_sources(accession TEXT REFERENCES assemblies,scope TEXT NOT NULL,
    source_id TEXT REFERENCES policy_sources, PRIMARY KEY(accession,scope,source_id));
CREATE TABLE policy_observations(source_id TEXT REFERENCES policy_sources,
    field TEXT, cue TEXT, text_digest TEXT, PRIMARY KEY(source_id,field,cue,text_digest));
CREATE TABLE routine_annotations(accession TEXT PRIMARY KEY REFERENCES assemblies, evaluated_on TEXT NOT NULL,
    status TEXT NOT NULL,basis TEXT NOT NULL,policy TEXT NOT NULL,source TEXT NOT NULL,lift_date TEXT NOT NULL,
    doi TEXT NOT NULL,pmid TEXT NOT NULL,locator TEXT NOT NULL,publication_status TEXT NOT NULL,
    policy_sources_checked INTEGER NOT NULL,policy_sources_unavailable INTEGER NOT NULL,notice_sources INTEGER NOT NULL);
CREATE TABLE species_assembly_declarations(
    accession TEXT REFERENCES assemblies, child_id TEXT REFERENCES policy_sources, source_id TEXT REFERENCES policy_sources,
    taxid TEXT NOT NULL, PRIMARY KEY(accession,child_id,source_id));
CREATE TABLE initiative_context(accession TEXT PRIMARY KEY REFERENCES assemblies, initiative_policies TEXT NOT NULL,
    initiative_blocked INTEGER NOT NULL, removal_present INTEGER NOT NULL);
CREATE TABLE initiative_followup_evidence(
    accession TEXT NOT NULL REFERENCES assemblies, policy TEXT NOT NULL, event TEXT NOT NULL,
    evidence_date TEXT NOT NULL, published_accession TEXT, doi TEXT, source TEXT NOT NULL, locator TEXT NOT NULL,
    PRIMARY KEY(accession,policy,event,evidence_date,source));
CREATE TABLE resolved_sample_notices(accession TEXT PRIMARY KEY REFERENCES assemblies, resolved_comment_digest TEXT NOT NULL);
CREATE VIEW weighted_publication_evidence AS
    SELECT e.*, CASE WHEN role='producer' THEN 'producer_evidence'
        WHEN scope='assembly_version' THEN 'exact_version_lead'
        WHEN scope='assembly_record' THEN 'assembly_record_lead'
        WHEN scope='taxon' THEN 'taxon_lead'
        ELSE 'project_or_sample_lead' END AS evidence_weight
    FROM publication_evidence e;
CREATE VIEW policy_evidence AS
    SELECT a.accession,a.scope,s.source_id,s.url,s.check_status,o.field,o.cue,o.text_digest
    FROM assembly_sources a JOIN policy_sources s USING(source_id) LEFT JOIN policy_observations o USING(source_id);
"""


def source_url(key):
    db, identifier = key.split(":", 1)
    base = "https://www.ncbi.nlm.nih.gov/"
    if db == "datasets":
        return base + "datasets/genome/" + identifier + "/"
    return base + db + "/" + identifier + "/"


OCEAN_URL = (
    "https://minderoo-oceanomics.s3.us-west-2.amazonaws.com/OceanOmics_centre_data_use_and_sharing_policy/"
    "OceanOmicsCentre_Data_Use_Sharing_Policy_v1.0.0.pdf"
)
AEGIS_URL = "https://www.sanger.ac.uk/wp-content/uploads/AEGIS-Open-Data-Release-Policy.pdf"
ANOPHELES_URL = "https://www.sanger.ac.uk/collaboration/anopheles-reference-genomes-project/"
# The umbrella's own Description states the terms for all of the project's data and assemblies.
ANOPHELES_UMBRELLA = "bioproject:PRJEB51690"
OPEN_REUSE = "open_reuse_on_deposition"
OPEN_REUSE_NOTICE = (
    "These data (including raw data and assemblies) are released for reuse for any purpose upon deposition "
    "in ENA, and we encourage reuse."
)
OPEN_DECLARATIONS = {
    "dtol_open_deposition": ("Darwin Tree of Life", embargo.DTOL_URL, "2020-03-20"),
    "aegis_open_deposition": ("AEGIS", AEGIS_URL, "2024-11-12"),
    # ENA made the umbrella public on March 16, 2022.
    OPEN_REUSE: ("Anopheles Reference Genomes", ANOPHELES_URL, "2022-03-16"),
}
# Outside the Anopheles umbrella the same sentence is the depositor's own statement for that record.
DEPOSITOR_OPEN = "Depositor open-reuse declaration"
# A notice naming one of these terms identifies the policy to evaluate for the assembly.
DECLARED_INITIATIVES = {
    "bat1k_controlled_use": initiatives.CONTROLLED,
    "erga_pilot_policy": initiatives.ERGA_PILOT,
    "sanger_policy_reference": initiatives.SANGER,
}
SANGER_PAGE = r"https?://www\.sanger\.ac\.uk/about/(?:who-we-are/)?research-policies/open-access-science/?"


def policy_cue(notice):
    text = notice["notice_text"]
    specific = initiatives.notice_policy(text) if not notice.get("truncated") else None
    if specific:
        return {
            initiatives.BAT: "bat_named_paper",
            initiatives.REMOVAL: "bat_until_removed",
            initiatives.CONTROLLED: "bat1k_controlled_use",
        }[specific]
    if not notice.get("truncated") and text == OPEN_REUSE_NOTICE:
        return OPEN_REUSE
    if not notice.get("truncated") and re.fullmatch(
        r"Please see the ERGA Pilot Project Data Sharing and Management Policy"
        r"(?: \(https://doi\.org/10\.5281/ZENODO\.8091290\))? prior to publication using this data\.",
        text,
        re.I,
    ):
        return "erga_pilot_policy"
    # This sentence follows the open-reuse declaration and adds a pointer, with no condition of its own.
    if not notice.get("truncated") and re.fullmatch(
        r"More information on Sanger(?:['’]s)? data release policy can be found here (?:"
        + SANGER_PAGE
        + r"|https)\.?",  # One record ends at the scheme.
        text.replace("https: //", "https://"),
    ):
        return "sanger_release_information"
    if (
        not notice.get("truncated")
        and text
        == "The data under this project are made available subject to "
        "the Canadian BioGenome Project Open Data Release Policy."
    ):
        return "cbp_policy_reference"
    if (
        not notice.get("truncated")
        and re.fullmatch(
            r".{0,250}Please check the GBB Data Use Policy on https://www\.itv\.org/wp-content/uploads/2024/11/"
            r"Data-Use-Policy-GBB-v3\.2_oct24-1\.pdf for questions about the use of the data generated for this species\.",
            text,
        )
        and not re.search(r"embargo|permi|priorit|restrict|right to", text.split("Please check")[0], re.I)
    ):
        return "gbb_policy_reference"
    if (
        "ocean genomes data use and sharing polic" in text.casefold()
        or "oceanomicscentre_data_use_sharing_policy" in text.casefold()
    ):
        return "ocean_genomes_policy"
    if not notice.get("truncated") and re.fullmatch(
        r"Use of this data is limited under a 1-year embargo starting from the date of release on GenBank"
        r" \(https?://vertebrategenomesproject\.org/data-use-policies/?\)\.?",
        text,
        re.I,
    ):
        return "one_year_from_genbank"
    if not notice.get("truncated") and re.fullmatch(
        r"Released from embargo April 29, 2021(?: in Rhie et al\.? Nature\.?(?: 2021 7856:737-746)?"
        r"(?: and (?:Yang et al Nature 2021 594:227-233|Dussex et al Cell Genomics 2021 https://doi\.org/10\.1016/j\.xgen\.2021\.100002))?)?\s*\.?",
        text,
        re.I,
    ):
        return "rhie_2021_explicit_release"
    # This BioSample template expressly concerns raw reads. Any further policy wording
    # in the fragment is separately reviewable.
    raw_template = re.match(
        r"The raw data of this submission are currently under a G10K-VGP publication embargo until removed from this description, following the G10K data use policy at the following URL: https?://genome10k\.soe\.ucsc\.edu/about/data_use_policy/?",
        text,
        re.I,
    )
    if (
        raw_template
        and not notice.get("truncated")
        and not re.search(
            r"embargo|polic|right|restrict|permi|appl(?:y|ies)|also cover", text[raw_template.end() :], re.I
        )
    ):
        return "vgp_raw_data_notice"
    compact = re.sub(r"\s+", "", text).casefold()
    prefix = "thedataunderthisprojectaremadeavailablesubjecttothe"
    if not notice.get("truncated") and compact.startswith(prefix):
        tail = compact[len(prefix) :].rstrip(".")
        if re.fullmatch(
            r"(?:darwin)?treeoflifeopendatareleasepolicy\(https?://www\.darwintreeoflife\.org/project-resources/?\)",
            tail,
        ):
            return "dtol_open_deposition"
        if tail == "aegisopendatareleasepolicy":
            return "aegis_open_deposition"
        if re.fullmatch(
            r"wellcomesangerinstitute(?:datasharingpolicy|datausepolicies)\((?:see)?" + SANGER_PAGE + r"\)", tail
        ):
            return "sanger_policy_reference"
        if re.fullmatch(r"genome10kdatausepolicies\(https?://genome10k\.soe\.ucsc\.edu/data-use-policies/?\)", tail):
            return "vgp_policy_reference"
    if re.search(
        r"released? from (?:an? |the )?embargo|embargo (?:was |has been |is )?lifted|no (?:publication |use )?restrictions?",
        text,
        re.I,
    ):
        return "release_language"
    if re.search(
        r"embargo|moratorium|first (?:publication|presentation)|publication (?:rights?|priority|restrictions?)|permission (?:to|from)|prior (?:approval|consent)|do not (?:publish|use)",
        text,
        re.I,
    ):
        return "priority_or_permission_language"
    return "policy_language"


def reviewed_description(key, item, directory):
    # The public jaguar project has a geography paragraph and one GBB policy pointer.
    # The scan kept a fragment. Resolve it only against the reviewed, complete archive field.
    if key != "bioproject:PRJNA1180971" or directory is None or item.get("uid") != "1180971":
        return None
    path = directory / "1180971.xml.gz"
    if not path.exists():
        return None
    with gzip.open(path) as stream:
        project = ET.parse(stream).find("Project")
    if project is None or project.find("ProjectID/ArchiveID") is None:
        return None
    if project.find("ProjectID/ArchiveID").get("accession") != "PRJNA1180971":
        return None
    description = project.findtext("ProjectDescr/Description") or ""
    if (
        hashlib.sha256(description.encode()).hexdigest()
        == "24b07a0a426af14d8709ce032ee7530c49908da4a24c87a231ac74e0d6aa8fb4"
    ):
        from assembly_policy_metadata import observations

        return {n["notice_text"] for n in observations([("Description", description)])}
    return None


def add_policy(db, scan, project_records=None):
    db.executemany(
        "INSERT INTO policy_sources VALUES (?,?,?)",
        ((key, source_url(key), item["status"]) for key, item in sorted(scan["sources"].items())),
    )
    db.executemany("INSERT INTO assembly_sources VALUES (?,?,?)", scan["edges"])
    db.executemany(
        """INSERT INTO initiative_followup_evidence
           SELECT accession,?,?,?,?,?,?,? FROM assemblies WHERE accession=?""",
        (
            (
                r["policy"],
                r["event"],
                r["date"],
                r["published_accession"] or None,
                r["doi"] or None,
                r["source"],
                r["locator"],
                r["accession"],
            )
            for r in initiatives.producer_followup()
        ),
    )
    templates = {
        (r["bioproject"], r["text_sha256"]): r["policy"]
        for r in initiatives.read_rows(embargo.data_path("assembly_specifications/initiative_notice_templates.tsv"))
    }
    for key, item in sorted(scan["sources"].items()):
        matches = set()
        reviewed = reviewed_description(key, item, project_records) or set()
        for notice in item.get("notices", []):
            field = notice["field"]
            if not re.fullmatch(r"[\w ()/.:_-]{1,100}", field) or "@" in field:
                field = "public record attribute"
            digest = hashlib.sha256(notice["notice_text"].encode()).hexdigest()
            scoped = templates.get((key.removeprefix("bioproject:"), digest)) if not notice.get("truncated") else None
            if field == "Description" and notice["notice_text"] in reviewed:
                scoped = "GBB"
            cue = "initiative_declaration/" + scoped if scoped else policy_cue(notice)
            matches.add((key, field, cue, digest))
        db.executemany("INSERT INTO policy_observations VALUES (?,?,?,?)", sorted(matches))


def add_species_declarations(db, work, scan):
    """Verify an immediate species project's explicit inclusion of generated assemblies."""
    candidates = {
        k
        for (k,) in db.execute(
            "SELECT DISTINCT source_id FROM policy_evidence WHERE scope='umbrella_project' AND field='Description' "
            "AND cue IN ('dtol_open_deposition','aegis_open_deposition')"
        )
    }
    subjects = {}
    for key in candidates:
        item = scan["sources"][key]
        uid = item.get("uid", "")
        if not uid.isdecimal():
            continue
        with gzip.open(work / "project_records" / (uid + ".xml.gz")) as stream:
            project = ET.parse(stream).find("Project")
        archived = project.find("ProjectID/ArchiveID")
        organism = project.find("ProjectType/ProjectTypeTopAdmin/Organism")
        if organism is None or archived is None or archived.get("accession") != key.split(":")[1]:
            continue
        name = organism.findtext("OrganismName", "").strip()
        description = " ".join((project.findtext("ProjectDescr/Description") or "").split())
        if name and re.search(
            r"\bThis project collects (?:the )?sequencing data and assemblies generated for "
            + re.escape(name)
            + r"(?=[.,; ]|$)",
            description,
            re.I,
        ):
            subjects[key] = organism.get("taxID")
    links = set()
    for acc, taxid, child in db.execute(
        "SELECT a.accession,a.taxid,s.source_id FROM assemblies a JOIN assembly_sources s USING(accession) "
        "WHERE s.scope='linked_project'"
    ):
        for identifier in scan["sources"][child].get("parent_projects", []):
            key = "bioproject:" + identifier
            if taxid and subjects.get(key) == taxid:
                links.add((acc, child, key, taxid))
    db.executemany("INSERT INTO species_assembly_declarations VALUES (?,?,?,?)", sorted(links))


def carry_animal_evidence(db, archive, work):
    # Restrict the earlier public evidence to exact versions present in this cohort.
    local = work / "previous_animal.sqlite"
    with gzip.open(archive, "rb") as src, local.open("wb") as dest:
        shutil.copyfileobj(src, dest)
    db.execute("ATTACH DATABASE ? AS old", (local.resolve().as_uri() + "?mode=ro",))
    db.execute("""INSERT OR IGNORE INTO papers
        SELECT DISTINCT p.* FROM old.papers p JOIN old.assembly_papers ap USING(paper_id)
        JOIN main.assemblies a ON a.accession=ap.accession
        WHERE ap.relationship IN ('producer_journal','producer_preprint','supplement_lead','exact_mention','consortium_listing')""")
    db.execute("""INSERT OR IGNORE INTO assembly_papers
        SELECT ap.* FROM old.assembly_papers ap JOIN main.assemblies a USING(accession)
        JOIN main.papers p USING(paper_id) WHERE p.retracted=0
        AND ap.relationship IN ('producer_journal','producer_preprint','supplement_lead','exact_mention','consortium_listing')""")
    db.execute("""INSERT OR IGNORE INTO paper_observations
        SELECT DISTINCT o.* FROM old.paper_observations o JOIN main.assemblies a USING(accession)
        JOIN papers p USING(paper_id) WHERE p.retracted=0 AND NOT EXISTS
        (SELECT 1 FROM main.paper_observations n WHERE n.accession=o.accession AND n.paper_id=o.paper_id
         AND n.evidence_type=o.evidence_type AND n.locator=o.locator AND n.source_url=o.source_url)""")
    db.execute("CREATE INDEX papers_by_pmid ON papers(pmid)")
    retired = {r["pmid"] for r in rows(work / "snapshot/retracted_pmids.tsv")}
    db.executemany("UPDATE papers SET retracted=1 WHERE pmid=?", ((p,) for p in retired))
    db.execute(
        "DELETE FROM assembly_papers WHERE relationship IN ('producer_journal','producer_preprint') AND paper_id IN (SELECT paper_id FROM papers WHERE retracted=1)"
    )


def add_indexed(db, work):
    links = list(rows(work / "snapshot/pubmed_indexed.tsv"))
    direct = list(rows(work / "snapshot/datasets_project_links.tsv"))
    known = {r[0]: r[1] for r in db.execute("SELECT pmid,paper_id FROM papers WHERE pmid<>'' ORDER BY paper_id DESC")}
    retired = {r["pmid"] for r in rows(work / "snapshot/retracted_pmids.tsv")}
    missing = {r["pmid"] for r in links + direct} - known.keys()
    for pid, p in sorted(Archive(work / "http").summaries(missing, "pubmed").items()):
        ids = {r["idtype"]: r["value"] for r in p.get("articleids", [])}
        doi = ids.get("doi", "").lower()
        key = doi or ids.get("pmc") or "PMID:" + pid
        db.execute(
            "INSERT OR IGNORE INTO papers VALUES (?,?,?,?,?,?,?)",
            (key, doi, pid, ids.get("pmc", ""), p["title"], p["pubdate"], int(pid in retired)),
        )
        known[pid] = key
    db.executemany(
        "INSERT OR IGNORE INTO assembly_papers VALUES (?,?,?,?,?)",
        (
            (
                r["accession"],
                known[r["pmid"]],
                "pubmed_indexed_accession",
                "PubMed Secondary Source ID, " + r["databank"],
                "",
            )
            for r in links
        ),
    )
    db.executemany(
        "INSERT OR IGNORE INTO assembly_papers VALUES (?,?,?,?,?)",
        ((r["accession"], known[r["pmid"]], "bioproject_pubmed", r["project"], "") for r in direct),
    )


def write_approvals(verified, output, spec):
    base = {}
    for name in ("publication_approvals.tsv", "initiative_journal_approvals.tsv", "animal_journal_approvals.tsv"):
        for row in rows(spec / name):
            acc, day = row["Assembly Accession"], row["PublicationDate"]
            base[acc] = min(base.get(acc, day), day)
    result = []
    for row in rows(verified / "animal_journal_approvals.tsv"):
        if row["PublicationDate"] < base.get(row["Assembly Accession"], "9999"):
            result.append([row[k] for k in FIELDS])
    table(output, FIELDS, result)
    return publications.read_journal_approvals(
        [
            spec / "publication_approvals.tsv",
            spec / "initiative_journal_approvals.tsv",
            spec / "animal_journal_approvals.tsv",
            output,
        ]
    )


def decision_rows(db, work, datasets, day, approvals):
    projects = defaultdict(set)
    for acc, key in db.execute(
        "SELECT accession,source_id FROM assembly_sources WHERE scope IN ('linked_project','umbrella_project')"
    ):
        projects[acc].add(key.split(":", 1)[1])
    raw = []
    covered = set()
    with datasets.open() as src:
        for line in src:
            r = json.loads(line)
            acc = r["accession"]
            a = r["assembly_info"]
            sample = (a.get("biosample") or {}).get("description") or {}
            annot = r.get("annotation_info") or {}
            raw.append(
                (
                    acc,
                    a["release_date"],
                    a.get("submitter", ""),
                    sample.get("comment", ""),
                    annot.get("name"),
                    annot.get("release_date"),
                )
            )
            covered.add(acc)
    missing = defaultdict(set)
    for acc, uid in db.execute("SELECT accession,assembly_uid FROM assembly_records"):
        if acc not in covered:
            missing[uid].add(acc)
    # Reuse the exact summary batches used for the pinned archive inventory.
    ids = sorted({r[0] for r in db.execute("SELECT DISTINCT assembly_uid FROM assembly_records")})
    api = Archive(work / "http")
    for group in chunks(ids, 120):
        if not missing.keys() & set(group):
            continue
        result = api.request("esummary", {"db": "assembly", "id": ",".join(group)})["result"]
        for uid in group:
            for acc in sorted(missing.get(uid, ())):
                record = result[uid]
                field = "asmreleasedate_genbank" if acc.startswith("GCA") else "asmreleasedate_refseq"
                release = (record.get(field) or "").split(" ")[0].replace("/", "-")
                raw.append((acc, release, record.get("submitterorganization", ""), "", None, None))
    df = pd.DataFrame(
        raw,
        columns=[
            "Assembly Accession",
            "Assembly Release Date",
            "Assembly Submitter",
            "Assembly BioSample Description Comment",
            "Annotation Name",
            "Annotation Release Date",
        ],
    )
    df["Assembly BioProject Lineage Accession"] = df["Assembly Accession"].map(
        lambda acc: ",".join(sorted(projects[acc]))
    )
    embargo.set_now(day)
    try:
        df = embargo._annotate_project_terms(df, conservative=True)
        df = publications.merge_publications(
            df, manual_path=embargo.DEFAULT_MANUAL_PUBS, today=day, approvals=approvals
        )
    finally:
        embargo.set_now(None)
    return df.astype(object).where(df.notna(), "").to_dict("records")


def annotate(db, work, datasets, day, approvals):
    stats = {
        acc: (n, bad, notice)
        for acc, n, bad, notice in db.execute("""
        SELECT a.accession, count(DISTINCT CASE WHEN s.check_status='checked' THEN s.source_id END),
        count(DISTINCT CASE WHEN s.check_status<>'checked' THEN s.source_id END),
        count(DISTINCT o.source_id) FROM assembly_sources a JOIN policy_sources s USING(source_id)
        LEFT JOIN policy_observations o USING(source_id) GROUP BY a.accession""")
    }
    flags = defaultdict(set)
    for acc, scope, src, field, cue in db.execute("""SELECT accession,scope,source_id,field,cue
            FROM policy_evidence WHERE cue IS NOT NULL"""):
        flags[acc].add((scope, src, field, cue))
    coverage = dict(db.execute("SELECT accession,status FROM coverage"))
    rhie_doi = "10.1038/s41586-021-03451-0"
    rhie_builds = {
        r[0]
        for r in db.execute(
            """SELECT accession FROM assembly_papers JOIN papers USING (paper_id)
       WHERE doi=? AND retracted=0 AND relationship='producer_journal' AND approval_date<='2021-04-29'""",
            (rhie_doi,),
        )
    }
    scoped_parents = defaultdict(set)
    for acc, source in db.execute("SELECT accession,source_id FROM species_assembly_declarations"):
        scoped_parents[acc].add(source)
    producer_pairs = set(
        db.execute("""
        SELECT a.accession,p.doi FROM assembly_papers a JOIN papers p USING(paper_id)
        WHERE a.relationship IN ('producer_journal','producer_preprint') AND p.retracted=0""")
    )
    checked = {}
    comment_digests = {}
    decisions = decision_rows(db, work, datasets, day, approvals)
    deposit_dates = defaultdict(set)
    for record in decisions:
        if record["Assembly Release Date"]:
            deposit_dates[record["Assembly Accession"]].add(record["Assembly Release Date"])
    genbank_pairs = dict(db.execute("SELECT accession,genbank FROM assemblies"))
    for r in decisions:
        acc = r["Assembly Accession"]
        n, bad, notices = stats[acc]
        status, basis, policy, source, lift, doi, pmid, locator = (
            r[k]
            for k in (
                "Embargo",
                "EmbargoBasis",
                "EmbargoPolicy",
                "EmbargoPolicyLink",
                "EmbargoLiftDate",
                "EmbargoLiftPublicationDOI",
                "EmbargoLiftPublicationPMID",
                "EmbargoReason",
            )
        )
        active = flags[acc]
        declarations = {
            cue
            for relation, key, field, cue in active
            if (
                relation == "linked_project"
                or key in scoped_parents[acc]
                or (key, cue) == (ANOPHELES_UMBRELLA, OPEN_REUSE)
            )
            and field == "Description"
            and cue in OPEN_DECLARATIONS
        }
        open_name, direct_open = "", False
        deposit = r["Assembly Release Date"]
        if (
            len(declarations) == 1
            and deposit
            and basis in {"no_matching_policy", "affiliate_terms", "documented_publication", "open_deposition"}
        ):
            declaration = next(iter(declarations))
            name, url, effective = OPEN_DECLARATIONS[declaration]
            direct = sorted(
                key
                for rel, key, field, cue in active
                if rel == "linked_project" and field == "Description" and cue == declaration
            )
            in_umbrella = any(key == ANOPHELES_UMBRELLA for _, key, _, _ in active)
            if declaration == OPEN_REUSE and not in_umbrella:
                name, url = DEPOSITOR_OPEN, source_url(direct[0])
            if effective <= deposit <= day:
                status, basis, policy, source, lift, doi, pmid = (
                    "Not Embargoed",
                    "open_deposition",
                    name,
                    url,
                    deposit,
                    "",
                    "",
                )
                open_name, direct_open = name, bool(direct)
                if declaration == OPEN_REUSE:
                    locator = (
                        "Direct BioProject Description releases the data and assemblies for reuse for any purpose "
                        "upon deposition."
                        if direct
                        else "Umbrella BioProject PRJEB51690 Description releases the project's data and assemblies "
                        "for reuse for any purpose upon deposition."
                    )
                else:
                    locator = (
                        "Direct BioProject Description applies the named project's open-on-deposition terms."
                        if direct
                        else "Immediate parent BioProject Description explicitly covers assemblies generated "
                        "for this taxon and names the open-release terms. See species_assembly_declarations."
                    )
        rhie_sources = sorted(
            key
            for relation, key, field, cue in active
            if relation == "linked_project" and field == "Description" and cue == "rhie_2021_explicit_release"
        )
        corroborated = bool(rhie_sources and acc in rhie_builds and deposit and deposit <= "2021-04-29" <= day)
        if corroborated:
            status, basis, policy, source, lift, doi, pmid = (
                "Not Embargoed",
                "explicit_release",
                "VGP",
                source_url(rhie_sources[0]),
                "2021-04-29",
                rhie_doi,
                "33911273",
            )
            locator = "Direct BioProject Description gives the release date. Rhie et al., Supplementary Table 10, identifies the exact submitted version."
        project_ids = re.findall(r"PRJ[A-Z]+\d+", r["Assembly BioProject Lineage Accession"])
        policy_matches = initiatives.matches(acc, project_ids)
        curated = initiatives.curated().get(acc, ())
        policy_matches.update(f["policy"] for f in curated)
        # The assembly's own project record governs where it declares open terms and only an ancestor
        # cites the institutional policy.
        policy_matches.update(
            DECLARED_INITIATIVES[cue]
            for relation, _, _, cue in active
            if cue in DECLARED_INITIATIVES
            and not (cue == "sanger_policy_reference" and relation == "umbrella_project" and direct_open)
        )
        open_records = {key for _, key, _, cue in active if cue == OPEN_REUSE}
        facts = [
            f for f in curated if not f.get("doi") or (f.get("published_accession") or acc, f["doi"]) in producer_pairs
        ]
        missing_producer_evidence = len(facts) != len(curated)
        removal = sorted(
            key
            for rel, key, field, cue in active
            if rel == "linked_project" and field == "Description" and cue == "bat_until_removed"
        )
        if removal:
            facts.append(initiatives.removal_fact(day, source_url(removal[0])))
        unresolved = []
        for relation, key, field, cue in active:
            if cue.startswith("initiative_declaration/") and cue.split("/", 1)[1] in policy_matches:
                continue
            if (
                (cue == "bat_named_paper" and initiatives.BAT in policy_matches)
                or (cue == "bat_until_removed" and initiatives.REMOVAL in policy_matches)
                or (cue == "cbp_policy_reference" and initiatives.CBP in policy_matches)
                or (cue == "gbb_policy_reference" and "GBB" in policy_matches)
            ):
                continue
            if corroborated and (
                cue in {"rhie_2021_explicit_release", "vgp_policy_reference"}
                or (relation == "biosample" and cue == "vgp_raw_data_notice")
            ):
                continue
            if cue in OPEN_DECLARATIONS and policy in (
                {OPEN_DECLARATIONS[cue][0], DEPOSITOR_OPEN} if cue == OPEN_REUSE else {OPEN_DECLARATIONS[cue][0]}
            ):
                continue
            if cue in DECLARED_INITIATIVES:
                continue
            if cue == "sanger_release_information" and open_name and key in open_records:
                continue
            if (
                cue == "vgp_policy_reference"
                and policy.startswith("VGP,")
                and basis in {"policy_clock", "documented_publication"}
            ):
                continue
            unresolved.append(key)
        if unresolved or bad:
            if status == "Not Embargoed" or basis in {"no_matching_policy", "affiliate_terms"}:
                status = "Embargo Ambiguous"
                basis = "archive_notice_review" if unresolved else "policy_source_unavailable"
                if unresolved:
                    source = source_url(sorted(unresolved)[0])
                locator = "Check the scoped public sources in policy_evidence before reusing this version."
                lift = doi = pmid = ""
        ocean_sources = sorted(
            key for relation, key, _, cue in active if relation == "linked_project" and cue == "ocean_genomes_policy"
        )
        if (
            ocean_sources
            and day >= "2026-06-12"
            and basis in {"archive_notice_review", "no_matching_policy", "affiliate_terms", "policy_source_unavailable"}
        ):
            status, basis, policy, source = "Embargo Ambiguous", "case_specific_policy", "Ocean Genomes", OCEAN_URL
            lift = doi = pmid = ""
            locator = f"{ocean_sources[0]} declares Ocean Genomes terms. Policy v1.0.0 section 7 permits case-specific embargoes and extensions. Verify the applicable release."
        clock_sources = sorted(
            key
            for relation, key, field, cue in active
            if relation == "linked_project" and field == "Description" and cue == "one_year_from_genbank"
        )
        gb = acc if acc.startswith("GCA_") else genbank_pairs.get(acc)
        if (
            clock_sources
            and len(deposit_dates[gb]) == 1
            and not bad
            and {f[3] for f in active} == {"one_year_from_genbank"}
            and coverage[acc] not in {"journal", "preprint_only"}
        ):
            start = next(iter(deposit_dates[gb]))
            anniversary = str((pd.Timestamp(start) + pd.DateOffset(years=1)).date())
            if start <= day < anniversary:
                status, basis, policy = "Embargoed", "genbank_notice_window", "VGP, direct BioProject declaration"
                source, lift, doi, pmid = source_url(clock_sources[0]), anniversary, "", ""
                locator = (
                    f"Direct BioProject Description specifies one year from GenBank release. {gb} was released "
                    f"{start}. The first anniversary is {anniversary}. Recheck publications and applicable terms at release."
                )
        if policy_matches:
            blocked = bool(unresolved or bad or missing_producer_evidence)
            db.execute(
                "INSERT OR REPLACE INTO initiative_context VALUES (?,?,?,?)",
                (acc, "|".join(sorted(policy_matches)), int(blocked), int(bool(removal))),
            )
            row = dict(r, Embargo=status, EmbargoBasis=basis, EmbargoPolicy=policy, EmbargoLiftDate=lift)
            d = initiatives.decide(row, policy_matches, facts, day, blocked)
            if d:
                status, basis, policy, source, lift, doi, pmid, locator = (
                    d.status,
                    d.basis,
                    d.policy,
                    d.source,
                    d.lift,
                    d.doi,
                    d.pmid,
                    d.reason,
                )
        if (
            basis in {"explicit_release", "genbank_notice_window", "initiative_release"}
            and r["Assembly BioSample Description Comment"]
        ):
            comment_digests[acc] = notice_digest(r["Assembly BioSample Description Comment"])
        values = (acc, day, status, basis, policy, source, lift, doi, pmid, locator, coverage[acc], n, bad, notices)
        if acc in checked and checked[acc] != values:
            values = (
                acc,
                day,
                "Embargo Ambiguous",
                "conflicting_records",
                "Unknown",
                "",
                "",
                "",
                "",
                "Archive records disagree for this exact version.",
                coverage[acc],
                n,
                bad,
                notices,
            )
        checked[acc] = values
    if checked.keys() != coverage.keys():
        raise ValueError("An inventory version is missing a policy decision")
    db.executemany(
        "INSERT INTO routine_annotations VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)", (checked[a] for a in sorted(checked))
    )
    db.executemany(
        "INSERT INTO resolved_sample_notices VALUES (?,?)",
        (
            (acc, h)
            for acc, h in sorted(comment_digests.items())
            if checked[acc][3] in {"explicit_release", "genbank_notice_window", "initiative_release"}
        ),
    )
