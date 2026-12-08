"""Evaluate assembly-specific publication conditions for additional genome initiatives."""

import csv
import re
from collections import defaultdict
from dataclasses import dataclass
from datetime import date
from functools import lru_cache

import pandas as pd

from genbargo import data_path
from genbargo.annotations import notice_digest


@dataclass(frozen=True)
class Rule:
    url: str
    review: str
    releases: tuple = ()
    clock: str = ""
    months: int = 0
    access_only: bool = False


BAT = "Bat manuscript notice"
REMOVAL = "Bat1K archive notice"
CONTROLLED = "Bat1K controlled-use notice"
EARLY = "Bat1K early access"
ERGA_PILOT = "ERGA Pilot Project"
SANGER = "Wellcome Sanger Institute Data Sharing Policy"
CCGP = "California Conservation Genomics Project"
CBP = "Canadian BioGenome Project"
GAP = "Genomics for Australian Plants"
OMG = "Oz Mammals Genomics"
AUSARG = "Australian Amphibians and Reptiles Genomics"
FISH = "Australian Fish Genomics"
AVIAN = "Australian Avian Genomics"
TSI = "Threatened Species Initiative"
HPRC = "Human Pangenome Reference Consortium"
DUCK = "CSHL Lemnaceae Genome Project"
KAKAPO = "Kākāpō125+"
IWGSC = "IWGSC RefSeq v1.0"
BAT_URL = "https://bat1k.com/access-policy/"
NAMED_NOTICE = (
    "Use of this data is limited under embargo until the publication of the manuscript "
    '"Reference genomes and fossils rewrite bat family- level phylogeny and global biogeography" (Morales et al.).'
)
REMOVAL_NOTICE = (
    "The raw data and assembly are currently under a Bat1K publication embargo until removed from "
    "this description, following the Bat1K data use policy at the following URL: https://bat1k.ucd.ie/about/"
)
CONTROLLED_NOTICE = (
    "In accordance with Bat1K policies, these data are subject to controlled use prior to publication of "
    "the associated study (https://bat1k.com/access-policy/)."
)
BIOPLATFORMS_REVIEW = (
    "Bioplatforms Australia opens data 12 months after portal deposit and asks outside users to let the "
    "producers publish first, with no end date. Check for the producers' paper on this build."
)
RULES = {
    "GBB": Rule(
        "https://www.itv.org/projeto-genomica-da-biodiversidade-brasileira/wp-content/uploads/2025/11/"
        "Data-Use-Policy-for-the-GBB-Consortium-.pdf",
        "Check the GBB member article, public release or consortium end. The October 2024 plan implies December 2030.",
        ("member_article",),
        "confirmed_planned_end",
        36,
    ),
    "Squalomix": Rule(
        "https://squalomix.github.io/data-use-policy/",
        "Check the producer's exact assembly listing, first presentation and any public release.",
        ("first_presentation",),
    ),
    EARLY: Rule(
        BAT_URL,
        "Match the early-access agreement and its flagship or dated data freeze to this build.",
        ("flagship",),
        "data_freeze",
        18,
    ),
    BAT: Rule(
        "https://www.ncbi.nlm.nih.gov/bioproject/1481626",
        "Match the named manuscript and the exact haplotype in the producer supplement.",
        ("named_paper",),
    ),
    REMOVAL: Rule(
        "https://www.ncbi.nlm.nih.gov/bioproject/628559",
        "Verify removal from the governing project record or an explicit superseding producer release.",
        ("verified_removal",),
    ),
    CONTROLLED: Rule(
        BAT_URL,
        "The archive notice restricts use until the associated Bat1K study is published. Identify that study.",
        ("associated_study",),
    ),
    ERGA_PILOT: Rule(
        "https://doi.org/10.5281/zenodo.8091290",
        "The pilot policy reserves genome-scale analyses until the genome team's paper is accepted, "
        "and for at most two years after data generation. Check for that paper.",
        ("producer_publication",),
        "archive_release",
        24,
    ),
    SANGER: Rule(
        "https://www.sanger.ac.uk/wp-content/uploads/WSI-Data-Sharing-Policy.pdf",
        "The institutional policy covers release timing and credit. It sets no embargo period and grants no "
        "clearance. Check the producing project's own terms or its first publication of this build.",
        ("producer_publication",),
    ),
    "i5k": Rule(
        "https://i5k.nal.usda.gov/data-downloads",
        "Check the originating producer and whether this exact dataset is published or still permission-only.",
        ("producer_publication",),
    ),
    DUCK: Rule(
        "https://www.lemna.org/content/data-release-policy",
        "Check the dataset CITATION file, its producer and the comprehensive peer-reviewed analysis.",
        ("comprehensive_journal",),
    ),
    IWGSC: Rule(
        "https://www.wheatgenome.org/about/annual-reports/2018-annual-report",
        "Match the accession version to the consortium's unrestricted release.",
    ),
    "Kentucky vertebrate assemblies": Rule(
        "https://www.ncbi.nlm.nih.gov/bioproject/1168523",
        "Match the notice and the paper expressly publishing this build.",
        ("express_assembly_publication",),
    ),
    "Water buffalo genome projects": Rule(
        "https://www.ncbi.nlm.nih.gov/bioproject/525182",
        "Match the exact build to the reserved first global analysis.",
        ("first_global_analysis",),
    ),
    "Maize genome projects": Rule(
        "https://www.ncbi.nlm.nih.gov/bioproject/360920",
        "Match the reserved line, build and first global analysis.",
        ("first_global_analysis",),
    ),
    CCGP: Rule(
        "https://www.ccgproject.org/data-data-release-policies",
        "Verify this version is a completed public CCGP reference.",
        ("completed_reference",),
        access_only=True,
    ),
    CBP: Rule(
        "https://earthbiogenome.ca/about.mhtml",
        "The general policy gives no fixed post-deposit hold. Check sample terms and public release of this build.",
        access_only=True,
    ),
    GAP: Rule(
        "https://doi.org/10.5281/zenodo.16879785",
        BIOPLATFORMS_REVIEW + " The portal_deposit clock concerns portal access.",
        ("producer_publication",),
        "portal_deposit",
        12,
    ),
    OMG: Rule("https://ozmammalsgenomics.com/protocols/data-policy/", BIOPLATFORMS_REVIEW, ("producer_publication",)),
    AUSARG: Rule("https://doi.org/10.5281/zenodo.16879848", BIOPLATFORMS_REVIEW, ("producer_publication",)),
    FISH: Rule("https://doi.org/10.5281/zenodo.23175129", BIOPLATFORMS_REVIEW, ("producer_publication",)),
    AVIAN: Rule("https://doi.org/10.5281/zenodo.23175183", BIOPLATFORMS_REVIEW, ("producer_publication",)),
    TSI: Rule("https://doi.org/10.5281/zenodo.23175093", BIOPLATFORMS_REVIEW, ("producer_publication",)),
    HPRC: Rule(
        "https://humanpangenome.org/publication_protocol/",
        "Verify the release-specific freeze or publication. Earlier genome-wide use calls for consortium coordination.",
        ("published_release",),
        "data_freeze",
        12,
    ),
    "B10K": Rule(
        "https://b10k.com/uploads/files/20250930/0ba42e5ae228970ffc6d30e223ff37d8.pdf",
        "The access guide distinguishes published and application-only data. Match the exact public build.",
        ("producer_publication",),
        access_only=True,
    ),
    KAKAPO: Rule(
        "https://www.doc.govt.nz/our-work/kakapo-recovery/what-we-do/research-for-the-future/kakapo125-gene-sequencing/",
        "Population data have separate access terms. Apply the reference producer's policy to the VGP assembly.",
        access_only=True,
    ),
}

EXTRA_PROJECTS = {
    "PRJNA730822": HPRC,
    "PRJNA163993": "i5k",
    "PRJNA163973": "i5k",
    "PRJNA712988": GAP,
    "PRJNA1075707": OMG,
    "PRJNA1075730": AUSARG,
    "PRJNA1098053": FISH,
    "PRJNA1098052": AVIAN,
    "PRJNA545868": "B10K",
    "PRJNA489244": "B10K",
}
# First day by which the cited policy version is known to apply. Month-only policy dates
# use the following month's first day for retrospective evaluations.
POLICY_CONFIRMED_BY = {
    "GBB": "2024-11-01",
    HPRC: "2022-12-01",
    "Squalomix": "2026-05-13",
    GAP: "2019-01-07",
    OMG: "2018-05-01",
    AUSARG: "2020-04-28",
    FISH: "2026-09-18",
    AVIAN: "2026-09-17",
    TSI: "2026-09-17",
    ERGA_PILOT: "2021-12-27",
    SANGER: "2025-02-01",
}
# A reviewed producer journal article for the exact build satisfies these first-publication terms.
PRODUCER_PAPER = {"i5k", "B10K", ERGA_PILOT, SANGER, GAP, OMG, AUSARG, FISH, AVIAN, TSI}
OPEN, REVIEW, HELD = "Not Embargoed", "Embargo Ambiguous", "Embargoed"


def read_rows(path):
    with open(path, encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


@lru_cache(maxsize=1)
def source_index():
    result = defaultdict(set)
    for row in read_rows(data_path("assembly_specifications/policy_survey_sources.tsv")):
        result[row["identifier"]].add(row["policy"])
    for project, policy in EXTRA_PROJECTS.items():
        result[project].add(policy)
    return result


def read_evidence(path):
    result = defaultdict(list)
    with open(path, encoding="utf8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not {"accession", "policy", "event", "date", "source", "locator"} <= set(reader.fieldnames or ()):
            raise ValueError(f"{path}: missing initiative evidence columns")
        rows = list(reader)
    for n, row in enumerate(rows, 2):
        rule = RULES.get(row.get("policy"))
        event = row.get("event")
        if not rule or not re.fullmatch(r"GC[AF]_\d{9}\.\d+", row.get("accession", "")):
            raise ValueError(f"{path} line {n}: expected an exact accession version and listed policy")
        allowed = {"public_release", *rule.releases}
        if row["policy"] == KAKAPO:
            allowed = {"vgp_reference"}
        if row["policy"] == DUCK:
            allowed.add("partner_deposit")
        if rule.clock:
            allowed.add(rule.clock)
        if not rule.access_only and row["policy"] != HPRC:
            allowed.add("active_reservation")
        if (
            event not in allowed
            or not row.get("locator", "").strip()
            or not re.fullmatch(r"https?://[^\s/]+(?:/\S*)?", row.get("source", ""))
        ):
            raise ValueError(f"{path} line {n}: invalid policy event, public source or locator")
        if date.fromisoformat(row["date"]).isoformat() != row["date"]:
            raise ValueError(f"{path} line {n}: expected YYYY-MM-DD")
        result[row["accession"]].append({key: row[key] for key in ("policy", "event", "date", "source", "locator")})
    return result


PAPER_EVENTS = {BAT: "named_paper", "GBB": "member_article", "Squalomix": "first_presentation"}


@lru_cache(maxsize=1)
def producer_followup():
    rows = read_rows(data_path("assembly_specifications/producer_policy_followup.tsv"))
    for r in rows:
        event = r["event"]
        acc = r["accession"]
        matched = r["published_accession"]
        if (
            r["policy"] not in PAPER_EVENTS
            or not re.fullmatch(r"GC[AF]_\d{9}\.\d+", acc)
            or date.fromisoformat(r["date"]).isoformat() != r["date"]
            or not r["source"].startswith("https://")
            or not r["locator"].strip()
        ):
            raise ValueError(f"Invalid producer policy evidence for {acc}")
        if event == "review_lead":
            if matched or r["doi"]:
                raise ValueError(f"Review lead for {acc} cannot establish a producer approval")
        elif (
            event not in {"producer_preprint", "published_sequence_match"}
            or not re.fullmatch(r"GC[AF]_\d{9}\.\d+", matched)
            or not r["doi"].startswith("10.")
            or not r["title"].strip()
            or (event == "producer_preprint") != (acc == matched)
        ):
            raise ValueError(f"Invalid producer publication match for {acc}")
    return rows


def followup_preprints():
    for r in producer_followup():
        if r["event"] == "producer_preprint":
            yield {
                "Assembly Accession": r["accession"],
                "PublicationDate": r["date"],
                "DOI": r["doi"],
                "PMID": r["pmid"],
                "Publication": r["title"],
                "Source": r["source"],
                "EvidenceLocator": r["locator"],
            }


@lru_cache(maxsize=1)
def curated():
    facts = read_evidence(data_path("assembly_specifications/initiative_evidence.tsv"))
    for r in read_rows(data_path("assembly_specifications/initiative_journal_approvals.tsv")):
        facts[r["Assembly Accession"]].append(
            dict(
                policy=r["Policy"],
                event=PAPER_EVENTS[r["Policy"]],
                date=r["PublicationDate"],
                source=r["Source"],
                locator=r["EvidenceLocator"],
                doi=r["DOI"],
                pmid=r["PMID"],
                title=r["Publication"],
                sample_digest=r["BioSampleCommentSHA256"],
            )
        )
    for row in producer_followup():
        event = row["event"]
        if event in {"producer_preprint", "published_sequence_match"}:
            event = PAPER_EVENTS[row["policy"]]
        facts[row["accession"]].append(dict(row, event=event))
    for paper in hprc_preprints():
        facts[paper["Assembly Accession"]].append(
            dict(
                policy=HPRC,
                event="published_release",
                date=paper["PublicationDate"],
                source=paper["Source"],
                locator=paper["EvidenceLocator"],
                doi=paper["DOI"],
                pmid=paper["PMID"],
                title=paper["Publication"],
            )
        )
    return facts


def hprc_preprints():
    manifest = (
        "https://github.com/human-pangenomics/hprc_intermediate_assembly/blob/"
        "2a7e3a5b1ca10454762699176b1a0a1027ccbf21/data_tables/assemblies_release2_v1.0.index.csv"
    )
    for r in read_rows(data_path("assembly_specifications/hprc_release2.tsv")):
        yield {
            "Assembly Accession": r["accession"],
            "PublicationDate": "2026-07-22",
            "DOI": "10.64898/2026.07.21.739710",
            "PMID": "42539208",
            "Source": manifest,
            "Publication": "HPRC2: A human pangenome reference with near-complete coverage of common genetic variation",
            "EvidenceLocator": f"HPRC2 version 1.0 manifest row {r['manifest_row']}. Producer, GenBank version and haplotype match.",
        }


def matches(accession, projects):
    index = source_index()
    return set(index.get(accession, ())).union(*(index.get(p, ()) for p in projects))


def normalize(text):
    return " ".join(str(text).split())


def notice_policy(text):
    return {NAMED_NOTICE: BAT, REMOVAL_NOTICE: REMOVAL, CONTROLLED_NOTICE: CONTROLLED}.get(normalize(text))


@dataclass(frozen=True)
class Decision:
    status: str
    basis: str
    policy: str
    source: str
    reason: str
    lift: str = ""
    doi: str = ""
    pmid: str = ""
    title: str = ""


def evaluate(policy, facts, deposit, day):
    """Decide one applicable policy. All dates are ISO calendar days."""
    rule = RULES[policy]
    review = Decision(REVIEW, "initiative_review", policy, rule.url, rule.review)
    if day < POLICY_CONFIRMED_BY.get(policy, ""):
        return Decision(
            REVIEW,
            "initiative_review",
            policy,
            rule.url,
            "Verify the policy version in effect on this historical evaluation date.",
        )
    facts = [f for f in facts if f["policy"] == policy and f["date"] <= day]
    leads = [f for f in facts if f["event"] == "review_lead"]
    if leads:
        lead = max(leads, key=lambda f: f["date"])
        review = Decision(REVIEW, "initiative_review", policy, lead["source"], lead["locator"])
    releases = [f for f in facts if f["event"] in (*rule.releases, "public_release")]
    reservations = [f for f in facts if f["event"] == "active_reservation"]
    clocks = [f for f in facts if f["event"] == rule.clock]
    deadline = ""
    if len({f["date"] for f in clocks}) > 1:
        if not releases:
            return review
        clocks = []
    if clocks:
        f = clocks[0]
        stamp = pd.Timestamp(f["date"]) + pd.DateOffset(months=rule.months, days=int(policy == HPRC))
        deadline = stamp.date().isoformat()
        if deadline <= day and policy != GAP:
            releases.append(
                dict(
                    f,
                    date=deadline,
                    event="policy_clock",
                    locator=f"{f['locator']} {rule.months} calendar months from {f['date']}."
                    + (" The protocol requires more than one year." if policy == HPRC else ""),
                )
            )
    if releases:
        latest_hold = max((f["date"] for f in reservations), default="")
        if latest_hold and latest_hold >= max(f["date"] for f in releases):
            return review  # A later or simultaneous reservation conflicts with the claimed release.
        f = min((f for f in releases if f["date"] > latest_hold), key=lambda x: (x["date"], x["source"]))
        return Decision(
            OPEN,
            "initiative_release",
            policy,
            f["source"],
            f["locator"],
            max(deposit, f["date"]),
            f.get("doi", ""),
            f.get("pmid", ""),
            f.get("title", ""),
        )
    if reservations:
        f = max(reservations, key=lambda x: x["date"])
        if f["date"] == day:
            return Decision(HELD, "initiative_reservation", policy, f["source"], f["locator"], deadline)
        return Decision(
            REVIEW,
            "initiative_review",
            policy,
            f["source"],
            f"Reservation last confirmed {f['date']}. Check for a subsequent release. {f['locator']}",
        )
    if clocks:
        reason = f"{rule.review} {rule.clock} {clocks[0]['date']}, calendar threshold {deadline}."
        return Decision(REVIEW, "initiative_review", policy, clocks[0]["source"], reason)
    return review


def decide(row, policies, facts, day, archive_block=False):
    """Combine overlapping conditions with the existing assembly decision."""
    status, basis = row["Embargo"], row["EmbargoBasis"]
    if status == "Not assessed" or basis in {"unavailable_release_date", "invalid_dates", "conflicting_records"}:
        return None
    deposit = str(row.get("Assembly Release Date", ""))[:10]
    if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", deposit) or deposit > day:
        return None
    sample = row.get("Assembly BioSample Description Comment", "")
    sample_policy = notice_policy(sample)
    reviewed_comments = {f["sample_digest"] for f in facts if f.get("sample_digest")}
    if not sample_policy and sample and reviewed_comments and notice_digest(sample) in reviewed_comments:
        sample_policy = BAT
    policies = set(policies) | {f["policy"] for f in facts if f["date"] <= day}
    if sample_policy:
        policies.add(sample_policy)
    choices = []
    for policy in sorted(policies):
        selected = list(facts)
        if policy in {*PRODUCER_PAPER, HPRC} and row.get("JournalPublicationDOI") and row.get("JournalPublicationDate"):
            selected.append(
                dict(
                    policy=policy,
                    event="published_release" if policy == HPRC else "producer_publication",
                    date=str(row["JournalPublicationDate"]),
                    source="https://doi.org/" + row["JournalPublicationDOI"],
                    doi=row["JournalPublicationDOI"],
                    locator="Reviewed producer journal article for this exact assembly.",
                )
            )
        if policy == ERGA_PILOT and not any(f["policy"] == policy and f["event"] == "archive_release" for f in facts):
            # Data generation precedes the public release of a version, so this is the latest possible end.
            selected.append(
                dict(
                    policy=policy,
                    event="archive_release",
                    date=deposit,
                    source=RULES[policy].url,
                    locator="The policy caps the reservation at two years after data generation. "
                    "Public release of this version is the latest possible start.",
                )
            )
        if sample_policy == BAT and any(
            f["policy"] == BAT and f["event"] == "named_paper" and day < f["date"] for f in facts
        ):
            selected.append(
                dict(
                    policy=BAT,
                    event="active_reservation",
                    date=day,
                    source=RULES[BAT].url,
                    locator="The sample reserves this exact build until the named paper, which had yet to appear.",
                )
            )
        if policy == KAKAPO and basis != "no_matching_policy":
            continue
        if policy == DUCK and any(
            f["policy"] == DUCK and f["event"] == "partner_deposit" and f["date"] <= day for f in facts
        ):
            if basis != "no_matching_policy":
                continue
            d = Decision(
                REVIEW,
                "initiative_review",
                DUCK,
                RULES[DUCK].url,
                "Partner deposit. Verify the originating producer's terms.",
            )
        else:
            d = evaluate(policy, selected, deposit, day)
        if (
            RULES[policy].access_only
            and status == OPEN
            and not archive_block
            and (
                d.status == REVIEW or row["EmbargoPolicy"] not in {"Unknown", "Documented producer first presentation"}
            )
        ):
            continue  # A portal or acknowledgement requirement adds no independent publication hold.
        choices.append(d)
    if not choices or status == HELD:
        return None
    holds = [d for d in choices if d.status == HELD]
    if holds:
        return holds[0]
    # Only the two reviewed literal conditions can be settled by their own facts.
    if basis == "record_notice" and (not sample_policy or row["EmbargoPolicy"] != "Unknown"):
        return None
    if archive_block or basis in {"archive_notice_review", "policy_source_unavailable", "case_specific_policy"}:
        if status == OPEN or basis in {"no_matching_policy", "affiliate_terms", "archive_notice_review"}:
            d = choices[0]
            return Decision(
                REVIEW,
                "initiative_review",
                d.policy,
                d.source,
                (d.reason if d.status == REVIEW else RULES[d.policy].review)
                + " Also check the unresolved archive sources for this version.",
            )
        return None
    pending = [d for d in choices if d.status == REVIEW]
    if pending:
        if status == REVIEW and basis not in {"no_matching_policy", "affiliate_terms", "record_notice"}:
            return None
        return pending[0]
    if status == REVIEW and basis not in {"record_notice", "no_matching_policy", "affiliate_terms"}:
        return None
    chosen = max(choices, key=lambda d: d.lift)
    if (
        sample
        and not sample_policy
        and (
            reviewed_comments
            or re.search(
                r"embargo|first (?:publication|presentation)|prior (?:approval|consent)|permission|publication restriction"
                r"|restricted use|do not publish|subject to (?:approval|an agreement)",
                str(sample),
                re.I,
            )
        )
    ):
        return Decision(
            REVIEW,
            "record_notice",
            chosen.policy,
            chosen.source,
            "Check the additional use condition in this BioSample before applying the initiative release.",
        )
    if (
        status == OPEN
        and row["EmbargoPolicy"] != "Documented producer first presentation"
        and str(row.get("EmbargoLiftDate", "")) > chosen.lift
    ):
        return None
    return chosen


def apply_frame(frame, today, archive, additional=None):
    day = today.date().isoformat()
    bundled = curated()
    frame["InitiativePolicies"] = ""
    frame["InitiativePolicyLinks"] = ""
    columns = [
        "Assembly Accession",
        "Embargo",
        "EmbargoBasis",
        "EmbargoPolicy",
        "EmbargoLiftDate",
        "Assembly Release Date",
        "Assembly BioSample Description Comment",
        "Assembly BioProject Lineage Accession",
        "Assembly BioProject Accession",
        "Assembly BioProject Lineage Parent Accessions",
        "JournalPublicationDate",
        "JournalPublicationDOI",
    ]
    for i, r in frame[frame.columns.intersection(columns)].to_dict("index").items():
        acc = r["Assembly Accession"]
        projects = re.findall(
            r"PRJ[A-Z]+\d+",
            " ".join(
                str(r.get(c, ""))
                for c in (
                    "Assembly BioProject Lineage Accession",
                    "Assembly BioProject Accession",
                    "Assembly BioProject Lineage Parent Accessions",
                )
            ),
        )
        policies = matches(acc, projects)
        facts = list(bundled.get(acc, ())) + (additional or {}).get(acc, [])
        obs = archive.get(acc, {})
        blocked = False
        if obs and obs["evaluated_on"] <= day:
            policies.update(filter(None, obs.get("initiative_policies", "").split("|")))
            blocked = obs.get("initiative_blocked") == "1" or obs["basis"] in {
                "archive_notice_review",
                "policy_source_unavailable",
                "case_specific_policy",
                "conflicting_records",
            }
            if obs.get("removal_present") == "1" and obs["evaluated_on"] == day:
                facts.append(removal_fact(day, obs["source"]))
        policies.update(f["policy"] for f in facts if f["date"] <= day)
        direct = notice_policy(r.get("Assembly BioSample Description Comment", ""))
        if direct:
            policies.add(direct)
        if not policies and not facts:
            continue
        if r["Embargo"] != "Not assessed":
            frame.at[i, "InitiativePolicies"] = " | ".join(sorted(policies))
            frame.at[i, "InitiativePolicyLinks"] = " | ".join(dict.fromkeys(RULES[p].url for p in sorted(policies)))
        d = decide(r, policies, facts, day, blocked)
        if d:
            for col, value in (
                ("Embargo", d.status),
                ("EmbargoBasis", d.basis),
                ("EmbargoPolicy", d.policy),
                ("EmbargoPolicyLink", d.source),
                ("EmbargoReason", d.reason),
                ("EmbargoLiftDate", d.lift),
                ("EmbargoLiftPublicationDOI", d.doi),
                ("EmbargoLiftPublicationPMID", d.pmid),
                ("EmbargoLiftPublication", d.title),
                ("EmbargoDaysUntil", (pd.Timestamp(d.lift) - today.normalize()).days if d.lift else pd.NA),
            ):
                frame.at[i, col] = value
    return frame


def removal_fact(day, source):
    return dict(
        policy=REMOVAL,
        event="active_reservation",
        date=day,
        source=source,
        locator="The checked BioProject still contains the assembly-specific until-removal condition.",
    )
