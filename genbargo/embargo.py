#!/usr/bin/env python

"""
Embargo annotation for genome assemblies.

This is the core of genbargo. It takes one or more NCBI-Datasets-style TSVs of
genome assemblies and annotates each with its embargo status, based on the
data-use policy of the submitting project. See ``embargo_policies/README.md`` for
the full text and provenance of every policy encoded here.

The public entry point is ``main`` (exposed on the command line as
``filter_assemblies.py`` and as ``genbargo filter``). ``annotate_embargo_status``
is the reusable library function.

"""

import argparse
import os
import re
import shutil
from contextvars import ContextVar
from datetime import date

import pandas as pd

from genbargo import annotations, data_path, initiatives, scope, vgp
from genbargo import publications as _publications
from genbargo import report as _report

# --------------------------------------------------------------------------- #
# Date injection (so the embargo-date logic is testable with a pinned "today")
# --------------------------------------------------------------------------- #
_NOW = ContextVar("genbargo_date", default=None)


def now():
    """Return the reference "today". Pinned via ``set_now`` in tests."""
    return _NOW.get() if _NOW.get() is not None else pd.Timestamp.today()


def set_now(timestamp):
    """Pin (or, with ``None``, unpin) the reference date used by the annotator."""
    _NOW.set(None if timestamp is None else pd.Timestamp(timestamp))


# --------------------------------------------------------------------------- #
# Data-file resolution (assembly_specifications/ lives at the repo root)
# --------------------------------------------------------------------------- #
_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))


DEFAULT_SANGER_TSV = data_path("assembly_specifications/Sanger_25_genomes.tsv")
DEFAULT_MANUAL_PUBS = data_path("assembly_specifications/publications_manual.tsv")
DEFAULT_CACHE_PUBS = os.path.join(
    _REPO_ROOT, "assembly_specifications", "publications_cache.tsv"
)
DEFAULT_DASHBOARD_DIR = os.path.join(_REPO_ROOT, "dashboard")

VGP_URL = "https://vertebrategenomesproject.org/data-use-policies"
DTOL_URL = "https://www.darwintreeoflife.org/wp-content/uploads/2024/10/DToL-Open-Data-Release-Policy.docx_.pdf"
SANGER25_URL = "https://www.sanger.ac.uk/collaboration/25-genomes-for-25-years/"
CUTOVER = pd.Timestamp("2024-05-01")
PROJECT_COLUMNS = ("Assembly BioProject Lineage Accession", "Assembly BioProject Accession",
                   "Assembly BioProject Lineage Parent Accessions")
REVIEW = "Embargo Ambiguous"
OPEN = "Not Embargoed"


def _date(value):
    if isinstance(value, str) and not re.fullmatch(r"\d{4}-\d{2}-\d{2}(?:[T ].+)?", value.strip()):
        return pd.NaT
    if not isinstance(value, (str, date)):
        return pd.NaT
    stamp = pd.to_datetime(value, errors="coerce", utc=True)
    return stamp.tz_localize(None).normalize() if pd.notna(stamp) else pd.NaT


def _vgp(row, result, released, today, conservative):
    """Evaluate publication priority for genome-wide first presentation."""
    start = _date(row.get("Genome Project Start Date"))
    first = _date(row.get("Genome First Assembly Release Date"))
    if pd.isna(first) and pd.isna(row.get("Genome First Assembly Release Date")):
        first = released
    supplied_start = pd.notna(row.get("Genome Project Start Date"))
    if (pd.isna(first) or first > released or (pd.notna(start) and start > first)
            or (supplied_start and pd.isna(start))):
        result.update(EmbargoBasis="invalid_dates", EmbargoReason="Check the project start and assembly release dates.")
        return
    old = first < CUTOVER or (pd.notna(start) and start < CUTOVER)
    result["PolicyCohortEvidence"] = (f"Genome project start {start.date()}" if pd.notna(start)
                                      else f"Public assembly release {first.date()}")
    if old:
        result["EmbargoPolicy"] = "VGP, 2018"
        result["EmbargoReason"] = ("The January 2018 external policy reserves first presentation until producer "
                                   "publication or Council release. Its two-year phase target and the 2024 "
                                   "retrospective description differ on automatic expiry.")
        # The historical text does establish priority. After its target the two
        # sources imply different outcomes without accession-specific evidence.
        if today < CUTOVER or today < first + pd.DateOffset(years=2):
            result.update(Embargo="Embargoed", EmbargoBasis="first_publication")
        else:
            result["EmbargoBasis"] = "legacy_release_unverified"
        return
    if pd.isna(start):
        result["PolicyCohortEvidence"] += " (release-date proxy suggests 2024; start unverified)"
        result.update(EmbargoPolicy="VGP, cohort unverified", EmbargoBasis="start_date_missing",
                      EmbargoReason="Deposit is on or after May 1, 2024. A genome started earlier retains the 2018 policy. Check its BioProject.")
        return
    result["EmbargoPolicy"] = "VGP, 2024"
    if pd.isna(row.get("Genome First Assembly Release Date")) and not str(row["Assembly Accession"]).endswith(".1"):
        result.update(EmbargoBasis="initial_deposit_missing", EmbargoReason="Supply the first public assembly release date to evaluate this later build.")
        return
    annotation = _date(row.get("Annotation Release Date"))
    anniversary = first + pd.DateOffset(years=1)
    if pd.notna(annotation) and annotation < first:
        result.update(EmbargoBasis="invalid_dates", EmbargoReason="Annotation predates the supplied first assembly release.")
        return
    if pd.isna(annotation) and (str(row.get("Annotation Name", "")).strip() not in {"", "nan", "<NA>"}
                                or pd.notna(row.get("Annotation Release Date"))):
        result.update(EmbargoBasis="missing_annotation_date", EmbargoReason="An annotation is indicated but its date is unavailable.")
        return
    deadline = anniversary
    reason = "One calendar year from public deposition in the absence of a timely annotation."
    if pd.notna(annotation) and annotation <= today and annotation <= anniversary:
        deadline = annotation + pd.DateOffset(years=1)
        reason = f"One calendar year from the timely public annotation on {annotation.date()}."
    elif conservative and (pd.isna(annotation) or annotation > today):
        deadline = anniversary + pd.DateOffset(years=1)
        reason = "Conservative upper bound allowing an unrecorded annotation at the first anniversary."
    if conservative and anniversary <= today < deadline and (pd.isna(annotation) or annotation > today):
        result.update(EmbargoBasis="annotation_window_unverified", EmbargoReason=reason + f" Latest possible release {deadline.date()}.")
        return
    result.update(Embargo="Embargoed" if today < deadline else OPEN, EmbargoBasis="policy_clock",
                  EmbargoLiftDate=str(deadline.date()), EmbargoDaysUntil=(deadline - today).days,
                  EmbargoReason=reason)


def annotate_embargo_status(df, conservative=False) -> pd.DataFrame:
    """Assess project terms and version-specific initiative evidence as of the reference date."""
    annotated = _annotate_project_terms(df, conservative)
    return initiatives.apply_frame(annotated, now(), annotations.snapshot())


def _annotate_project_terms(df, conservative=False):
    """Establish underlying project terms before combining publication and archive evidence."""
    if not isinstance(df, pd.DataFrame) or "Assembly Accession" not in df:
        raise ValueError("Expected an assembly table with an Assembly Accession column.")
    if not df.index.is_unique:
        raise ValueError("Assembly table must have a unique row index.")
    today = now().normalize()
    phase = vgp.phase1_assemblies() if today >= pd.Timestamp(vgp.PHASE1_PAPER["PublicationDate"]) else {}
    sanger = set(pd.read_csv(DEFAULT_SANGER_TSV, sep="\t")["Assembly Accession"])
    declarations = pd.read_csv(data_path("assembly_specifications/study_policies.tsv"), sep="\t", keep_default_na=False)
    by_accession = declarations.set_index("Assembly Accession").to_dict("index")
    defaults = dict(Embargo=REVIEW, EmbargoPolicy="Unknown", EmbargoPolicyLink="", EmbargoBasis="no_matching_policy",
                    EmbargoReason="No project-specific public-use policy has been established for this build.",
                    PolicyMembershipEvidence="", PolicyCohortEvidence="", EmbargoLiftPublication="",
                    EmbargoLiftPublicationPMID="", EmbargoLiftPublicationDOI="", EmbargoLiftDate="", EmbargoDaysUntil=None,
                    AssemblyPublicationDOI="", AssemblyPublicationDate="", AssemblyPublicationEvidence="", AssemblyPublicationRole="", CitationGuidance="")
    rows = df.to_dict("records")
    memberships = {}
    for row in rows:
        accession = row["Assembly Accession"]
        member = scope.membership(accession, row)
        if accession in memberships and member != memberships[accession]:
            member = scope.UNKNOWN
        memberships[accession] = member
    results = []
    for row in rows:
        result = defaults.copy()
        results.append(result)
        acc = row["Assembly Accession"]
        membership = memberships[acc]
        if membership != scope.IN_SCOPE:
            result.update(Embargo=scope.NOT_ASSESSED, EmbargoBasis=membership, EmbargoReason=scope.REASONS[membership])
            continue
        released = _date(row.get("Assembly Release Date"))
        if pd.isna(released) or released > today:
            result.update(EmbargoBasis="unavailable_release_date", EmbargoReason="No public release date on or before this evaluation date.")
            continue
        info = phase.get(acc, {})
        phase_main = info.get("Haplotype") == "main"
        if info:
            result.update(AssemblyPublicationDOI=vgp.PHASE1_PAPER["DOI"], AssemblyPublicationDate=vgp.PHASE1_PAPER["PublicationDate"],
                          AssemblyPublicationRole=("consortium_primary" if vgp.is_phase1_producer_build(info) else "resource_listing"),
                          AssemblyPublicationEvidence=vgp.phase1_evidence(info))
        projects = set(re.findall(r"\bPRJ[A-Z]{2}\d+\b", " ".join(str(row.get(c, "")) for c in PROJECT_COLUMNS)))
        submitter = str(row.get("Assembly Submitter", "")).strip().casefold()
        main_project = info.get("MainProject") if phase_main else ""
        second_project = info.get("SecondProject") if phase_main else ""
        declaration = by_accession.get(acc, {})
        # The refresh script can also supply the same dated fields for new accessions.
        if row.get("DeclaredPolicy") in {"Sanger 25", "DToL"} and re.fullmatch(r"PRJ[A-Z]{2}\d+", str(row.get("Study", ""))):
            declaration = row
        declared = ""
        if declaration and _date(declaration.get("StudyLastUpdated")) <= today:
            declared = declaration.get("DeclaredPolicy", "")
        study_source = "https://www.ebi.ac.uk/ena/browser/view/" + str(declaration.get("Study", ""))
        if declared == "Sanger 25" or (declared != "DToL" and (acc in sanger or "PRJEB33226" in projects or main_project == "Sanger 25G")):
            result.update(EmbargoPolicy="Sanger 25 Genomes", EmbargoPolicyLink=SANGER25_URL,
                          EmbargoBasis="first_publication", PolicyMembershipEvidence=study_source if declared else "PRJEB33226 or exact project assembly list",
                          EmbargoReason="Sanger reserves first publication. Check for a producer paper on this build.")
            if not declared and ("PRJEB40665" in projects or main_project == "DToL"):
                result.update(EmbargoBasis="overlapping_first_publication",
                              EmbargoReason="Both Sanger 25 and DToL cover this build. Sanger reserves first publication and DToL permits reuse at deposition.")
        elif submitter == "dna zoo":
            result.update(EmbargoPolicy="DNA Zoo", EmbargoPolicyLink="https://www.dnazoo.org/usage",
                          PolicyMembershipEvidence="DNA Zoo submitter", EmbargoBasis="draft_terms_unverified",
                          EmbargoReason="DNA Zoo permits reuse of its contribution. Check the assembly page for the underlying draft producer and its terms.",
                          CitationGuidance="Cite Dudchenko et al. 2017 (10.1126/science.aal3327) and the draft source.")
            draft = row.get("DNA Zoo Draft Status")
            source = str(row.get("DNA Zoo Draft Evidence", ""))
            evidence_date = _date(row.get("DNA Zoo Draft Release Date"))
            if draft == "no external draft":
                evidence_date = released
            if (draft in {"no external draft", "published draft"} and source.startswith(("https://", "http://"))
                    and pd.notna(evidence_date) and evidence_date <= today):
                open_date = max(released, evidence_date)
                result.update(Embargo=OPEN, EmbargoBasis="open_deposition", EmbargoLiftDate=str(open_date.date()),
                              EmbargoDaysUntil=(open_date-today).days,
                              EmbargoReason=f"DNA Zoo permits reuse. Reviewed draft provenance: {draft}. {source}")
        elif (main_project in {"Revive & Restore", "Colossal"} or second_project in {"Revive & Restore", "Colossal"}):
            result.update(EmbargoPolicy="VGP affiliate exception", EmbargoPolicyLink=VGP_URL,
                          PolicyMembershipEvidence=f"Phase I Table 1 row {info['TableRow']}",
                          EmbargoBasis="affiliate_exception", EmbargoReason="VGP lists this sponsor among its exceptions. Verify the sponsor's assembly-specific terms.")
        elif main_project == "ATLASea" or "PRJEB64126" in projects:
            result.update(EmbargoPolicy="ATLASea", EmbargoPolicyLink="https://www.atlasea.fr/atlasea-data-use-policy/",
                          PolicyMembershipEvidence=main_project or "PRJEB64126", EmbargoBasis="affiliate_terms",
                          EmbargoReason="Check the accession-specific notice. The October 2026 ATLASea policy permits a communicated embargo of up to one year."
                          if today >= pd.Timestamp("2026-11-01") else "Verify the ATLASea terms in effect on the evaluation date.")
        elif (declared == "DToL" or "PRJEB40665" in projects or main_project == "DToL"
              or submitter == "darwin tree of life"):
            result.update(Embargo=OPEN, EmbargoPolicy="Darwin Tree of Life", EmbargoPolicyLink=DTOL_URL,
                          PolicyMembershipEvidence=study_source if declared else ("PRJEB40665" if "PRJEB40665" in projects else (main_project or submitter)),
                          EmbargoBasis="open_deposition", EmbargoLiftDate=str(released.date()), EmbargoDaysUntil=(released-today).days,
                          EmbargoReason="DToL permits reuse on public deposition and requests attribution.")
            if today < pd.Timestamp("2024-06-08"):
                result["EmbargoPolicyLink"] = DTOL_URL.replace("2024/10", "2023/10")
            if today < pd.Timestamp("2020-03-20"):
                result.update(Embargo=REVIEW, EmbargoBasis="historical_terms_unverified", EmbargoLiftDate="",
                              EmbargoDaysUntil=None, EmbargoReason="Verify the DToL terms in effect on this historical date.")
        elif "PRJEB43743" in projects:
            result.update(Embargo=OPEN, EmbargoPolicy="Aquatic Symbiosis Genomics", EmbargoBasis="open_deposition",
                          EmbargoPolicyLink="https://www.sanger.ac.uk/collaboration/aquatic-symbiosis-genomics-project/",
                          PolicyMembershipEvidence="PRJEB43743", EmbargoLiftDate=str(released.date()),
                          EmbargoDaysUntil=(released-today).days,
                          EmbargoReason="The ASG project releases its data for reuse upon deposition in ENA.")
        elif (main_project == "VGP" or submitter in {"vertebrate genomes project", "genome 10k", "g10k"}) and main_project in {"", "VGP"}:
            result.update(EmbargoPolicy="VGP, cohort unverified", EmbargoPolicyLink=VGP_URL,
                          PolicyMembershipEvidence=f"Phase I Table 1 row {info['TableRow']}" if main_project else submitter)
            _vgp(row, result, released, today, conservative)
        elif main_project or "PRJNA489243" in projects or "PRJEB43510" in projects:
            result.update(EmbargoBasis="affiliate_terms", PolicyMembershipEvidence=main_project or ", ".join(sorted(projects)),
                          EmbargoReason="Check the producing project's terms. An umbrella BioProject can include affiliates with their own policies.")
        if "embargo" in str(row.get("Assembly BioSample Description Comment", "")).casefold():
            result.update(Embargo=REVIEW, EmbargoBasis="record_notice", EmbargoLiftDate="", EmbargoDaysUntil=None,
                          EmbargoReason=result["EmbargoReason"] + " The BioSample comment mentions an embargo and needs interpretation.")
    annotated = df.copy()
    for col in defaults:
        annotated[col] = pd.Series([result[col] for result in results], index=df.index,
                                   dtype="Int64" if col == "EmbargoDaysUntil" else "object")
    return annotated

def generate_report(output_filepath, df, files_not_in_spreadsheet=None, accession_dict=None):
    """Generate a text report summarising genome embargo information."""
    if files_not_in_spreadsheet is None:
        files_not_in_spreadsheet = set()
    if accession_dict is None:
        accession_dict = {}

    output_directory = os.path.dirname(output_filepath)
    if not os.path.exists(output_directory):
        raise IOError("The output directory {} does not exist.".format(output_directory))

    df = df.drop_duplicates("Assembly Accession")
    today_string = now().strftime("%Y-%m-%d")

    num_genomes_spreadsheet = len(df)
    num_genomes_directory = len(accession_dict)
    num_genomes_not_in_spreadsheet = len(files_not_in_spreadsheet)
    num_genomes_not_in_directory = (
        len([x for x in df["Assembly Accession"] if x not in accession_dict])
        if accession_dict else 0
    )
    num_genomes_embargoed = len(df[df["Embargo"] == "Embargoed"])
    num_genomes_embargoed_vertebrate = len(df[(df["Embargo"] == "Embargoed") & (df["Lineage"].str.contains(";7742;"))])
    num_genomes_not_embargoed = len(df[df["Embargo"] == "Not Embargoed"])
    num_genomes_not_embargoed_vertebrate = len(df[(df["Embargo"] == "Not Embargoed") & (df["Lineage"].str.contains(";7742;"))])
    num_genomes_not_embargoed_unknown = len(df[(df["Embargo"] == "Not Embargoed") & (df["EmbargoPolicy"] == "Unknown")])
    num_genomes_not_embargoed_DToL = len(df[(df["Embargo"] == "Not Embargoed") & (df["EmbargoPolicy"].str.contains("Darwin Tree of Life"))])
    num_genomes_not_embargoed_embargoed = len(df[(df["Embargo"] == "Not Embargoed") & (df["EmbargoPolicy"].str.contains("VGP"))])

    vdf = df[df["Lineage"].str.contains(";7742;")]
    counts = vdf.groupby(["Embargo", "EmbargoPolicy"]).size().reset_index(name='counts')
    counts["PercentOfVertebrates"] = 100 * counts["counts"] / len(vdf)
    vdf_embargoPolicy_counts_percent = counts

    vdf2 = df[df["Lineage"].str.contains(";7742;")]
    counts2 = vdf2.groupby(["Embargo", "Assembly Submitter"]).size().reset_index(name='counts')
    counts2 = counts2.sort_values(by=["Embargo", "counts"], ascending=[True, False])
    counts2 = counts2[counts2["counts"] > 4]
    counts2["PercentOfVertebrates"] = 100 * counts2["counts"] / len(vdf2)
    vdf_embargoPolicy_submitter_counts_percent = counts2

    counts_all = df.groupby(["Embargo", "Assembly Submitter"]).size().reset_index(name='counts')
    counts_all = counts_all.sort_values(by=["Embargo", "counts"], ascending=[True, False])
    counts_all = counts_all[counts_all["counts"] > 4]
    counts_all["PercentOfAllGenomes"] = 100 * counts_all["counts"] / len(df)

    num_vertebrates = len(df[df["Lineage"].str.contains(";7742;")])

    policy_counts_embargoed = df[df["Embargo"] == "Embargoed"]["EmbargoPolicy"].value_counts()
    policy_counts_not_embargoed = df[df["Embargo"] == "Not Embargoed"]["EmbargoPolicy"].value_counts()
    submitter_counts_embargoed = df[df["Embargo"] == "Embargoed"]["Assembly Submitter"].value_counts()
    submitter_counts_not_embargoed = df[df["Embargo"] == "Not Embargoed"]["Assembly Submitter"].value_counts()

    t = "# Genome Embargo Report\n"
    t += "\n"
    t += "Program     : genbargo (filter_assemblies.py)\n"
    t += "Language    : python\n"
    t += "Report Date : {}\n".format(today_string)
    t += "Contact     : dts@lehigh.edu\n"
    t += "Github      : {}\n".format(_report.REPO_URL)
    t += "\n"
    t += "Description:\n"
    t += "  This report contains information about the embargo status of genomes.\n"
    t += "\n"
    t += "Summary:\n"
    t += "  - Number of genomes in the spreadsheet: {}\n".format(num_genomes_spreadsheet)
    if accession_dict:
        t += "  - Number of genomes in the directory: {}\n".format(num_genomes_directory)
        t += "  - Number of genomes in the directory but not in the spreadsheet: {}\n".format(num_genomes_not_in_spreadsheet)
        t += "  - Number of genomes in the spreadsheet but not in the directory: {}\n".format(num_genomes_not_in_directory)
    t += "  - Number of genomes that are embargoed: {}\n".format(num_genomes_embargoed)
    t += "    - # embargoed vertebrate (7742) genomes: {}\n".format(num_genomes_embargoed_vertebrate)
    t += "  - Number of genomes that are not embargoed: {}\n".format(num_genomes_not_embargoed)
    t += "    - # non-embargoed vertebrate (7742) genomes: {}\n".format(num_genomes_not_embargoed_vertebrate)
    t += "    - Number of genomes that are not embargoed, but have an unknown embargo policy: {}\n".format(num_genomes_not_embargoed_unknown)
    t += "    - Number with documented reuse under DToL: {}\n".format(num_genomes_not_embargoed_DToL)
    t += "    - Number with documented reuse under a VGP policy: {}\n".format(num_genomes_not_embargoed_embargoed)
    t += "\n"
    t += "Assembly statistics on all genomes:\n"
    t += "\n"
    t += counts_all.to_string(index=False)
    t += "\n\n"
    t += "  - Total number of vertebrates in the dataset: {}\n".format(num_vertebrates)
    t += "\n"
    t += vdf_embargoPolicy_counts_percent.to_string(index=False)
    t += "\n\n"
    t += vdf_embargoPolicy_submitter_counts_percent.to_string(index=False)
    t += "\n\n"

    t += "Assemblies requiring review: {}\n".format((df["Embargo"] == REVIEW).sum())
    t += df.groupby(["Embargo", "EmbargoBasis"]).size().to_string()
    t += "\n\n"
    t += "The number of policies of the embargoed genomes:\n"
    for policy in policy_counts_embargoed.index:
        t += "  - {}: {}\n".format(policy, policy_counts_embargoed[policy])
    t += "\n"
    t += "The number of policies of the non-embargoed genomes:\n"
    for policy in policy_counts_not_embargoed.index:
        t += "  - {}: {}\n".format(policy, policy_counts_not_embargoed[policy])
    t += "\n"
    t += "The number of genomes each submitter has in the spreadsheet for the embargoed genomes:\n"
    for submitter in submitter_counts_embargoed.index:
        t += "  - {}: {}\n".format(submitter, submitter_counts_embargoed[submitter])
    t += "\n"
    t += "The number of genomes each submitter has in the spreadsheet for the non-embargoed genomes:\n"
    for submitter in submitter_counts_not_embargoed.index:
        t += "  - {}: {}\n".format(submitter, submitter_counts_not_embargoed[submitter])

    with open(output_filepath, "w") as f:
        f.write(t)


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="Filter assemblies based on their embargo status.")
    parser.add_argument("--as-of", type=date.fromisoformat, help="Evaluate policy and name outputs using this ISO date.")
    parser.add_argument("-t", "--tsvs", nargs="+",
                        help="List of tsvs that contain the annotated and unannotated genomes.")
    parser.add_argument("-c", "--conservative", action="store_true", default=False,
                        help="Conservative mode for VGP genomes. Allows for the possibility that the annotation was released after the spreadsheet date.")
    parser.add_argument("-p", "--prefix", default="spreadsheet_genomes",
                        help="Prefix for the output files.")
    parser.add_argument("-r", "--rbh_directory", default=None,
                        help="Directory of the rbh files.")
    parser.add_argument("-d", "--output_directory", default=os.getcwd(),
                        help="Directory to put the output files in.")
    parser.add_argument("-n", "--no_transfer", action="store_true", default=False,
                        help="Do not transfer the rbh files.")
    # Publication linking (fills the former step-5 TODO).
    parser.add_argument("--initiative-evidence", help="Reviewed exact-version policy events TSV")
    parser.add_argument("--citation-claims", help="Chrombase assembly_claims.tsv with exact-build literature leads")
    parser.add_argument("--publications-manual", default=DEFAULT_MANUAL_PUBS,
                        help="Curated TSV of assembly->publication mappings (manual overrides).")
    parser.add_argument("--publications-cache", default=DEFAULT_CACHE_PUBS,
                        help="Cache TSV of automatic assembly->publication lookups.")
    parser.add_argument("--query-publications", action="store_true", default=False,
                        help="Query NCBI Entrez for publications of embargoed assemblies (updates the cache).")
    parser.add_argument("--email", default=None,
                        help="Email address for NCBI Entrez (required with --query-publications).")
    parser.add_argument("--api-key", default=None,
                        help="NCBI Entrez API key (optional, raises the rate limit).")
    # Dashboard.
    parser.add_argument("--dashboard-dir", default=DEFAULT_DASHBOARD_DIR,
                        help="Directory to write the Markdown dashboard into.")
    parser.add_argument("--no-dashboard", action="store_true", default=False,
                        help="Do not write the Markdown dashboard.")
    args = parser.parse_args()

    for tsv in args.tsvs:
        if not os.path.exists(tsv):
            raise IOError("The file {} does not exist.".format(tsv))
    if args.rbh_directory is not None:
        if not os.path.exists(args.rbh_directory):
            raise IOError("The directory {} does not exist.".format(args.rbh_directory))
    return args


def main(args=None):
    if args is None:
        args = parse_args()
    day = getattr(args, "as_of", None)
    token = _NOW.set(pd.Timestamp(day) if day is not None else now())
    try:
        return _filter(args)
    finally:
        _NOW.reset(token)


def _protect_conflicting_rows(df):
    duplicate = df["Assembly Accession"].duplicated(keep=False)
    if duplicate.any():
        signatures = df.loc[duplicate].groupby("Assembly Accession")[["Embargo", "EmbargoPolicy", "EmbargoLiftDate"]].nunique()
        conflicts = df["Assembly Accession"].isin(signatures.index[signatures.gt(1).any(axis=1)])
        df.loc[conflicts, ["Embargo", "EmbargoBasis", "EmbargoReason"]] = [
            REVIEW, "conflicting_records", "Input rows disagree on the policy, outcome or lift date for this exact build."]
        df.loc[conflicts, ["EmbargoLiftDate", "EmbargoLiftPublication", "EmbargoLiftPublicationPMID", "EmbargoLiftPublicationDOI"]] = ""
        df.loc[conflicts, "EmbargoDaysUntil"] = pd.NA


def _filter(args):
    list_of_ncbi_tsvs = args.tsvs
    directory_of_rbh_files = args.rbh_directory

    accession_dict = {}
    if args.rbh_directory is not None:
        rbhlist = [x for x in os.listdir(directory_of_rbh_files) if x.endswith(".rbh")]
        accession_dict = {x.split("_")[1].split("-")[2]:
                          {"filepath": os.path.join(directory_of_rbh_files, x),
                           "filename": x,
                           "ALGname": x.split("_")[0],
                           "binomial": x.split("_")[1].split("-")[0],
                           "ncbitaxid": x.split("_")[1].split("-")[1],
                           "accession": x.split("_")[1].split("-")[2]}
                          for x in rbhlist}

    list_of_dfs = [pd.read_csv(x, sep="\t", low_memory=False, dtype={"Assembly Query Taxon": str, "Organism Taxonomic ID": str}) for x in list_of_ncbi_tsvs]
    df = pd.concat(list_of_dfs)
    df = df.reset_index(drop=True)
    for col in ["Assembly BioSample Description Comment", "Lineage", "Assembly Submitter"]:
        df[col] = df[col].fillna("").astype(str) if col in df else ""

    files_missing_in_tsv = set()
    if args.rbh_directory is not None:
        accession_list = [x.replace("_", "") for x in df["Assembly Accession"].tolist()]
        for key in accession_dict:
            thisacc = accession_dict[key]["accession"].strip("_")
            if thisacc.strip("_") not in accession_list:
                files_missing_in_tsv.add(key)

        if len(files_missing_in_tsv) > 0:
            print("There are {} files that are missing in the TSV.".format(len(files_missing_in_tsv)))
            print("  - They are:")
            for key in files_missing_in_tsv:
                print("    -", key, accession_dict[key]["filename"])

    # (4) Annotate embargo status by submitter/policy.
    df = _annotate_project_terms(df, conservative=args.conservative)

    # (5) Add publication information; an assembly released through publication
    #     is no longer under the VGP embargo.
    df = _publications.merge_publications(
        df,
        manual_path=args.publications_manual,
        cache_path=args.publications_cache,
        email=args.email,
        api_key=args.api_key,
        query_api=args.query_publications,
        today=now(),
    )

    # NCBI exports can repeat a build across rows or across input files.
    # A contradictory row must not leak that build into the cleared TSV or RBH set.
    _protect_conflicting_rows(df)
    df = annotations.apply_snapshot(df, now())
    evidence = initiatives.read_evidence(args.initiative_evidence) if getattr(args, "initiative_evidence", None) else {}
    df = initiatives.apply_frame(df, now(), annotations.snapshot(), evidence)
    _protect_conflicting_rows(df)

    if getattr(args, "citation_claims", None):
        df = _publications.attach_citation_claims(df, args.citation_claims)

    datetoday = now().strftime("%Y%m%d")

    if not os.path.exists(args.output_directory):
        os.makedirs(args.output_directory)
    if args.rbh_directory is not None:
        if not args.no_transfer:
            embargodir    = os.path.join(args.output_directory, "genomes_embargoed_rbh_files_{}".format(datetoday))
            notembargodir = os.path.join(args.output_directory, "genomes_notembargoed_rbh_files_{}".format(datetoday))
            notintsvdir   = os.path.join(args.output_directory, "genomes_not_in_spreadsheet_rbh_files_{}".format(datetoday))
            for dirname in [embargodir, notembargodir, notintsvdir]:
                if not os.path.exists(dirname):
                    os.makedirs(dirname)
            counter = 0
            for key in accession_dict:
                counter += 1
                print("\r    Copying file {} of {} - {:.2f}%".format(
                    counter, len(accession_dict), 100 * counter / len(accession_dict)), end="")
                correct_accession = key
                if (key[0:3] == "GCA") or (key[0:3] == "GCF"):
                    if key[3] != "_":
                        correct_accession = key[:3] + "_" + key[3:]

                if key in files_missing_in_tsv:
                    shutil.copy(accession_dict[key]["filepath"], notintsvdir)
                else:
                    if correct_accession not in df["Assembly Accession"].tolist():
                        raise IOError("The accession {} is not in the dataframe, but we should have found it.".format(correct_accession))
                    status = df.loc[df["Assembly Accession"] == correct_accession, "Embargo"].iloc[0]
                    if status == scope.NOT_ASSESSED:
                        dest = os.path.join(args.output_directory, f"genomes_not_assessed_rbh_files_{datetoday}")
                        os.makedirs(dest, exist_ok=True)
                    elif status == OPEN:
                        dest = notembargodir
                    else:
                        dest = embargodir
                    shutil.copy(accession_dict[key]["filepath"], dest)
            print()
            print()

    df = df.sort_values(by=["Lineage", "Embargo"], ascending=[True, True])
    df = df.reset_index(drop=True)

    allspreadsheet        = os.path.join(args.output_directory, f"{args.prefix}_all_{datetoday}.tsv")
    embargospreadsheet    = os.path.join(args.output_directory, f"{args.prefix}_embargoed_{datetoday}.tsv")
    notembargospreadsheet = os.path.join(args.output_directory, f"{args.prefix}_notembargoed_{datetoday}.tsv")
    df.to_csv(allspreadsheet, sep="\t", index=False)
    df[df["Embargo"] == "Not Embargoed"].to_csv(notembargospreadsheet, sep="\t", index=False)
    df[df["Embargo"].isin(["Embargoed", REVIEW])].to_csv(embargospreadsheet, sep="\t", index=False)

    keep_columns = ["Assembly Accession", "Current Accession", "Organism Name", "Organism Common Name",
                    "Assembly Submitter", "Organism Taxonomic ID",
                    "Embargo", "EmbargoPolicy", "EmbargoPolicyLink", "EmbargoReason", "EmbargoLiftPublication",
                    "EmbargoLiftPublicationPMID", "EmbargoLiftPublicationDOI", "EmbargoLiftDate", "EmbargoDaysUntil",
                    "Lineage", "Annotation Name",
                    "Annotation Pipeline", "Annotation Provider",
                    "Annotation Release Date", "Assembly BioSample Accession", "Assembly BioSample BioProject Accession",
                    "Assembly BioSample Description Comment", "Assembly BioSample Description Organism Name",
                    "Assembly BioSample Description Title", "Assembly BioSample Sample Identifiers Database",
                    "Assembly BioSample Last updated", "Assembly BioSample Owner Name", "Assembly BioSample Publication date",
                    "Assembly Description", "Assembly Level", "Assembly Name", "Assembly Notes", "Assembly Paired Assembly Accession",
                    "Assembly Refseq Category", "Assembly Release Date"]
    keep_columns = [c for c in keep_columns if c in df.columns]
    keep_columns += ["EmbargoBasis", "PolicyMembershipEvidence", "PolicyCohortEvidence", "AssemblyPublicationDOI",
                     "AssemblyPublicationDate", "AssemblyPublicationEvidence", "AssemblyPublicationRole", "CitationGuidance",
                     "JournalPublicationDOI", "JournalPublicationDate", "JournalPublicationEvidence"]
    keep_columns += [c for c in ["LiteratureLeadDOI", "LiteratureLeadPMID", "LiteratureLeadEvidence"] if c in df]
    subdf = df[keep_columns]
    allspreadsheet        = os.path.join(args.output_directory, f"{args.prefix}_all_{datetoday}_fewerColumns.tsv")
    embargospreadsheet    = os.path.join(args.output_directory, f"{args.prefix}_embargoed_{datetoday}_fewerColumns.tsv")
    notembargospreadsheet = os.path.join(args.output_directory, f"{args.prefix}_notembargoed_{datetoday}_fewerColumns.tsv")
    subdf.to_csv(allspreadsheet, sep="\t", index=False)
    subdf[subdf["Embargo"] == "Not Embargoed"].to_csv(notembargospreadsheet, sep="\t", index=False)
    subdf[subdf["Embargo"].isin(["Embargoed", REVIEW])].to_csv(embargospreadsheet, sep="\t", index=False)

    reportfile = os.path.join(args.output_directory, f"{args.prefix}_report_{datetoday}.txt")
    generate_report(reportfile, df, files_missing_in_tsv, accession_dict)

    # (6b) Markdown dashboard for humans (renders on the GitHub repo page).
    if not args.no_dashboard:
        md_path = _report.write_markdown_dashboard(df, args.dashboard_dir, today=now())
        print("Wrote dashboard to {}".format(md_path))


if __name__ == "__main__":
    main()
