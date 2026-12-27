#!/usr/bin/env python3
"""Acquire and verify a researcher-curated RefSeq taxonomy reference panel."""

import argparse
import csv
import hashlib
import importlib.util
import json
import os
import re
import shutil
import tempfile
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DATASETS_API = "https://api.ncbi.nlm.nih.gov/datasets/v2"
ASSEMBLY_RE = re.compile(r"^GCF_[0-9]{9}\.[0-9]+$")
INPUT_FIELDS = ("accession", "expected_species", "role", "selection_rationale")
MANIFEST_FIELDS = (
    "reference_id", "species", "source", "version", "sha256", "fasta_path",
    "source_accession", "assembly_version", "tax_id", "refseq_category",
    "assembly_level", "retrieved_at_utc", "role", "selection_rationale",
    "ncbi_assembly_url",
)
ALLOWED_ROLES = {
    "ecoli",
    "close_relative",
    "broad_comparator",
    "shigella_context",
}

from_preflight_spec = importlib.util.spec_from_file_location(
    "taxonomy_reference_preflight", ROOT / "scripts/08_genome_qc_preflight.py"
)
preflight = importlib.util.module_from_spec(from_preflight_spec)
from_preflight_spec.loader.exec_module(preflight)


def utc_now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_panel(path):
    with Path(path).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        missing = set(INPUT_FIELDS) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"panel input missing columns: {sorted(missing)}")
        rows = list(reader)
    if not rows:
        raise ValueError(f"panel input is empty: {path}")
    accessions = set()
    for row in rows:
        accession = (row.get("accession") or "").strip()
        species = (row.get("expected_species") or "").strip()
        role = (row.get("role") or "").strip()
        rationale = (row.get("selection_rationale") or "").strip()
        if not ASSEMBLY_RE.fullmatch(accession):
            raise ValueError(f"invalid versioned RefSeq assembly accession: {accession!r}")
        if accession in accessions:
            raise ValueError(f"duplicate reference accession: {accession}")
        if not species or not rationale or role not in ALLOWED_ROLES:
            raise ValueError(f"incomplete or invalid selection metadata for {accession}")
        if role == "shigella_context" and not species.lower().startswith("shigella"):
            raise ValueError(f"shigella_context role requires a Shigella species: {accession}")
        accessions.add(accession)
        row.update(
            accession=accession,
            expected_species=species,
            role=role,
            selection_rationale=rationale,
        )
    ecoli = [row for row in rows if row["role"] == "ecoli"]
    close_species = {
        row["expected_species"].lower()
        for row in rows
        if row["role"] == "close_relative"
    }
    broad_species = {
        row["expected_species"].lower()
        for row in rows
        if row["role"] == "broad_comparator"
    }
    if len(ecoli) < 3 or any(
        not row["expected_species"].lower().startswith("escherichia coli")
        for row in ecoli
    ):
        raise ValueError("panel requires at least three references assigned to E. coli")
    if len(close_species) < 2 or any(
        species.startswith(("escherichia coli", "shigella"))
        for species in close_species
    ):
        raise ValueError(
            "panel requires at least two distinct non-E. coli, non-Shigella close-relative species"
        )
    if len(broad_species) < 2 or any(
        species.startswith(("escherichia coli", "shigella"))
        for species in broad_species
    ):
        raise ValueError(
            "panel requires at least two distinct broad-comparator species; "
            "Shigella must be listed separately as shigella_context"
        )
    return rows


def read_json(path, default):
    path = Path(path)
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else default


def atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    os.replace(temporary, path)


def atomic_csv(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def request_json(url, opener=None):
    request = urllib.request.Request(
        url, headers={"User-Agent": "maskedabstain-amr-taxonomy-reference-prep/1.0"}
    )
    opener = opener or urllib.request.urlopen
    try:
        with opener(request, timeout=60) as response:
            return json.loads(response.read().decode("utf-8"))
    except (urllib.error.URLError, TimeoutError, OSError, json.JSONDecodeError) as error:
        raise RuntimeError(f"NCBI metadata request failed for {url}: {error}") from error


def get_assembly_report(accession, opener=None):
    url = f"{DATASETS_API}/genome/accession/{accession}/dataset_report"
    payload = request_json(url, opener=opener)
    reports = payload.get("reports")
    if not isinstance(reports, list) or len(reports) != 1:
        raise ValueError(f"NCBI returned no unique assembly report for {accession}")
    report = reports[0]
    returned_accession = report.get("accession")
    if returned_accession != accession:
        raise ValueError(
            f"NCBI accession mismatch: requested {accession}, received {returned_accession!r}"
        )
    organism = report.get("organism") or {}
    assembly = report.get("assembly_info") or {}
    organism_name = (organism.get("organism_name") or "").strip()
    if not organism_name:
        raise ValueError(f"NCBI assembly report has no organism name for {accession}")
    return url, report, organism, assembly


def species_name_matches(expected, reported):
    expected = " ".join(expected.lower().split())
    reported = " ".join(reported.lower().split())
    return reported == expected or reported.startswith(expected + " ")


def fasta_member_name(archive, accession):
    members = [
        member for member in archive.infolist()
        if not member.is_dir()
        and Path(member.filename).name.endswith(".fna")
        and accession in Path(member.filename).name
    ]
    if len(members) != 1:
        raise ValueError(
            f"NCBI archive must contain one FASTA for {accession}; found {len(members)}"
        )
    return members[0]


def fetch_fasta(accession, output_path, minimum_free_bytes=0, opener=None):
    query = urllib.parse.urlencode({"include_annotation_type": "GENOME_FASTA"})
    url = f"{DATASETS_API}/genome/accession/{accession}/download?{query}"
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": "maskedabstain-amr-taxonomy-reference-prep/1.0",
            "Accept": "application/zip",
        },
    )
    opener = opener or urllib.request.urlopen
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    free_bytes = shutil.disk_usage(output_path.parent).free
    if free_bytes < minimum_free_bytes:
        raise OSError(
            f"Drive has {free_bytes} free bytes; configured reserve is "
            f"{minimum_free_bytes}"
        )
    with tempfile.TemporaryDirectory(prefix="ncbi-reference-") as temp_dir:
        archive_path = Path(temp_dir) / f"{accession}.zip"
        try:
            with opener(request, timeout=180) as response, archive_path.open("wb") as out:
                for block in iter(lambda: response.read(1024 * 1024), b""):
                    out.write(block)
        except (urllib.error.URLError, TimeoutError, OSError) as error:
            raise RuntimeError(f"NCBI genome download failed for {accession}: {error}") from error
        try:
            with zipfile.ZipFile(archive_path) as archive:
                member = fasta_member_name(archive, accession)
                fasta = archive.read(member)
        except (zipfile.BadZipFile, OSError) as error:
            raise ValueError(f"invalid NCBI genome archive for {accession}: {error}") from error
    preflight.parse_fasta(fasta)
    temporary = output_path.with_name(output_path.name + ".tmp")
    temporary.write_bytes(fasta)
    os.replace(temporary, output_path)
    return sha256_file(output_path), url


def validate_output_dir(path):
    path = Path(path).expanduser().resolve()
    try:
        path.relative_to(ROOT)
    except ValueError:
        return path
    raise ValueError(
        f"reference FASTAs must be outside the Git repository; use a Drive path, not {path}"
    )


def prepare_panel(panel_path, output_dir, minimum_free_bytes=0, opener=None):
    panel = read_panel(panel_path)
    output_dir = validate_output_dir(output_dir)
    fasta_dir = output_dir / "fastas"
    manifest_path = output_dir / "taxonomy_references.csv"
    provenance_path = output_dir / "taxonomy_references.provenance.json"
    checkpoint_path = output_dir / "taxonomy_references.checkpoint.json"
    checkpoint = read_json(checkpoint_path, {"references": {}})
    selected_accessions = {row["accession"] for row in panel}
    stale_accessions = set(checkpoint["references"]) - selected_accessions
    if stale_accessions:
        raise ValueError(
            "existing reference output contains accessions outside this panel; "
            "use a new output directory rather than deleting or reusing files"
        )
    references = {}
    for selected in panel:
        accession = selected["accession"]
        report_url, report, organism, assembly = get_assembly_report(
            accession, opener=opener
        )
        organism_name = organism["organism_name"].strip()
        if not species_name_matches(selected["expected_species"], organism_name):
            raise ValueError(
                f"NCBI organism mismatch for {accession}: expected "
                f"{selected['expected_species']!r}, received {organism_name!r}"
            )
        fasta_path = fasta_dir / f"{accession}_genomic.fna"
        prior = checkpoint["references"].get(accession, {})
        retrieved_at = prior.get("retrieved_at_utc")
        download_url = prior.get("download_url", "")
        expected_sha = prior.get("sha256")
        if fasta_path.is_file():
            if not expected_sha:
                raise ValueError(
                    f"untracked reference FASTA exists without a resumable checksum: {fasta_path}"
                )
            actual_sha = sha256_file(fasta_path)
            if actual_sha.lower() != expected_sha.lower():
                raise ValueError(f"cached reference FASTA SHA-256 mismatch: {fasta_path}")
            preflight.parse_fasta(fasta_path.read_bytes())
        else:
            actual_sha, download_url = fetch_fasta(
                accession,
                fasta_path,
                minimum_free_bytes=minimum_free_bytes,
                opener=opener,
            )
            retrieved_at = utc_now()
        record = {
            "reference_id": accession,
            "species": organism_name,
            "source": "NCBI RefSeq via NCBI Datasets v2",
            "version": accession.rsplit(".", 1)[1],
            "sha256": actual_sha,
            "fasta_path": str(fasta_path.resolve()),
            "source_accession": accession,
            "assembly_version": accession.rsplit(".", 1)[1],
            "tax_id": organism.get("tax_id", ""),
            "refseq_category": assembly.get("refseq_category", ""),
            "assembly_level": assembly.get("assembly_level", ""),
            "retrieved_at_utc": retrieved_at or utc_now(),
            "role": selected["role"],
            "selection_rationale": selected["selection_rationale"],
            "expected_species": selected["expected_species"],
            "ncbi_assembly_url": f"https://www.ncbi.nlm.nih.gov/datasets/genome/{accession}/",
        }
        references[accession] = {
            **record,
            "reported_organism_name": organism_name,
            "assembly_report_url": report_url,
            "download_url": download_url,
            "ncbi_dataset_report": report,
        }
        checkpoint["references"][accession] = {
            "sha256": actual_sha,
            "retrieved_at_utc": record["retrieved_at_utc"],
            "download_url": download_url,
        }
        atomic_json(checkpoint_path, checkpoint)

    ordered = [references[row["accession"]] for row in panel]
    manifest_rows = [{key: ref[key] for key in MANIFEST_FIELDS} for ref in ordered]
    atomic_csv(manifest_path, MANIFEST_FIELDS, manifest_rows)
    atomic_json(provenance_path, {
        "generated_at_utc": utc_now(),
        "selection_input": str(Path(panel_path).resolve()),
        "source": "NCBI RefSeq / NCBI Datasets v2",
        "references": ordered,
    })
    return manifest_path, provenance_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--panel-csv",
        required=True,
        help="Researcher-curated NCBI accession/species/role table",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Reference output directory outside Git, under Drive",
    )
    parser.add_argument(
        "--minimum-free-bytes",
        type=int,
        default=0,
        help="Stop before downloading if Drive free space is below this reserve",
    )
    args = parser.parse_args()
    try:
        if args.minimum_free_bytes < 0:
            raise ValueError("--minimum-free-bytes must be nonnegative")
        manifest, provenance = prepare_panel(
            args.panel_csv,
            args.output_dir,
            minimum_free_bytes=args.minimum_free_bytes,
        )
    except (OSError, RuntimeError, ValueError) as error:
        parser.error(str(error))
    print(f"Reference manifest: {manifest}")
    print(f"NCBI provenance: {provenance}")


if __name__ == "__main__":
    main()
