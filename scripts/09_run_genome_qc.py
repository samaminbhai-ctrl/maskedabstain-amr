#!/usr/bin/env python3
"""Run resumable QUAST, CheckM2, and FastANI QC on integrity-verified genomes."""

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import importlib.util
import json
import math
import os
import shutil
import subprocess
import tempfile
import uuid
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
from_preflight = importlib.util.spec_from_file_location(
    "genome_qc_preflight", ROOT / "scripts/08_genome_qc_preflight.py"
)
preflight = importlib.util.module_from_spec(from_preflight)
from_preflight.loader.exec_module(preflight)
VERIFIED_INPUT_STATUSES = preflight.VERIFIED_INPUT_STATUSES

QUAST_FIELDS = [
    "accession", "total_length", "contigs", "n50", "l50",
    "gc_percent", "largest_contig", "quast_version", "status", "error",
]
CHECKM_FIELDS = [
    "accession", "completeness", "contamination", "checkm2_version",
    "database_path", "status", "error",
]
TAXONOMY_FIELDS = [
    "accession", "best_reference_id", "best_reference_species", "ani",
    "mapped_fragments", "total_query_fragments", "query_alignment_fraction",
    "reference_manifest_sha256", "fastani_version", "execution_status",
    "taxonomy_status", "error",
]
STAGE_FILES = {
    "quast": ("assembly_metrics.csv", QUAST_FIELDS),
    "checkm2": ("checkm2_results.csv", CHECKM_FIELDS),
    "taxonomy": ("taxonomy_results.csv", TAXONOMY_FIELDS),
}


def utc_now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_csv(path):
    with Path(path).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames:
            raise ValueError(f"CSV has no header: {path}")
        return list(reader)


def atomic_csv(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", newline="", encoding="utf-8", dir=path.parent,
        prefix=f".{path.name}.", suffix=".tmp", delete=False,
    ) as stream:
        temporary = Path(stream.name)
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
        stream.flush()
        os.fsync(stream.fileno())
    try:
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", dir=path.parent,
        prefix=f".{path.name}.", suffix=".tmp", delete=False,
    ) as stream:
        temporary = Path(stream.name)
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    try:
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def ensure_output_directory_reusable(output_dir, run_manifest_path):
    output_dir = Path(output_dir)
    if (
        not Path(run_manifest_path).is_file()
        and any(output_dir.iterdir())
    ):
        raise ValueError(
            "QC output directory is nonempty but has no run manifest; "
            "choose a new output directory to avoid reusing unverified files"
        )


def version(command, args):
    executable = shutil.which(command)
    if not executable:
        raise FileNotFoundError(f"required tool is not installed or on PATH: {command}")
    completed = subprocess.run(
        [executable, *args], capture_output=True, text=True, timeout=30, check=False
    )
    text = (completed.stdout or completed.stderr).strip()
    return text.splitlines()[0] if text else f"exit_{completed.returncode}"


def accession_from_name(value):
    name = Path(value).name
    for suffix in (".fasta.gz", ".fasta", ".fna", ".fa", ".gz"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
    return name


def parse_quast_report(path, expected_accessions):
    with Path(path).open(newline="", encoding="utf-8") as stream:
        rows = list(csv.reader(stream, delimiter="\t"))
    if not rows or len(rows[0]) < 2:
        raise ValueError("QUAST report.tsv has no assembly columns")
    header_accessions = [accession_from_name(value) for value in rows[0][1:]]
    if not set(expected_accessions).issubset(set(header_accessions)):
        raise ValueError("QUAST report columns do not cover the expected batch")
    matrix = {}
    for row in rows[1:]:
        if len(row) < 2:
            continue
        metric = row[0].strip().lower()
        for accession, value in zip(header_accessions, row[1:]):
            matrix.setdefault(accession, {})[metric] = value.strip()
    aliases = {
        "total_length": ("total length", "total length (>= 0 bp)"),
        "contigs": ("# contigs", "contigs"),
        "n50": ("n50",),
        "l50": ("l50",),
        "gc_percent": ("gc (%)", "gc"),
        "largest_contig": ("largest contig",),
    }

    def lookup(data, keys):
        for key in keys:
            if key in data:
                return data[key]
        return ""

    output = {}
    for accession in expected_accessions:
        values = matrix.get(accession, {})
        output[accession] = {
            "accession": accession,
            "total_length": lookup(values, aliases["total_length"]),
            "contigs": lookup(values, aliases["contigs"]),
            "n50": lookup(values, aliases["n50"]),
            "l50": lookup(values, aliases["l50"]),
            "gc_percent": lookup(values, aliases["gc_percent"]),
            "largest_contig": lookup(values, aliases["largest_contig"]),
            "status": "complete" if values else "failed",
            "error": "" if values else "QUAST report missing accession column",
        }
    return output


def parse_checkm_report(path, expected_accessions, tool_version, database_path):
    output = {}
    with Path(path).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError("CheckM2 quality_report.tsv has no header")
        for row in reader:
            accession = accession_from_name(row.get("Name") or row.get("name") or "")
            if accession not in expected_accessions:
                continue
            completeness = row.get("Completeness", row.get("Completeness_Model_Used", ""))
            contamination = row.get("Contamination", "")
            try:
                completeness = float(completeness)
                contamination = float(contamination)
            except (TypeError, ValueError):
                output[accession] = {
                    "accession": accession,
                    "completeness": "",
                    "contamination": "",
                    "checkm2_version": tool_version,
                    "database_path": str(database_path),
                    "status": "failed",
                    "error": "CheckM2 report contains missing/non-numeric estimates",
                }
                continue
            output[accession] = {
                "accession": accession,
                "completeness": completeness,
                "contamination": contamination,
                "checkm2_version": tool_version,
                "database_path": str(database_path),
                "status": "complete",
                "error": "",
            }
    for accession in expected_accessions:
        output.setdefault(accession, {
            "accession": accession,
            "completeness": "",
            "contamination": "",
            "checkm2_version": tool_version,
            "database_path": str(database_path),
            "status": "failed",
            "error": "CheckM2 returned no prediction",
        })
    return output


def verify_reference_manifest(path):
    fields, rows = preflight.read_csv(path)
    required = {"reference_id", "species", "source", "version", "sha256", "fasta_path"}
    missing = required - set(fields)
    if missing:
        raise ValueError(f"reference manifest missing columns: {sorted(missing)}")
    if not rows:
        raise ValueError("reference manifest is empty")
    references = []
    seen_paths = set()
    seen_ids = set()
    for row in rows:
        reference_id = (row.get("reference_id") or "").strip()
        if not reference_id or reference_id in seen_ids:
            raise ValueError(f"taxonomy reference IDs must be nonempty and unique: {reference_id!r}")
        if any(
            not (row.get(field) or "").strip()
            for field in ("species", "source", "version", "sha256", "fasta_path")
        ):
            raise ValueError(f"taxonomy reference metadata is incomplete for {reference_id}")
        seen_ids.add(reference_id)
        fasta = Path(row["fasta_path"])
        if not fasta.is_file():
            raise ValueError(f"taxonomy reference file is missing: {fasta}")
        actual = sha256_file(fasta)
        if actual.lower() != row["sha256"].strip().lower():
            raise ValueError(f"taxonomy reference SHA-256 mismatch: {fasta}")
        preflight.parse_fasta(fasta.read_bytes())
        if str(fasta.resolve()) in seen_paths:
            raise ValueError(f"duplicate taxonomy reference path: {fasta}")
        seen_paths.add(str(fasta.resolve()))
        references.append({**row, "resolved_path": str(fasta.resolve())})
    species = {row["species"].strip().lower() for row in references}
    if not any("escherichia coli" in value for value in species):
        raise ValueError("taxonomy reference manifest requires at least one E. coli reference")
    if not any("escherichia coli" not in value for value in species):
        raise ValueError("taxonomy reference manifest requires a non-E. coli comparator")
    return references


def parse_fastani_output(path, accessions, references, ani_threshold, min_query_fraction, fastani_version, manifest_hash):
    reference_by_path = {
        str(Path(row["resolved_path"]).resolve()): row for row in references
    }
    best = {}
    if Path(path).is_file():
        with Path(path).open(encoding="utf-8") as stream:
            for line in stream:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 5:
                    continue
                query, reference_path, ani, mapped, total = fields[:5]
                accession = accession_from_name(query)
                reference = reference_by_path.get(str(Path(reference_path).resolve()))
                if accession not in accessions or not reference:
                    continue
                try:
                    record = {
                        "accession": accession,
                        "best_reference_id": reference["reference_id"],
                        "best_reference_species": reference["species"],
                        "ani": float(ani),
                        "mapped_fragments": int(mapped),
                        "total_query_fragments": int(total),
                        "query_alignment_fraction": int(mapped) / int(total) if int(total) else 0,
                        "reference_manifest_sha256": manifest_hash,
                        "fastani_version": fastani_version,
                        "execution_status": "complete",
                    }
                except (TypeError, ValueError, ZeroDivisionError):
                    continue
                previous = best.get(accession)
                if previous is None or record["ani"] > previous["ani"]:
                    best[accession] = record
    results = {}
    for accession in accessions:
        row = best.get(accession)
        if row is None:
            row = {
                "accession": accession,
                "best_reference_id": "",
                "best_reference_species": "",
                "ani": "",
                "mapped_fragments": "",
                "total_query_fragments": "",
                "query_alignment_fraction": "",
                "reference_manifest_sha256": manifest_hash,
                "fastani_version": fastani_version,
                "execution_status": "complete",
                "taxonomy_status": "taxonomy_unresolved",
                "error": "FastANI reported no usable reference hit",
            }
        elif (
            "escherichia coli" in row["best_reference_species"].strip().lower()
            and row["ani"] >= ani_threshold
            and row["query_alignment_fraction"] >= min_query_fraction
        ):
            row.update({"taxonomy_status": "taxonomy_confirmed_candidate", "error": ""})
        elif row["ani"] >= ani_threshold and row["query_alignment_fraction"] >= min_query_fraction:
            row.update({"taxonomy_status": "taxonomy_mismatch_candidate", "error": ""})
        else:
            row.update({
                "taxonomy_status": "taxonomy_unresolved",
                "error": "ANI or query alignment fraction below operational candidate threshold",
            })
        results[accession] = row
    return results


def thresholds_from_args(args):
    values = {
        "completeness_pass": args.completeness_pass,
        "contamination_pass": args.contamination_pass,
        "completeness_fail_below": args.completeness_fail_below,
        "contamination_fail_above": args.contamination_fail_above,
        "minimum_assembly_length": args.minimum_assembly_length,
        "maximum_assembly_length": args.maximum_assembly_length,
        "maximum_contigs": args.maximum_contigs,
        "taxonomy_ani": args.taxonomy_ani,
        "taxonomy_min_query_fraction": args.taxonomy_min_query_fraction,
        "threshold_sensitivity_completeness": [90.0, 95.0, 98.0],
        "threshold_sensitivity_contamination": [2.0, 5.0, 10.0],
        "status": "proposed_operational_candidates_not_researcher_approved",
    }
    if args.thresholds_json:
        custom = json.loads(Path(args.thresholds_json).read_text(encoding="utf-8"))
        for key, value in custom.items():
            if key in values and key != "status":
                values[key] = value
    numeric_ranges = {
        "completeness_pass": (0.0, 100.0),
        "contamination_pass": (0.0, 100.0),
        "completeness_fail_below": (0.0, 100.0),
        "contamination_fail_above": (0.0, 100.0),
        "taxonomy_ani": (0.0, 100.0),
        "taxonomy_min_query_fraction": (0.0, 1.0),
    }
    for key, (minimum, maximum) in numeric_ranges.items():
        value = values[key]
        if (
            isinstance(value, bool)
            or not isinstance(value, (int, float))
            or not math.isfinite(value)
            or not minimum <= value <= maximum
        ):
            raise ValueError(f"{key} must be a finite number in [{minimum}, {maximum}]")
    for key in ("minimum_assembly_length", "maximum_assembly_length", "maximum_contigs"):
        value = values[key]
        if value is not None and (
            isinstance(value, bool) or not isinstance(value, int) or value < 1
        ):
            raise ValueError(f"{key} must be a positive integer or null")
    for key in (
        "threshold_sensitivity_completeness",
        "threshold_sensitivity_contamination",
    ):
        value = values[key]
        if not isinstance(value, list) or any(
            isinstance(cutoff, bool)
            or not isinstance(cutoff, (int, float))
            or not math.isfinite(cutoff)
            or not 0 <= cutoff <= 100
            for cutoff in value
        ):
            raise ValueError(f"{key} must be a list of finite numbers in [0, 100]")
    if (
        values["minimum_assembly_length"] is not None
        and values["maximum_assembly_length"] is not None
        and values["minimum_assembly_length"] > values["maximum_assembly_length"]
    ):
        raise ValueError("minimum assembly length must not exceed maximum assembly length")
    if values["completeness_fail_below"] > values["completeness_pass"]:
        raise ValueError("completeness fail threshold must not exceed pass threshold")
    if values["contamination_fail_above"] < values["contamination_pass"]:
        raise ValueError("contamination fail threshold must not be below pass threshold")
    return values


def classify_qc(input_status, quast, checkm, taxonomy, thresholds):
    if input_status not in VERIFIED_INPUT_STATUSES:
        return "input_integrity_fail"
    if quast.get("status", "not_run") == "not_run" and checkm.get("status", "not_run") == "not_run":
        return "not_processed"
    if quast.get("status") != "complete" or checkm.get("status") != "complete":
        return "tool_execution_fail"
    try:
        completeness = float(checkm["completeness"])
        contamination = float(checkm["contamination"])
        total_length = int(float(quast["total_length"].replace(",", "")))
        contigs = int(float(quast["contigs"].replace(",", "")))
    except (KeyError, TypeError, ValueError, AttributeError):
        return "qc_uncertain"
    if (
        completeness < thresholds["completeness_fail_below"]
        or contamination > thresholds["contamination_fail_above"]
    ):
        return "qc_fail"
    if thresholds["minimum_assembly_length"] is not None and total_length < thresholds["minimum_assembly_length"]:
        return "qc_fail"
    if thresholds["maximum_assembly_length"] is not None and total_length > thresholds["maximum_assembly_length"]:
        return "qc_fail"
    if thresholds["maximum_contigs"] is not None and contigs > thresholds["maximum_contigs"]:
        return "qc_fail"
    if completeness < thresholds["completeness_pass"] or contamination > thresholds["contamination_pass"]:
        return "qc_uncertain"
    return "qc_pass_candidate"


def save_stage_rows(stage_dir, filename, fields, rows):
    path = Path(stage_dir) / filename
    rows = list(rows)
    atomic_csv(path, fields, rows)
    atomic_json(path.with_suffix(path.suffix + ".sha256.json"), {
        "sha256": sha256_file(path),
        "accession_count": len(rows),
        "completed_at_utc": utc_now(),
    })


def load_stage_rows(path, expected, fields):
    if not Path(path).is_file():
        return None
    rows = read_csv(path)
    by_accession = {row.get("accession"): row for row in rows}
    if len(by_accession) != len(rows):
        raise ValueError(f"stage output contains duplicate accession rows: {path}")
    if not set(by_accession).issubset(set(expected)):
        raise ValueError(
            f"existing stage output contains unexpected accessions: {path}"
        )
    if any(field not in (rows[0] if rows else {}) for field in fields):
        return None
    marker = Path(path).with_suffix(Path(path).suffix + ".sha256.json")
    if marker.is_file():
        marker_data = json.loads(marker.read_text(encoding="utf-8"))
        actual_hash = sha256_file(path)
        if marker_data.get("sha256") != actual_hash:
            raise ValueError(f"completed QC stage checksum mismatch: {path}")
    else:
        atomic_json(marker, {
            "sha256": sha256_file(path),
            "accession_count": len(rows),
            "recovered_marker_after_atomic_stage_write": True,
        })
    return by_accession


def run_tool(command, cwd=None):
    completed = subprocess.run(command, cwd=cwd, capture_output=True, text=True, check=False)
    if completed.returncode:
        raise RuntimeError(
            f"command failed ({completed.returncode}): {' '.join(map(str, command))}\n"
            f"{(completed.stderr or completed.stdout)[-4000:]}"
        )
    return completed


def run_chunk(
    chunk_number, rows, output_dir, temp_root, checkm2_database,
    reference_manifest, threads, thresholds, args,
):
    verified = [
        row for row in rows
        if row.get("input_integrity_status") in VERIFIED_INPUT_STATUSES
    ]
    chunk_dir = Path(output_dir) / f"chunk-{chunk_number:04d}"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    failures = []
    if not verified:
        return {}, {}, {}, failures
    accessions = [row["accession"] for row in verified]
    quast_path = chunk_dir / STAGE_FILES["quast"][0]
    checkm_path = chunk_dir / STAGE_FILES["checkm2"][0]
    taxonomy_path = chunk_dir / STAGE_FILES["taxonomy"][0]
    quast_rows = load_stage_rows(quast_path, accessions, QUAST_FIELDS) or {}
    checkm_rows = load_stage_rows(checkm_path, accessions, CHECKM_FIELDS) or {}
    taxonomy_rows = load_stage_rows(taxonomy_path, accessions, TAXONOMY_FIELDS) or {}
    pending_quast = [
        accession for accession in accessions
        if quast_rows.get(accession, {}).get("status") != "complete"
    ]
    pending_checkm = [
        accession for accession in accessions
        if checkm_rows.get(accession, {}).get("status") != "complete"
    ]
    pending_taxonomy = [accession for accession in accessions if accession not in taxonomy_rows]
    pending_union = set(pending_quast + pending_checkm + pending_taxonomy)

    print(
        f"\n[QC_PROGRESS_REPORTING_V1] Chunk {chunk_number}: "
        f"{len(accessions)} genomes | "
        f"QUAST pending={len(pending_quast)}, "
        f"CheckM2 pending={len(pending_checkm)}, "
        f"FastANI pending={len(pending_taxonomy)}",
        flush=True,
    )

    if pending_union:
        drive_free = shutil.disk_usage(output_dir).free
        drive_reserve = getattr(args, "minimum_drive_free_bytes", 1_000_000_000)
        if drive_free < drive_reserve:
            raise OSError(
                f"Drive storage below configured reserve before chunk {chunk_number}: "
                f"{drive_free} available, {drive_reserve} required"
            )
        rows_by_accession = {row["accession"]: row for row in verified}
        required_bytes = sum(
            int(rows_by_accession[accession]["fasta_uncompressed_bytes"])
            for accession in pending_union
        )
        temp_root = Path(temp_root)
        temp_root.mkdir(parents=True, exist_ok=True)
        free = shutil.disk_usage(temp_root).free
        estimated = required_bytes * 2 + args.local_reserve_bytes
        if free < estimated:
            raise OSError(
                f"local temporary storage insufficient before chunk {chunk_number}: "
                f"{free} available, {estimated} required"
            )
        work = Path(tempfile.mkdtemp(prefix=f"candidate-a-qc-{chunk_number:04d}-", dir=temp_root))
        stage_errors = []
        try:
            input_dir = work / "inputs"
            input_dir.mkdir()
            query_files = {}
            for accession in sorted(pending_union):
                row = rows_by_accession[accession]
                source = Path(row["fasta_path"])
                target = input_dir / f"{accession}.fasta"
                with gzip.open(source, "rb") as compressed, target.open("wb") as plain:
                    shutil.copyfileobj(compressed, plain)
                query_files[accession] = target
            quast_version = version("quast.py", ["--version"])
            checkm_version = version("checkm2", ["--version"])
            fastani_version = version("fastANI", ["-v"])

            if pending_quast:
                print(f"[Chunk {chunk_number}] QUAST started ({len(pending_quast)} genomes)", flush=True)
                quast_work = work / "quast"
                command = [
                    shutil.which("quast.py"), "--threads", str(threads),
                    "--no-html", "--no-plots", "-o", str(quast_work),
                    *[str(query_files[accession]) for accession in pending_quast],
                ]
                run_tool(command)
                parsed = parse_quast_report(quast_work / "report.tsv", pending_quast)
                for row in parsed.values():
                    row["quast_version"] = quast_version
                quast_rows.update(parsed)
                save_stage_rows(chunk_dir, STAGE_FILES["quast"][0], QUAST_FIELDS, quast_rows.values())
                shutil.copy2(
                    quast_work / "report.tsv",
                    chunk_dir / f"quast_report_{uuid.uuid4().hex}.tsv",
                )
                print(f"[Chunk {chunk_number}] QUAST completed: {len(quast_rows)} records", flush=True)
            else:
                print(f"[Chunk {chunk_number}] QUAST already complete; skipping", flush=True)

            if pending_checkm:
                print(f"[Chunk {chunk_number}] CheckM2 started ({len(pending_checkm)} genomes)", flush=True)
                checkm_input_dir = work / "checkm2_inputs"
                checkm_input_dir.mkdir()
                for accession in pending_checkm:
                    shutil.copy2(
                        query_files[accession],
                        checkm_input_dir / f"{accession}.fna",
                    )
                checkm_work = work / "checkm2"
                try:
                    run_tool([
                        shutil.which("checkm2"), "predict", "--threads", str(threads),
                        "--input", str(checkm_input_dir), "-x", "fna",
                        "--output-directory", str(checkm_work),
                        "--database_path", str(checkm2_database),
                    ])
                    parsed = parse_checkm_report(
                        checkm_work / "quality_report.tsv", pending_checkm,
                        checkm_version, checkm2_database,
                    )
                    checkm_rows.update(parsed)
                    save_stage_rows(chunk_dir, STAGE_FILES["checkm2"][0], CHECKM_FIELDS, checkm_rows.values())
                    shutil.copy2(
                        checkm_work / "quality_report.tsv",
                        chunk_dir / f"checkm2_quality_report_{uuid.uuid4().hex}.tsv",
                    )
                    print(f"[Chunk {chunk_number}] CheckM2 completed: {len(checkm_rows)} records", flush=True)
                except Exception as checkm_error:
                    for accession in pending_checkm:
                        checkm_rows[accession] = {
                            "accession": accession,
                            "completeness": "",
                            "contamination": "",
                            "checkm2_version": checkm_version,
                            "database_path": str(checkm2_database),
                            "status": "tool_execution_fail",
                            "error": str(checkm_error),
                        }
                    save_stage_rows(chunk_dir, STAGE_FILES["checkm2"][0], CHECKM_FIELDS, checkm_rows.values())
                    stage_errors.append(checkm_error)
            else:
                print(f"[Chunk {chunk_number}] CheckM2 already complete; skipping", flush=True)

            if pending_taxonomy:
                print(f"[Chunk {chunk_number}] FastANI started ({len(pending_taxonomy)} genomes)", flush=True)
                references = verify_reference_manifest(reference_manifest)
                ref_list = work / "references.txt"
                ref_list.write_text(
                    "\n".join(row["resolved_path"] for row in references) + "\n",
                    encoding="utf-8",
                )
                query_list = work / "queries.txt"
                query_list.write_text(
                    "\n".join(str(query_files[accession]) for accession in pending_taxonomy) + "\n",
                    encoding="utf-8",
                )
                fastani_output = work / "fastani.tsv"
                run_tool([
                    shutil.which("fastANI"), "--ql", str(query_list),
                    "--rl", str(ref_list), "-o", str(fastani_output),
                    "--threads", str(threads),
                ])
                taxonomy_rows = parse_fastani_output(
                    fastani_output, pending_taxonomy, references,
                    thresholds["taxonomy_ani"],
                    thresholds["taxonomy_min_query_fraction"],
                    fastani_version, sha256_file(reference_manifest),
                )
                parsed = taxonomy_rows
                taxonomy_rows = {**(load_stage_rows(taxonomy_path, accessions, TAXONOMY_FIELDS) or {}), **parsed}
                save_stage_rows(chunk_dir, STAGE_FILES["taxonomy"][0], TAXONOMY_FIELDS, taxonomy_rows.values())
                if fastani_output.exists():
                    shutil.copy2(
                        fastani_output,
                        chunk_dir / f"fastani_results_{uuid.uuid4().hex}.tsv",
                    )
                print(f"[Chunk {chunk_number}] FastANI completed: {len(taxonomy_rows)} records", flush=True)
            else:
                print(f"[Chunk {chunk_number}] FastANI already complete; skipping", flush=True)
            if stage_errors:
                raise stage_errors[0]
        except Exception as error:
            failures.append({
                "chunk": chunk_number,
                "accessions": accessions,
                "status": "tool_execution_fail",
                "error": str(error),
            })
            atomic_json(chunk_dir / "chunk_manifest.json", {
                "chunk": chunk_number,
                "status": "tool_execution_fail",
                "accessions": accessions,
                "error": str(error),
                "updated_at_utc": utc_now(),
            })
            raise
        finally:
            shutil.rmtree(work, ignore_errors=True)

    atomic_json(chunk_dir / "chunk_manifest.json", {
        "chunk": chunk_number,
        "status": (
            "partial"
            if any(row.get("status") != "complete" for row in quast_rows.values())
            or any(row.get("status") != "complete" for row in checkm_rows.values())
            or any(row.get("execution_status") != "complete" for row in taxonomy_rows.values())
            else "complete"
        ),
        "accessions": accessions,
        "updated_at_utc": utc_now(),
        "quast_complete": len(quast_rows),
        "checkm2_complete": len(checkm_rows),
        "taxonomy_records": len(taxonomy_rows),
        "stage_output_sha256": {
            filename: sha256_file(chunk_dir / filename)
            for filename, _fields in STAGE_FILES.values()
            if (chunk_dir / filename).is_file()
        },
        "qc_thresholds": thresholds,
        "qc_is_not_ast_genome_linkage": True,
    })
    return quast_rows, checkm_rows, taxonomy_rows, failures


def summarize(master, expected_count, output_dir, thresholds):
    count_for = lambda key: sum(row.get("input_integrity_status") == key for row in master)
    compressed_mismatch_sequence_verified = count_for(
        "compressed_mismatch_sequence_verified"
    )
    statuses = {}
    for row in master:
        status = row.get("qc_classification", "")
        statuses[status] = statuses.get(status, 0) + 1
    taxonomy = {}
    for row in master:
        status = row.get("taxonomy_status", "taxonomy_unresolved")
        taxonomy[status] = taxonomy.get(status, 0) + 1
    metrics = {}
    for label, predicate in [
        ("quast_completed", lambda r: r.get("quast_status") == "complete"),
        ("checkm2_completed", lambda r: r.get("checkm2_status") == "complete"),
        ("taxonomy_confirmed", lambda r: r.get("taxonomy_status") == "taxonomy_confirmed_candidate"),
    ]:
        metrics[label] = sum(predicate(row) for row in master)
    tool_failure_accessions = {
        row.get("accession", "")
        for row in master
        if row.get("quast_status") in {"failed", "tool_execution_fail"}
        or row.get("checkm2_status") in {"failed", "tool_execution_fail"}
        or row.get("taxonomy_execution_status") == "failed"
    }
    summary = {
        "generated_at_utc": utc_now(),
        "expected_accessions_denominator": expected_count,
        "master_rows": len(master),
        "retrieved_success_records": sum(row.get("retrieval_status") == "retrieved" for row in master),
        "integrity_verified": count_for("integrity_verified"),
        "compressed_mismatch_sequence_verified": compressed_mismatch_sequence_verified,
        **metrics,
        "qc_pass_candidates": statuses.get("qc_pass_candidate", 0),
        "qc_failures": statuses.get("qc_fail", 0),
        "uncertain_genomes": statuses.get("qc_uncertain", 0),
        "unresolved_taxonomy": taxonomy.get("taxonomy_unresolved", 0),
        "taxonomy_mismatch_candidates": taxonomy.get("taxonomy_mismatch_candidate", 0),
        "tool_execution_failures": len(tool_failure_accessions),
        "taxonomy_tool_execution_failures": sum(
            row.get("taxonomy_execution_status") == "failed" for row in master
        ),
        "input_integrity_failures": statuses.get("input_integrity_fail", 0),
        "missing_files": count_for("missing"),
        "invalid_files": count_for("invalid"),
        "duplicate_file_accessions": count_for("duplicate"),
        "thresholds": thresholds,
        "all_counts_use_expected_accession_denominator_unless_named_otherwise": True,
        "percentages_of_expected_accessions": {
            "retrieved_success_records": round(
                sum(row.get("retrieval_status") == "retrieved" for row in master)
                * 100 / expected_count, 4
            ) if expected_count else None,
            "integrity_verified": round(
                count_for("integrity_verified") * 100 / expected_count, 4
            ) if expected_count else None,
            "compressed_mismatch_sequence_verified": round(
                compressed_mismatch_sequence_verified * 100 / expected_count, 4
            ) if expected_count else None,
            "quast_completed": round(metrics["quast_completed"] * 100 / expected_count, 4)
            if expected_count else None,
            "checkm2_completed": round(metrics["checkm2_completed"] * 100 / expected_count, 4)
            if expected_count else None,
            "taxonomy_confirmed": round(metrics["taxonomy_confirmed"] * 100 / expected_count, 4)
            if expected_count else None,
            "qc_pass_candidates": round(statuses.get("qc_pass_candidate", 0) * 100 / expected_count, 4)
            if expected_count else None,
            "qc_failures": round(statuses.get("qc_fail", 0) * 100 / expected_count, 4)
            if expected_count else None,
            "uncertain_genomes": round(statuses.get("qc_uncertain", 0) * 100 / expected_count, 4)
            if expected_count else None,
        },
        "technical_qc_does_not_establish_ast_genome_linkage_or_lineage_independence": True,
    }
    output_dir = Path(output_dir)
    atomic_json(output_dir / "qc_summary.json", summary)

    failed = [
        row for row in master
        if row.get("qc_classification") in {
            "input_integrity_fail", "tool_execution_fail", "qc_fail"
        } or row.get("taxonomy_execution_status") == "failed"
    ]
    uncertain = [row for row in master if row.get("qc_classification") in {
        "qc_uncertain", "taxonomy_unresolved"
    }]
    if master:
        fields = list(master[0])
        atomic_csv(output_dir / "failed_accessions.csv", fields, failed)
        atomic_csv(output_dir / "uncertain_accessions.csv", fields, uncertain)
        sensitivity_rows = []
        complete_checkm = [
            row for row in master
            if row.get("checkm2_status") == "complete"
            and row.get("checkm2_completeness") != ""
            and row.get("checkm2_contamination") != ""
        ]
        for completeness_cutoff in thresholds["threshold_sensitivity_completeness"]:
            for contamination_cutoff in thresholds["threshold_sensitivity_contamination"]:
                passed = sum(
                    float(row["checkm2_completeness"]) >= completeness_cutoff
                    and float(row["checkm2_contamination"]) <= contamination_cutoff
                    for row in complete_checkm
                )
                sensitivity_rows.append({
                    "completeness_minimum": completeness_cutoff,
                    "contamination_maximum": contamination_cutoff,
                    "checkm2_complete_denominator": len(complete_checkm),
                    "threshold_pass_count": passed,
                    "threshold_pass_percent_of_checkm2_complete": round(
                        passed * 100 / len(complete_checkm), 4
                    ) if complete_checkm else "",
                    "is_approved_final_threshold": False,
                })
        atomic_csv(
            output_dir / "threshold_sensitivity.csv",
            [
                "completeness_minimum", "contamination_maximum",
                "checkm2_complete_denominator", "threshold_pass_count",
                "threshold_pass_percent_of_checkm2_complete",
                "is_approved_final_threshold",
            ],
            sensitivity_rows,
        )
    return summary


def run_pipeline(args):
    if args.chunk_size < 1 or args.threads < 1:
        raise ValueError("chunk size and thread count must be at least one")
    if args.local_reserve_bytes < 0 or args.minimum_drive_free_bytes < 0:
        raise ValueError("storage reserve byte counts must be nonnegative")
    if args.mode == "smoke" and args.smoke_count < 1:
        raise ValueError("smoke count must be at least one")
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    preflight_rows = read_csv(args.input_integrity)
    preflight_report = json.loads(Path(args.preflight_report).read_text(encoding="utf-8"))
    accessions_path = Path(args.accessions_file)
    _, canonical_rows = preflight.read_csv(accessions_path)
    canonical = [(row.get(args.accession_column) or "").strip() for row in canonical_rows]
    if len(canonical) != 4093 or len(canonical) != len(set(canonical)):
        raise ValueError("canonical accession manifest must contain exactly 4,093 unique rows")
    integrity_by_accession = {row["accession"]: row for row in preflight_rows}
    if len(integrity_by_accession) != len(preflight_rows):
        raise ValueError("input_integrity.csv contains duplicate accession rows")
    missing_catalog = set(canonical) - set(integrity_by_accession)
    if missing_catalog:
        raise ValueError(f"input integrity catalog omits {len(missing_catalog)} expected accessions")
    unlisted_integrity = set(integrity_by_accession) - set(canonical)
    if unlisted_integrity:
        raise ValueError(
            f"input integrity catalog contains {len(unlisted_integrity)} unlisted accessions"
        )

    if args.mode == "full" and not preflight_report.get("retrieval_complete_and_reconciled"):
        raise ValueError(
            "full QC blocked: retrieval/input-integrity preflight is incomplete; "
            "inspect preflight_report.json before continuing"
        )
    thresholds = thresholds_from_args(args)
    expected_tools = {
        "quast": ("quast.py", ["--version"]),
        "checkm2": ("checkm2", ["--version"]),
        "fastani": ("fastANI", ["-v"]),
    }
    versions = {name: version(*spec) for name, spec in expected_tools.items()}
    if not Path(args.checkm2_database).exists():
        raise FileNotFoundError(f"CheckM2 database path does not exist: {args.checkm2_database}")
    references = verify_reference_manifest(args.reference_manifest)
    if not any("escherichia coli" in row["species"].lower() for row in references):
        raise ValueError("taxonomy reference manifest requires at least one E. coli reference")
    configuration = {
        "mode": args.mode,
        "chunk_size": args.chunk_size,
        "threads": args.threads,
        "temp_dir": args.temp_dir,
        "local_reserve_bytes": args.local_reserve_bytes,
        "minimum_drive_free_bytes": args.minimum_drive_free_bytes,
        "canonical_accession_manifest_sha256": sha256_file(accessions_path),
        "input_integrity_sha256": sha256_file(args.input_integrity),
        "preflight_report_sha256": sha256_file(args.preflight_report),
        "checkm2_database": str(Path(args.checkm2_database).resolve()),
        "checkm2_database_size_bytes": preflight.directory_bytes(args.checkm2_database),
        "reference_manifest_sha256": sha256_file(args.reference_manifest),
        "tool_versions": versions,
        "thresholds": thresholds,
    }
    configuration_hash = hashlib.sha256(
        json.dumps(configuration, sort_keys=True).encode("utf-8")
    ).hexdigest()
    run_manifest_path = output_dir / "qc_run_manifest.json"
    ensure_output_directory_reusable(output_dir, run_manifest_path)
    if run_manifest_path.is_file():
        existing_manifest = json.loads(run_manifest_path.read_text(encoding="utf-8"))
        if existing_manifest.get("configuration_sha256") != configuration_hash:
            raise ValueError(
                "existing QC output was created with different parameters; "
                "use a new output directory rather than overwriting completed outputs"
            )

    eligible = [
        row for accession in canonical
        if (row := integrity_by_accession[accession]).get("input_integrity_status")
        in VERIFIED_INPUT_STATUSES
    ]
    if args.mode == "smoke":
        eligible = eligible[: args.smoke_count]
    elif len(eligible) != len(canonical):
        raise ValueError(
            f"full QC blocked: {len(eligible)}/{len(canonical)} inputs are integrity verified"
        )
    if not eligible:
        raise ValueError("no integrity-verified genomes are eligible for QC execution")

    run_manifest = {
        "started_at_utc": utc_now(),
        "status": "running",
        "mode": args.mode,
        "smoke_count": args.smoke_count if args.mode == "smoke" else None,
        "expected_accession_count": len(canonical),
        "eligible_verified_input_count": len(eligible),
        "chunk_size": args.chunk_size,
        "threads": args.threads,
        "temporary_directory": args.temp_dir,
        "minimum_drive_free_bytes": args.minimum_drive_free_bytes,
        "checkm2_database_path": args.checkm2_database,
        "checkm2_database_size_bytes": preflight.directory_bytes(args.checkm2_database),
        "checkm2_database_version_checksum_metadata": (
            json.loads(Path(args.checkm2_database_metadata).read_text(encoding="utf-8"))
            if args.checkm2_database_metadata else None
        ),
        "checkm2_database_metadata_file_sha256": (
            sha256_file(args.checkm2_database_metadata)
            if args.checkm2_database_metadata else ""
        ),
        "taxonomy_reference_manifest": args.reference_manifest,
        "taxonomy_reference_manifest_sha256": sha256_file(args.reference_manifest),
        "taxonomy_reference_files": [
            {
                "reference_id": row["reference_id"],
                "species": row["species"],
                "source": row["source"],
                "version": row["version"],
                "expected_sha256": row["sha256"],
                "observed_sha256": sha256_file(row["resolved_path"]),
                "path": row["resolved_path"],
                "size_bytes": Path(row["resolved_path"]).stat().st_size,
            }
            for row in references
        ],
        "tool_versions": versions,
        "parameters": {
            "quast": ["--threads", args.threads, "--no-html", "--no-plots"],
            "checkm2": [
                "predict", "--threads", args.threads,
                "-x", "fna", "--database_path", args.checkm2_database,
            ],
            "fastani": ["--ql", "chunk query list", "--rl", "verified reference list", "--threads", args.threads],
            "thresholds": thresholds,
            "thresholds_are_finally_approved": False,
        },
        "configuration_sha256": configuration_hash,
        "input_integrity_csv_sha256": sha256_file(args.input_integrity),
        "preflight_report_sha256": sha256_file(args.preflight_report),
        "qc_does_not_establish_ast_genome_linkage_or_lineage_validity": True,
    }
    atomic_json(run_manifest_path, run_manifest)

    master_path = output_dir / "genome_qc_master.csv"
    previous_master = {}
    if master_path.is_file():
        _, prior_rows = preflight.read_csv(master_path)
        previous_master = {row.get("accession", ""): row for row in prior_rows}
    stage_results = {}
    tool_failures = []
    eligible_accessions = [row["accession"] for row in eligible]
    for index in range(0, len(eligible), args.chunk_size):
        batch = eligible[index : index + args.chunk_size]
        chunk_number = index // args.chunk_size + 1
        total_chunks = (len(eligible) + args.chunk_size - 1) // args.chunk_size
        print(
            f"\n{'=' * 60}\n"
            f"STARTING CHUNK {chunk_number}/{total_chunks} "
            f"| genomes {index + 1}-{index + len(batch)} of {len(eligible)}\n"
            f"{'=' * 60}",
            flush=True,
        )
        try:
            quast, checkm, taxonomy, _ = run_chunk(
                chunk_number, batch, output_dir, args.temp_dir,
                args.checkm2_database, args.reference_manifest, args.threads,
                thresholds, args,
            )
        except Exception as error:
            if isinstance(error, OSError) and (
                "storage insufficient" in str(error).lower()
                or "storage below configured reserve" in str(error).lower()
            ):
                chunk_dir = output_dir / f"chunk-{chunk_number:04d}"
                chunk_dir.mkdir(parents=True, exist_ok=True)
                atomic_json(chunk_dir / "chunk_manifest.json", {
                    "chunk": chunk_number,
                    "status": "storage_blocked",
                    "accessions": [row["accession"] for row in batch],
                    "error": str(error),
                    "updated_at_utc": utc_now(),
                })
                run_manifest.update({
                    "status": "storage_blocked",
                    "storage_blocked_chunk": chunk_number,
                    "storage_block_error": str(error),
                    "updated_at_utc": utc_now(),
                })
                atomic_json(run_manifest_path, run_manifest)
                raise
            tool_failures.append({
                "chunk": chunk_number,
                "accessions": [row["accession"] for row in batch],
                "error": str(error),
            })
            chunk_dir = output_dir / f"chunk-{chunk_number:04d}"
            quast = load_stage_rows(
                chunk_dir / STAGE_FILES["quast"][0],
                [row["accession"] for row in batch], QUAST_FIELDS,
            ) or {}
            checkm = load_stage_rows(
                chunk_dir / STAGE_FILES["checkm2"][0],
                [row["accession"] for row in batch], CHECKM_FIELDS,
            ) or {}
            taxonomy = load_stage_rows(
                chunk_dir / STAGE_FILES["taxonomy"][0],
                [row["accession"] for row in batch], TAXONOMY_FIELDS,
            ) or {}
            for accession in [row["accession"] for row in batch]:
                quast.setdefault(accession, {
                    "accession": accession, "status": "tool_execution_fail", "error": str(error)
                })
                checkm.setdefault(accession, {
                    "accession": accession, "status": "tool_execution_fail", "error": str(error)
                })
                taxonomy.setdefault(accession, {
                    "accession": accession, "taxonomy_status": "taxonomy_unresolved",
                    "execution_status": "failed",
                    "error": str(error),
                })
        stage_results.update({
            row["accession"]: {
                "quast": quast.get(row["accession"], {}),
                "checkm2": checkm.get(row["accession"], {}),
                "taxonomy": taxonomy.get(row["accession"], {}),
            }
            for row in batch
        })
        master = []
        canonical_metadata = {
            (row.get(args.accession_column) or "").strip(): row
            for row in canonical_rows
        }
        for accession in canonical:
            integrity = integrity_by_accession[accession]
            old = previous_master.get(accession, {})
            stages = stage_results.get(accession, {})
            q = stages.get("quast", old)
            c = stages.get("checkm2", old)
            t = stages.get("taxonomy", old)
            classification = classify_qc(integrity["input_integrity_status"], q, c, t, thresholds)
            master.append({
                **{
                    f"manifest_{key}": value
                    for key, value in canonical_metadata[accession].items()
                    if key != args.accession_column
                },
                **{k: v for k, v in integrity.items() if k != "error"},
                "quast_total_length": q.get("total_length", old.get("quast_total_length", "")),
                "quast_version": q.get("quast_version", old.get("quast_version", "")),
                "quast_contigs": q.get("contigs", old.get("quast_contigs", "")),
                "quast_n50": q.get("n50", old.get("quast_n50", "")),
                "quast_l50": q.get("l50", old.get("quast_l50", "")),
                "quast_gc_percent": q.get("gc_percent", old.get("quast_gc_percent", "")),
                "quast_largest_contig": q.get("largest_contig", old.get("quast_largest_contig", "")),
                "quast_status": q.get("status", old.get("quast_status", "not_run")),
                "quast_error": q.get("error", old.get("quast_error", "")),
                "checkm2_completeness": c.get("completeness", old.get("checkm2_completeness", "")),
                "checkm2_contamination": c.get("contamination", old.get("checkm2_contamination", "")),
                "checkm2_version": c.get("checkm2_version", old.get("checkm2_version", "")),
                "checkm2_database_path": c.get("database_path", old.get("checkm2_database_path", "")),
                "checkm2_status": c.get("status", old.get("checkm2_status", "not_run")),
                "checkm2_error": c.get("error", old.get("checkm2_error", "")),
                "taxonomy_best_reference": t.get("best_reference_id", old.get("taxonomy_best_reference", "")),
                "taxonomy_best_species": t.get("best_reference_species", old.get("taxonomy_best_species", "")),
                "taxonomy_ani": t.get("ani", old.get("taxonomy_ani", "")),
                "taxonomy_mapped_fragments": t.get(
                    "mapped_fragments", old.get("taxonomy_mapped_fragments", "")
                ),
                "taxonomy_total_query_fragments": t.get(
                    "total_query_fragments", old.get("taxonomy_total_query_fragments", "")
                ),
                "taxonomy_query_alignment_fraction": t.get("query_alignment_fraction", old.get("taxonomy_query_alignment_fraction", "")),
                "taxonomy_reference_manifest_sha256": t.get(
                    "reference_manifest_sha256",
                    old.get("taxonomy_reference_manifest_sha256", ""),
                ),
                "fastani_version": t.get("fastani_version", old.get("fastani_version", "")),
                "taxonomy_status": t.get("taxonomy_status", old.get("taxonomy_status", "taxonomy_unresolved")),
                "taxonomy_execution_status": t.get(
                    "execution_status", old.get("taxonomy_execution_status", "not_run")
                ),
                "taxonomy_error": t.get("error", old.get("taxonomy_error", "")),
                "qc_classification": classification,
                "qc_threshold_status": thresholds["status"],
            })
        fields = list(master[0])
        atomic_csv(master_path, fields, master)
        previous_master = {row["accession"]: row for row in master}
        processed = index + len(batch)
        pct = processed / max(len(eligible), 1) * 100
        filled = int(pct // 2)
        bar = "█" * filled + "░" * (50 - filled)
        print(
            f"\nQC CHUNK PROGRESS [{bar}] {pct:.1f}%\n"
            f"Chunks: {chunk_number}/{total_chunks} | "
            f"Eligible genomes processed: {processed}/{len(eligible)}\n"
            f"Completed QC chunk {chunk_number}; master denominator={len(canonical)}",
            flush=True,
        )

    for accession in canonical:
        previous_master.setdefault(accession, {
            "accession": accession,
            "input_integrity_status": integrity_by_accession[accession]["input_integrity_status"],
            "qc_classification": "not_processed",
            "taxonomy_status": "taxonomy_unresolved",
        })
    master = [previous_master[accession] for accession in canonical]
    if len(master) != len(canonical):
        raise RuntimeError("internal master-table row count does not equal canonical denominator")
    atomic_csv(output_dir / "input_integrity.csv", preflight.RESULT_FIELDS, preflight_rows)
    atomic_csv(
        output_dir / "assembly_metrics.csv",
        [
            "accession", "total_length", "contigs", "n50", "l50", "quast_version",
            "gc_percent", "largest_contig", "status", "error",
        ],
        [{
            "accession": row["accession"],
            "total_length": row.get("quast_total_length", ""),
            "quast_version": row.get("quast_version", ""),
            "contigs": row.get("quast_contigs", ""),
            "n50": row.get("quast_n50", ""),
            "l50": row.get("quast_l50", ""),
            "gc_percent": row.get("quast_gc_percent", ""),
            "largest_contig": row.get("quast_largest_contig", ""),
            "status": row.get("quast_status", "not_run"),
            "error": row.get("quast_error", ""),
        } for row in master],
    )
    atomic_csv(
        output_dir / "checkm2_results.csv",
        [
            "accession", "completeness", "contamination", "status", "error",
            "checkm2_version", "checkm2_database_path",
        ],
        [{
            "accession": row["accession"],
            "completeness": row.get("checkm2_completeness", ""),
            "contamination": row.get("checkm2_contamination", ""),
            "checkm2_version": row.get("checkm2_version", ""),
            "status": row.get("checkm2_status", "not_run"),
            "error": row.get("checkm2_error", ""),
            "checkm2_database_path": args.checkm2_database,
        } for row in master],
    )
    atomic_csv(
        output_dir / "taxonomy_results.csv",
        [
            "accession", "best_reference_id", "best_reference_species", "ani",
            "mapped_fragments", "total_query_fragments", "query_alignment_fraction",
            "reference_manifest_sha256", "fastani_version", "execution_status",
            "taxonomy_status", "error",
        ],
        [{
            "accession": row["accession"],
            "best_reference_id": row.get("taxonomy_best_reference", ""),
            "best_reference_species": row.get("taxonomy_best_species", ""),
            "ani": row.get("taxonomy_ani", ""),
            "mapped_fragments": row.get("taxonomy_mapped_fragments", ""),
            "total_query_fragments": row.get("taxonomy_total_query_fragments", ""),
            "query_alignment_fraction": row.get("taxonomy_query_alignment_fraction", ""),
            "reference_manifest_sha256": row.get("taxonomy_reference_manifest_sha256", ""),
            "fastani_version": row.get("fastani_version", ""),
            "execution_status": row.get("taxonomy_execution_status", "not_run"),
            "taxonomy_status": row.get("taxonomy_status", "taxonomy_unresolved"),
            "error": row.get("taxonomy_error", ""),
        } for row in master],
    )
    summary = summarize(master, len(canonical), output_dir, thresholds)
    run_manifest.update({
        "status": (
            "complete"
            if args.mode == "full" and len(eligible) == 4093 and not tool_failures
            else "partial" if args.mode == "full"
            else "smoke_complete" if not tool_failures
            else "smoke_partial"
        ),
        "finished_at_utc": utc_now(),
        "processed_accessions": len(eligible_accessions),
        "master_table_rows": len(master),
        "master_denominator": len(canonical),
        "qc_summary_sha256": sha256_file(output_dir / "qc_summary.json"),
        "tool_failures": tool_failures,
        "output_sha256": {
            filename: sha256_file(output_dir / filename)
            for filename in (
                "input_integrity.csv", "assembly_metrics.csv",
                "checkm2_results.csv", "taxonomy_results.csv",
                "genome_qc_master.csv", "qc_summary.json",
                "threshold_sensitivity.csv", "failed_accessions.csv",
                "uncertain_accessions.csv",
            )
            if (output_dir / filename).is_file()
        },
    })
    atomic_json(run_manifest_path, run_manifest)
    summary["run_status"] = run_manifest["status"]
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("smoke", "full"), default="smoke")
    parser.add_argument("--smoke-count", type=int, default=3)
    parser.add_argument("--accessions-file", default=str(
        ROOT / "results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv"
    ))
    parser.add_argument("--accession-column", default="assembly_accession")
    parser.add_argument("--input-integrity", required=True)
    parser.add_argument("--preflight-report", required=True)
    parser.add_argument("--checkm2-database", required=True)
    parser.add_argument("--checkm2-database-metadata")
    parser.add_argument("--reference-manifest", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--temp-dir", default="/content/candidate-a-genome-qc-tmp")
    parser.add_argument("--chunk-size", type=int, default=25)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--local-reserve-bytes", type=int, default=2_000_000_000)
    parser.add_argument("--minimum-drive-free-bytes", type=int, default=1_000_000_000)
    parser.add_argument("--thresholds-json")
    parser.add_argument("--completeness-pass", type=float, default=95.0)
    parser.add_argument("--contamination-pass", type=float, default=5.0)
    parser.add_argument("--completeness-fail-below", type=float, default=90.0)
    parser.add_argument("--contamination-fail-above", type=float, default=10.0)
    parser.add_argument("--minimum-assembly-length", type=int)
    parser.add_argument("--maximum-assembly-length", type=int)
    parser.add_argument("--maximum-contigs", type=int)
    parser.add_argument("--taxonomy-ani", type=float, default=95.0)
    parser.add_argument("--taxonomy-min-query-fraction", type=float, default=0.65)
    args = parser.parse_args(argv)
    if args.chunk_size < 1 or args.threads < 1 or args.smoke_count < 1:
        parser.error("chunk-size, threads, and smoke-count must be positive")
    summary = run_pipeline(args)
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0 if summary.get("run_status") in {"complete", "smoke_complete"} else 1


if __name__ == "__main__":
    raise SystemExit(main())
