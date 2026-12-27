#!/usr/bin/env python3
"""Reconcile Candidate A retrieval files and validate gzip/FASTA integrity."""

import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
import os
import importlib.metadata
import re
import shutil
import subprocess
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
ACCESSION_RE = re.compile(r"^(GCA_[0-9]+\.[0-9]+)\.fasta\.gz$")
RESULT_FIELDS = [
    "accession", "retrieval_status", "input_integrity_status", "fasta_path",
    "duplicate_paths", "recorded_file_size", "observed_file_size",
    "recorded_file_sha256", "observed_file_sha256", "recorded_fasta_sha256",
    "fasta_sha256", "compressed_size_match", "compressed_sha256_match",
    "sequence_sha256_match", "verification_outcome", "fasta_uncompressed_bytes",
    "contigs", "total_bases", "n50", "l50", "gc_percent", "error",
]
VERIFIED_INPUT_STATUSES = {
    "integrity_verified",
    "compressed_mismatch_sequence_verified",
}


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_csv(path):
    with Path(path).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames:
            raise ValueError(f"CSV has no header: {path}")
        return reader.fieldnames, list(reader)


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_fasta(data):
    try:
        text = data.decode("ascii")
    except UnicodeDecodeError as error:
        raise ValueError("FASTA is not ASCII") from error
    lengths = []
    current = 0
    has_header = False
    gc_count = 0
    canonical_count = 0
    for line_number, raw in enumerate(text.splitlines(), start=1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if len(line) == 1:
                raise ValueError(f"empty FASTA header on line {line_number}")
            if has_header:
                if current == 0:
                    raise ValueError("FASTA contains a header with an empty sequence")
                lengths.append(current)
            has_header = True
            current = 0
            continue
        if not has_header:
            raise ValueError(f"sequence before FASTA header on line {line_number}")
        sequence = "".join(line.split()).upper()
        if not sequence or any(base not in "ABCDEFGHIJKLMNOPQRSTUVWXYZ*.-" for base in sequence):
            raise ValueError(f"invalid FASTA sequence on line {line_number}")
        current += len(sequence)
        gc_count += sequence.count("G") + sequence.count("C")
        canonical_count += sum(sequence.count(base) for base in "ACGT")
    if not has_header:
        raise ValueError("no FASTA records found")
    if current == 0:
        raise ValueError("FASTA contains a header with an empty sequence")
    lengths.append(current)
    total = sum(lengths)
    cumulative = 0
    l50 = 0
    n50 = 0
    for index, length in enumerate(sorted(lengths, reverse=True), start=1):
        cumulative += length
        if cumulative >= (total + 1) // 2:
            n50 = length
            l50 = index
            break
    return {
        "contigs": len(lengths),
        "total_bases": total,
        "n50": n50,
        "l50": l50,
        "gc_percent": round(100 * gc_count / canonical_count, 6)
        if canonical_count
        else "",
    }


def load_retrieval_records(
    retrieval_root, baseline_results, baseline_inventory, baseline_attempts=None
):
    statuses = {}
    inventories = {}
    status_sources = defaultdict(set)
    status_counts = defaultdict(int)
    baseline_inventory_counts = defaultdict(int)
    bulk_status_rows = {}
    bulk_attempt_bytes_by_accession = defaultdict(int)
    bulk_attempt_rows_by_accession = defaultdict(list)
    baseline_accession_bytes = 0
    baseline_attempt_bytes = 0
    if baseline_results and Path(baseline_results).is_file():
        _, rows = read_csv(baseline_results)
        for row in rows:
            accession = row.get("accession", "").strip()
            if accession:
                baseline_accession_bytes += int(row.get("downloaded_bytes") or 0)
                status_sources[accession].add(str(Path(baseline_results).resolve()))
                status_counts[accession] += 1
                inventories.setdefault(accession, {})["fasta_sha256"] = row.get("fasta_sha256", "")
                statuses[accession] = (
                    "retrieved" if row.get("outcome") == "retrieved"
                    else f"failed:{row.get('outcome') or 'unknown'}"
                )
    if baseline_inventory and Path(baseline_inventory).is_file():
        _, rows = read_csv(baseline_inventory)
        for row in rows:
            match = ACCESSION_RE.fullmatch((row.get("filename") or "").strip())
            if match:
                baseline_inventory_counts[match.group(1)] += 1
                inventories.setdefault(match.group(1), {}).update({
                    "size": row.get("byte_size", ""),
                    "sha256": row.get("sha256", ""),
                })
    if baseline_attempts and Path(baseline_attempts).is_file():
        _, rows = read_csv(baseline_attempts)
        baseline_attempt_bytes = sum(int(row.get("downloaded_bytes") or 0) for row in rows)

    root = Path(retrieval_root) if retrieval_root else None
    bulk_accession_bytes = 0
    bulk_attempt_bytes = 0
    bulk_attempt_rows = 0
    manifest_byte_totals = []
    if root and root.is_dir():
        for path in sorted(root.glob("remaining-chunk-*/chunk-*/accession_status.csv")):
            _, rows = read_csv(path)
            for row in rows:
                accession = (row.get("accession") or "").strip()
                if not accession:
                    continue
                status_sources[accession].add(str(path.resolve()))
                status_counts[accession] += 1
                bulk_accession_bytes += int(row.get("downloaded_bytes") or 0)
                bulk_status_rows[accession] = row
                status = row.get("status", "")
                statuses[accession] = (
                    "retrieved" if status == "retrieved"
                    else f"failed:{status}" if status in {"failed", "tool_execution_fail"}
                    else status or "unrecorded"
                )
                if row.get("retained_bytes") and row.get("retained_sha256"):
                    inventories.setdefault(accession, {}).update({
                        "size": row["retained_bytes"],
                        "sha256": row["retained_sha256"],
                        "fasta_sha256": row.get("fasta_sha256", ""),
                    })
        for path in sorted(root.glob("remaining-chunk-*/chunk-*/endpoint_attempts.csv")):
            _, rows = read_csv(path)
            bulk_attempt_rows += len(rows)
            for row in rows:
                accession = (row.get("accession") or "").strip()
                amount = int(row.get("downloaded_bytes") or 0)
                bulk_attempt_bytes += amount
                if accession:
                    bulk_attempt_bytes_by_accession[accession] += amount
                    bulk_attempt_rows_by_accession[accession].append(row)
        for path in sorted(root.glob("remaining-chunk-*/run_manifest.json")):
            try:
                manifest = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                continue
            value = manifest.get("downloaded_payload_bytes_all_runs")
            if value is not None:
                manifest_byte_totals.append({
                    "path": str(path),
                    "bytes": int(value),
                })
    manifest_total = (
        manifest_byte_totals[0]["bytes"]
        if len(manifest_byte_totals) == 1
        else None
    )
    accession_sum = baseline_accession_bytes + bulk_accession_bytes
    recovered_records = []
    recovered_attempt_bytes = 0
    recovery_rows_match = True
    for accession, status_row in bulk_status_rows.items():
        if status_row.get("source_endpoint") != "recovered_existing_file":
            continue
        matching_attempts = [
            row for row in bulk_attempt_rows_by_accession.get(accession, [])
            if row.get("outcome") == "retrieved"
            and row.get("http_status") == "200"
            and row.get("fasta_sha256")
            and row.get("fasta_sha256") == status_row.get("fasta_sha256")
        ]
        if not matching_attempts:
            recovery_rows_match = False
            continue
        amount = sum(int(row.get("downloaded_bytes") or 0) for row in matching_attempts)
        recovered_attempt_bytes += amount
        recovered_records.append({
            "accession": accession,
            "status_bytes": int(status_row.get("downloaded_bytes") or 0),
            "matching_successful_attempt_bytes": amount,
        })
    attempt_status_delta = bulk_attempt_bytes - bulk_accession_bytes
    scope_difference = (
        manifest_total - accession_sum if manifest_total is not None else None
    )
    accounting_methodology_reconciled = bool(
        manifest_total is not None
        and manifest_total == bulk_attempt_bytes
        and baseline_attempt_bytes == baseline_accession_bytes
        and recovery_rows_match
        and attempt_status_delta == recovered_attempt_bytes
        and scope_difference == recovered_attempt_bytes - baseline_accession_bytes
    )
    duplicate_records = sorted(
        accession for accession, sources in status_sources.items()
        if len(sources) > 1 or status_counts[accession] > 1
    )
    return statuses, inventories, {
        "duplicate_accession_status_records": duplicate_records,
        "duplicate_batch_1_inventory_records": sorted(
            accession for accession, count in baseline_inventory_counts.items()
            if count > 1
        ),
        "batch_1_accession_result_downloaded_bytes": baseline_accession_bytes,
        "batch_1_endpoint_attempt_downloaded_bytes": baseline_attempt_bytes,
        "remaining_accession_status_downloaded_bytes": bulk_accession_bytes,
        "remaining_endpoint_attempt_downloaded_bytes": bulk_attempt_bytes,
        "remaining_endpoint_attempt_rows": bulk_attempt_rows,
        "remaining_recovered_existing_file_records": recovered_records,
        "remaining_attempt_minus_status_bytes": attempt_status_delta,
        "remaining_recovered_attempt_bytes": recovered_attempt_bytes,
        "accession_csv_equivalent_sum": baseline_accession_bytes + bulk_accession_bytes,
        "bulk_run_manifest_totals": manifest_byte_totals,
        "bulk_run_manifest_total_is_ambiguous": len(manifest_byte_totals) > 1,
        "observed_bulk_run_manifest_payload_bytes": manifest_total,
        "observed_accession_status_bytes_including_batch_1": accession_sum,
        "observed_manifest_minus_accession_sum_bytes": scope_difference,
        "accounting_methodology_reconciled": accounting_methodology_reconciled,
        "accounting_methodology": (
            "The bulk run manifest sums remaining-accession endpoint-attempt "
            "payload bytes; the combined accession CSV total includes Batch 1 "
            "and one final status row per remaining accession. A recovered "
            "existing FASTA has zero bytes in its final status row, while its "
            "matching earlier successful HTTP 200 attempt remains in the "
            "attempt sum. These scopes explain the reported difference."
            if accounting_methodology_reconciled else ""
        ),
        "reported_user_manifest_bytes": 6295857639,
        "reported_user_accession_csv_bytes": 6332130705,
        "reported_user_discrepancy_bytes": 36273066,
        "reported_user_totals_are_not_reconciled_by_assertion": True,
    }


def discover_fastas(fasta_root):
    found = defaultdict(list)
    unexpected = []
    for path in Path(fasta_root).rglob("*.fasta.gz"):
        match = ACCESSION_RE.fullmatch(path.name)
        if match:
            found[match.group(1)].append(path.resolve())
        else:
            unexpected.append(str(path))
    return found, unexpected


def inspect_accession(accession, paths, retrieval_status, inventory):
    row = {field: "" for field in RESULT_FIELDS}
    row.update({
        "accession": accession,
        "retrieval_status": retrieval_status,
        "duplicate_paths": ";".join(str(path) for path in paths),
        "recorded_file_size": inventory.get("size", ""),
        "recorded_file_sha256": inventory.get("sha256", ""),
        "recorded_fasta_sha256": inventory.get("fasta_sha256", ""),
    })
    if len(paths) > 1:
        row.update({
            "input_integrity_status": "duplicate",
            "verification_outcome": "duplicate_file",
            "error": f"found {len(paths)} files for accession; none selected",
        })
        return row
    if not paths:
        row["input_integrity_status"] = (
            "failed" if retrieval_status.startswith("failed:") else "missing"
        )
        row["verification_outcome"] = "missing_file"
        row["error"] = "no retained FASTA file found"
        return row
    path = paths[0]
    row["fasta_path"] = str(path)
    try:
        row["observed_file_size"] = path.stat().st_size
        row["observed_file_sha256"] = sha256_file(path)
        with gzip.open(path, "rb") as stream:
            fasta = stream.read()
        metrics = parse_fasta(fasta)
        row["fasta_sha256"] = hashlib.sha256(fasta).hexdigest()
        row["fasta_uncompressed_bytes"] = len(fasta)
        row.update(metrics)
        recorded_size = inventory.get("size")
        recorded_hash = inventory.get("sha256")
        recorded_fasta_hash = inventory.get("fasta_sha256")
        compressed_size_match = (
            int(recorded_size) == row["observed_file_size"]
            if recorded_size not in (None, "") else None
        )
        compressed_sha256_match = (
            recorded_hash.lower() == row["observed_file_sha256"].lower()
            if recorded_hash else None
        )
        sequence_sha256_match = (
            recorded_fasta_hash.lower() == row["fasta_sha256"].lower()
            if recorded_fasta_hash else None
        )
        row.update({
            "compressed_size_match": compressed_size_match,
            "compressed_sha256_match": compressed_sha256_match,
            "sequence_sha256_match": sequence_sha256_match,
        })

        if recorded_fasta_hash and not sequence_sha256_match:
            row["verification_outcome"] = "sequence_sha256_mismatch"
            row["input_integrity_status"] = "invalid"
            row["error"] = "uncompressed FASTA SHA-256 differs from retrieval record"
            return row
        if not recorded_fasta_hash:
            row["verification_outcome"] = "expected_sequence_sha256_missing"
            row["input_integrity_status"] = "unverified"
            row["error"] = "no independently recorded uncompressed FASTA SHA-256"
            return row
        compressed_metadata_complete = (
            recorded_size not in (None, "") and bool(recorded_hash)
        )
        compressed_matches = (
            compressed_metadata_complete
            and compressed_size_match
            and compressed_sha256_match
        )
        if compressed_metadata_complete and not compressed_matches:
            row["verification_outcome"] = "compressed_mismatch_sequence_verified"
        elif compressed_matches:
            row["verification_outcome"] = "compressed_and_sequence_verified"
        else:
            row["verification_outcome"] = "compressed_metadata_incomplete_sequence_verified"

        if retrieval_status.startswith("failed:"):
            row["input_integrity_status"] = "unverified"
            row["error"] = "sequence verified but retrieval log records failure"
        elif retrieval_status != "retrieved":
            row["input_integrity_status"] = "unverified"
            row["error"] = "sequence verified but successful retrieval record is missing"
        elif not compressed_metadata_complete:
            row["input_integrity_status"] = "unverified"
            row["error"] = "sequence verified but compressed-file inventory metadata is incomplete"
        elif compressed_matches:
            row["input_integrity_status"] = "integrity_verified"
        else:
            row["input_integrity_status"] = "compressed_mismatch_sequence_verified"
    except (OSError, EOFError, ValueError, gzip.BadGzipFile) as error:
        row["input_integrity_status"] = "invalid"
        if not row["verification_outcome"]:
            row["verification_outcome"] = "gzip_or_fasta_validation_failed"
        row["error"] = str(error)
    return row


def retrieval_gate_passes(
    expected_accessions,
    retrieved_successes,
    files_found,
    duplicate_file_accessions,
    input_integrity_counts,
    duplicate_status_records,
    duplicate_inventory_records,
    unexpected_fastas,
    unlisted_fastas,
    unlisted_retrieval_logs,
    accounting_resolved,
):
    verified_inputs = sum(
        input_integrity_counts.get(status, 0)
        for status in VERIFIED_INPUT_STATUSES
    )
    return (
        expected_accessions == 4093
        and retrieved_successes == expected_accessions
        and files_found == expected_accessions
        and duplicate_file_accessions == 0
        and not duplicate_status_records
        and not duplicate_inventory_records
        and verified_inputs == expected_accessions
        and not unexpected_fastas
        and not unlisted_fastas
        and not unlisted_retrieval_logs
        and accounting_resolved
    )


def tool_info(command, version_args):
    resolved = shutil.which(command)
    if not resolved:
        return {"available": False, "path": "", "version": ""}
    try:
        completed = subprocess.run(
            [resolved, *version_args],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        version_text = (completed.stdout or completed.stderr).strip()
        if completed.returncode != 0 and command == "checkm2":
            for package in ("CheckM2", "checkm2"):
                try:
                    version_text = importlib.metadata.version(package)
                    break
                except importlib.metadata.PackageNotFoundError:
                    continue
        version = version_text.splitlines()
        return {
            "available": True,
            "path": resolved,
            "version": version[0] if version else f"version_unreported_exit_{completed.returncode}",
        }
    except (OSError, subprocess.TimeoutExpired) as error:
        return {"available": True, "path": resolved, "version": f"version_check_failed: {error}"}


def directory_bytes(path):
    path = Path(path)
    if not path.exists():
        return None
    if path.is_file():
        return path.stat().st_size
    total = 0
    for entry in path.rglob("*"):
        if entry.is_file():
            try:
                total += entry.stat().st_size
            except OSError:
                continue
    return total


def inspect_reference_manifest(path):
    if not path:
        return {"provided": False, "valid": False, "references": [], "errors": ["not provided"]}
    fields, rows = read_csv(path)
    required = {"reference_id", "species", "source", "version", "sha256", "fasta_path"}
    errors = sorted(required - set(fields))
    references = []
    seen_reference_ids = set()
    if errors:
        return {"provided": True, "valid": False, "references": [], "errors": [f"missing columns: {errors}"]}
    for row in rows:
        reference_id = (row.get("reference_id") or "").strip()
        if not reference_id:
            errors.append("reference row has an empty reference_id")
        elif reference_id in seen_reference_ids:
            errors.append(f"{reference_id}: duplicate reference_id")
        seen_reference_ids.add(reference_id)
        for field in ("species", "source", "version", "sha256", "fasta_path"):
            if not (row.get(field) or "").strip():
                errors.append(f"{reference_id or 'unknown reference'}: {field} is empty")
        fasta_value = (row.get("fasta_path") or "").strip()
        if not fasta_value:
            continue
        fasta = Path(fasta_value)
        if not fasta.is_file():
            errors.append(f"{reference_id or 'unknown reference'}: reference file missing")
            continue
        actual = sha256_file(fasta)
        if actual.lower() != (row.get("sha256") or "").strip().lower():
            errors.append(f"{reference_id or 'unknown reference'}: SHA-256 mismatch")
        references.append({**row, "observed_sha256": actual, "bytes": fasta.stat().st_size})
    species = {(row.get("species") or "").strip().lower() for row in references}
    if not any("escherichia coli" in value for value in species):
        errors.append("reference set has no Escherichia coli reference")
    if not any("escherichia coli" not in value for value in species):
        errors.append("reference set has no non-E. coli comparator")
    return {
        "provided": True,
        "valid": bool(references) and not errors,
        "references": references,
        "errors": errors,
    }


def build_preflight(
    accessions_file,
    accession_column,
    fasta_root,
    retrieval_root,
    baseline_results,
    baseline_attempts,
    baseline_inventory,
    checkm2_database,
    reference_manifest,
    byte_accounting_review,
    output_dir,
    chunk_size,
):
    if chunk_size < 1:
        raise ValueError("chunk size must be at least one")
    _, accession_rows = read_csv(accessions_file)
    if not accession_rows or accession_column not in accession_rows[0]:
        raise ValueError(f"canonical manifest lacks accession column {accession_column!r}")
    accessions = [(row.get(accession_column) or "").strip() for row in accession_rows]
    if any(not accession for accession in accessions):
        raise ValueError("canonical accession manifest contains blank accession")
    if len(accessions) != len(set(accessions)):
        raise ValueError("canonical accession manifest contains duplicate accession")

    paths_by_accession, unexpected = discover_fastas(fasta_root)
    statuses, inventories, byte_accounting = load_retrieval_records(
        retrieval_root, baseline_results, baseline_inventory, baseline_attempts
    )
    rows = [
        inspect_accession(
            accession,
            paths_by_accession.get(accession, []),
            statuses.get(accession, "unrecorded"),
            inventories.get(accession, {}),
        )
        for accession in accessions
    ]
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    integrity_path = output_dir / "input_integrity.csv"
    # Each row above was re-read and revalidated, so current observations replace
    # any prior preflight row instead of preserving stale schema or evidence.
    current_by_accession = {row["accession"]: row for row in rows}
    for offset in range(0, len(rows), chunk_size):
        chunk = rows[offset : offset + chunk_size]
        for row in chunk:
            current_by_accession[row["accession"]] = row
        ordered = [current_by_accession[accession] for accession in accessions]
        atomic_csv(integrity_path, RESULT_FIELDS, ordered)

    counts = {}
    for row in rows:
        key = row["input_integrity_status"]
        counts[key] = counts.get(key, 0) + 1
    retrieved_count = sum(row["retrieval_status"] == "retrieved" for row in rows)
    dup_rows = sum(row["input_integrity_status"] == "duplicate" for row in rows)
    discovered_expected = sum(bool(paths_by_accession.get(accession)) for accession in accessions)
    unlisted_fastas = sorted(set(paths_by_accession) - set(accessions))

    tools = {
        "quast": tool_info("quast.py", ["--version"]),
        "checkm2": tool_info("checkm2", ["--version"]),
        "fastani": tool_info("fastANI", ["-v"]),
        "gtdbtk_optional": tool_info("gtdbtk", ["--version"]),
    }
    db_path = Path(checkm2_database) if checkm2_database else None
    db_size = directory_bytes(db_path) if db_path else None
    ref_status = inspect_reference_manifest(reference_manifest)
    review = None
    accounting_delta = byte_accounting["observed_manifest_minus_accession_sum_bytes"]
    if byte_accounting_review:
        review = json.loads(Path(byte_accounting_review).read_text(encoding="utf-8"))
        required_review = {
            "reviewed_by", "reviewed_at_utc", "explanation",
            "manifest_bytes", "accession_csv_bytes", "evidence_paths",
        }
        missing_review = required_review - set(review)
        if missing_review:
            raise ValueError(f"byte-accounting review missing fields: {sorted(missing_review)}")
        if (
            byte_accounting["observed_bulk_run_manifest_payload_bytes"] is None
            or int(review["manifest_bytes"])
            != byte_accounting["observed_bulk_run_manifest_payload_bytes"]
            or int(review["accession_csv_bytes"])
            != byte_accounting["observed_accession_status_bytes_including_batch_1"]
        ):
            raise ValueError("byte-accounting review values do not match observed source records")
        if not str(review["explanation"]).strip() or not review["evidence_paths"]:
            raise ValueError("byte-accounting review must document an explanation and evidence paths")
        missing_evidence = [
            str(path) for path in review["evidence_paths"]
            if not Path(path).is_file()
        ]
        if missing_evidence:
            raise ValueError(f"byte-accounting review evidence files are missing: {missing_evidence}")
    accounting_resolved = (
        byte_accounting["accounting_methodology_reconciled"]
        or review is not None
    )
    checkm2_db = {
        "path": str(db_path) if db_path else "",
        "exists": bool(db_path and db_path.exists()),
        "size_bytes": db_size,
    }
    drive_storage = None
    if Path(fasta_root).exists():
        try:
            usage = shutil.disk_usage(fasta_root)
            drive_storage = {
                "total_bytes": usage.total,
                "used_bytes": usage.used,
                "free_bytes": usage.free,
            }
        except OSError as error:
            drive_storage = {"error": str(error)}
    report = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "expected_accessions": len(accessions),
        "retrieval_logged_success": retrieved_count,
        "files_found_for_expected_accessions": discovered_expected,
        "input_integrity_counts": counts,
        "retrieval_byte_accounting": byte_accounting,
        "retrieval_byte_accounting_review": review,
        "retrieval_byte_accounting_resolved": accounting_resolved,
        "duplicate_accessions_with_multiple_files": dup_rows,
        "duplicate_accession_status_records": byte_accounting["duplicate_accession_status_records"],
        "duplicate_batch_1_inventory_records": byte_accounting["duplicate_batch_1_inventory_records"],
        "unexpected_fasta_files": unexpected,
        "unlisted_fasta_accessions": unlisted_fastas,
        "unlisted_retrieval_log_accessions": sorted(set(statuses) - set(accessions)),
        "canonical_accession_list_sha256": sha256_file(accessions_file),
        "retrieval_log_root": str(retrieval_root),
        "fasta_root": str(fasta_root),
        "checkm2_database": checkm2_db,
        "drive_storage_at_preflight": drive_storage,
        "reference_manifest": ref_status,
        "tools": tools,
        "tool_versions_are_environment_specific": True,
        "gtdbtk_is_optional": True,
        "qc_performed": False,
        "taxonomy_performed": False,
    }
    report["retrieval_complete_and_reconciled"] = retrieval_gate_passes(
        expected_accessions=len(accessions),
        retrieved_successes=retrieved_count,
        files_found=discovered_expected,
        duplicate_file_accessions=dup_rows,
        input_integrity_counts=counts,
        duplicate_status_records=byte_accounting["duplicate_accession_status_records"],
        duplicate_inventory_records=byte_accounting["duplicate_batch_1_inventory_records"],
        unexpected_fastas=unexpected,
        unlisted_fastas=unlisted_fastas,
        unlisted_retrieval_logs=report["unlisted_retrieval_log_accessions"],
        accounting_resolved=accounting_resolved,
    )
    atomic_json(output_dir / "preflight_report.json", report)
    return report


def atomic_csv(path, fields, rows):
    import tempfile

    path = Path(path)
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
    import tempfile

    path = Path(path)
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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accessions-file", default=str(
        ROOT / "results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv"
    ))
    parser.add_argument("--accession-column", default="assembly_accession")
    parser.add_argument("--fasta-root", required=True)
    parser.add_argument("--retrieval-root", required=True)
    parser.add_argument("--baseline-results", default=str(
        ROOT / "results/candidate_a_retrieval/batch-01/accession_results.csv"
    ))
    parser.add_argument("--baseline-attempts", default=str(
        ROOT / "results/candidate_a_retrieval/batch-01/endpoint_attempts.csv"
    ))
    parser.add_argument("--baseline-inventory", default=str(
        ROOT / "results/candidate_a_retrieval/batch-01/fasta_inventory.csv"
    ))
    parser.add_argument("--checkm2-database")
    parser.add_argument("--reference-manifest")
    parser.add_argument("--byte-accounting-review")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--chunk-size", type=int, default=100)
    args = parser.parse_args(argv)
    if args.chunk_size < 1:
        parser.error("--chunk-size must be positive")
    report = build_preflight(
        args.accessions_file, args.accession_column, args.fasta_root,
        args.retrieval_root, args.baseline_results, args.baseline_attempts,
        args.baseline_inventory, args.checkm2_database, args.reference_manifest,
        args.byte_accounting_review, args.output_dir,
        args.chunk_size,
    )
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if report["retrieval_complete_and_reconciled"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
