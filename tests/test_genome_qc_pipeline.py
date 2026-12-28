import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import pytest


ROOT = Path(__file__).resolve().parents[1]


def load_script(name, filename):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preflight = load_script("genome_qc_preflight", "08_genome_qc_preflight.py")
qc = load_script("run_genome_qc", "09_run_genome_qc.py")


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def gzip_fasta(path, fasta):
    with gzip.open(path, "wb") as stream:
        stream.write(fasta)


def test_valid_fasta_stats_include_n50_l50_gc_and_total_length():
    stats = preflight.parse_fasta(b">a\nGGGG\n>b\nCCCC\n>c\nAT\n")
    assert stats == {
        "contigs": 3,
        "total_bases": 10,
        "n50": 4,
        "l50": 2,
        "gc_percent": 80.0,
    }


@pytest.mark.parametrize("payload", [b"invalid gzip", gzip.compress(b"not fasta")])
def test_invalid_gzip_or_fasta_is_recorded_invalid(tmp_path, payload):
    path = tmp_path / "GCA_1.1.fasta.gz"
    path.write_bytes(payload)
    row = preflight.inspect_accession("GCA_1.1", [path], "retrieved", {})
    assert row["input_integrity_status"] == "invalid"
    assert row["error"]


def test_missing_fasta_and_duplicate_files_are_not_silently_selected(tmp_path):
    missing = preflight.inspect_accession("GCA_1.1", [], "retrieved", {})
    assert missing["input_integrity_status"] == "missing"
    first = tmp_path / "a" / "GCA_2.1.fasta.gz"
    second = tmp_path / "b" / "GCA_2.1.fasta.gz"
    first.parent.mkdir()
    second.parent.mkdir()
    row = preflight.inspect_accession("GCA_2.1", [first, second], "retrieved", {})
    assert row["input_integrity_status"] == "duplicate"
    assert not row["fasta_path"]


def test_checksum_mismatch_is_invalid_and_original_fastas_are_unchanged(tmp_path):
    path = tmp_path / "GCA_3.1.fasta.gz"
    gzip_fasta(path, b">contig\nACGT\n")
    original = path.read_bytes()
    row = preflight.inspect_accession(
        "GCA_3.1",
        [path],
        "retrieved",
        {
            "size": str(path.stat().st_size),
            "sha256": hashlib.sha256(original).hexdigest(),
            "fasta_sha256": "0" * 64,
        },
    )
    assert row["input_integrity_status"] == "invalid"
    assert row["verification_outcome"] == "sequence_sha256_mismatch"
    assert row["sequence_sha256_match"] is False
    assert path.read_bytes() == original


def test_compressed_file_and_sequence_checksums_match(tmp_path):
    path = tmp_path / "GCA_3.2.fasta.gz"
    fasta = b">contig\nACGT\n"
    gzip_fasta(path, fasta)
    observed_compressed_sha = hashlib.sha256(path.read_bytes()).hexdigest()
    observed_sequence_sha = hashlib.sha256(fasta).hexdigest()

    row = preflight.inspect_accession(
        "GCA_3.2",
        [path],
        "retrieved",
        {
            "size": str(path.stat().st_size),
            "sha256": observed_compressed_sha,
            "fasta_sha256": observed_sequence_sha,
        },
    )

    assert row["input_integrity_status"] == "integrity_verified"
    assert row["verification_outcome"] == "compressed_and_sequence_verified"
    assert int(row["recorded_file_size"]) == path.stat().st_size
    assert row["observed_file_size"] == path.stat().st_size
    assert row["recorded_file_sha256"] == observed_compressed_sha
    assert row["observed_file_sha256"] == observed_compressed_sha
    assert row["recorded_fasta_sha256"] == observed_sequence_sha
    assert row["fasta_sha256"] == observed_sequence_sha
    assert row["compressed_size_match"] is True
    assert row["compressed_sha256_match"] is True
    assert row["sequence_sha256_match"] is True


def test_compressed_mismatch_with_matching_sequence_hash_is_explicitly_verified(tmp_path):
    path = tmp_path / "GCA_3.3.fasta.gz"
    fasta = b">contig\n" + b"ACGT" * 100
    expected_compressed = gzip.compress(fasta, compresslevel=9, mtime=0)
    observed_compressed = expected_compressed + b"\x00"
    path.write_bytes(observed_compressed)
    expected_compressed_sha = hashlib.sha256(expected_compressed).hexdigest()
    observed_compressed_sha = hashlib.sha256(observed_compressed).hexdigest()
    expected_sequence_sha = hashlib.sha256(fasta).hexdigest()

    row = preflight.inspect_accession(
        "GCA_3.3",
        [path],
        "retrieved",
        {
            "size": str(len(expected_compressed)),
            "sha256": expected_compressed_sha,
            "fasta_sha256": expected_sequence_sha,
        },
    )

    assert row["input_integrity_status"] == "compressed_mismatch_sequence_verified"
    assert row["verification_outcome"] == "compressed_mismatch_sequence_verified"
    assert int(row["recorded_file_size"]) == len(expected_compressed)
    assert row["observed_file_size"] == len(observed_compressed)
    assert row["recorded_file_sha256"] == expected_compressed_sha
    assert row["observed_file_sha256"] == observed_compressed_sha
    assert row["recorded_fasta_sha256"] == expected_sequence_sha
    assert row["fasta_sha256"] == expected_sequence_sha
    assert row["compressed_size_match"] is False
    assert row["compressed_sha256_match"] is False
    assert row["sequence_sha256_match"] is True


def test_uncompressed_sequence_hash_mismatch_remains_invalid(tmp_path):
    path = tmp_path / "GCA_3.4.fasta.gz"
    fasta = b">contig\nACGT\n"
    gzip_fasta(path, fasta)
    row = preflight.inspect_accession(
        "GCA_3.4",
        [path],
        "retrieved",
        {
            "size": str(path.stat().st_size),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "fasta_sha256": hashlib.sha256(b">contig\nTGCA\n").hexdigest(),
        },
    )
    assert row["input_integrity_status"] == "invalid"
    assert row["verification_outcome"] == "sequence_sha256_mismatch"
    assert row["sequence_sha256_match"] is False


def test_sequence_verification_alone_does_not_pass_retrieval_completion_gate():
    counts = {"compressed_mismatch_sequence_verified": 4093}
    gate_args = {
        "expected_accessions": 4093,
        "retrieved_successes": 4093,
        "files_found": 4093,
        "duplicate_file_accessions": 0,
        "input_integrity_counts": counts,
        "duplicate_status_records": [],
        "duplicate_inventory_records": [],
        "unexpected_fastas": [],
        "unlisted_fastas": [],
        "unlisted_retrieval_logs": [],
        "accounting_resolved": True,
    }

    assert preflight.retrieval_gate_passes(**gate_args)
    assert not preflight.retrieval_gate_passes(
        **{**gate_args, "retrieved_successes": 4092}
    )
    assert not preflight.retrieval_gate_passes(
        **{**gate_args, "accounting_resolved": False}
    )


def test_unanchored_valid_fasta_is_not_marked_integrity_verified(tmp_path):
    path = tmp_path / "GCA_4.1.fasta.gz"
    gzip_fasta(path, b">contig\nACGT\n")
    row = preflight.inspect_accession("GCA_4.1", [path], "unrecorded", {})
    assert row["input_integrity_status"] == "unverified"
    assert row["observed_file_sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()


def test_duplicate_accessions_in_canonical_manifest_are_rejected(tmp_path):
    accessions = tmp_path / "accessions.csv"
    write_csv(
        accessions,
        ["assembly_accession"],
        [
            {"assembly_accession": "GCA_1.1"},
            {"assembly_accession": "GCA_1.1"},
        ],
    )
    with pytest.raises(ValueError, match="duplicate accession"):
        preflight.build_preflight(
            accessions, "assembly_accession", tmp_path, tmp_path,
            None, None, None, None, None, None, tmp_path / "out", 2,
        )


def test_missing_tool_detection_is_explicit(monkeypatch):
    monkeypatch.setattr(preflight.shutil, "which", lambda _command: None)
    assert preflight.tool_info("quast.py", ["--version"]) == {
        "available": False, "path": "", "version": ""
    }


def test_preflight_retains_missing_accessions_and_reported_byte_discrepancy(tmp_path, monkeypatch):
    accessions = tmp_path / "canonical.csv"
    write_csv(
        accessions,
        ["assembly_accession"],
        [
            {"assembly_accession": "GCA_1.1"},
            {"assembly_accession": "GCA_2.1"},
        ],
    )
    fasta_root = tmp_path / "fastas"
    fasta_root.mkdir()
    path = fasta_root / "GCA_1.1.fasta.gz"
    fasta = b">contig\nACGT\n"
    gzip_fasta(path, fasta)
    gzip_fasta(fasta_root / "GCA_9.1.fasta.gz", fasta)
    baseline_results = tmp_path / "baseline-results.csv"
    write_csv(
        baseline_results,
        ["accession", "outcome", "downloaded_bytes", "fasta_sha256"],
        [{
            "accession": "GCA_1.1",
            "outcome": "retrieved",
            "downloaded_bytes": "10",
            "fasta_sha256": hashlib.sha256(fasta).hexdigest(),
        }],
    )
    baseline_inventory = tmp_path / "baseline-inventory.csv"
    write_csv(
        baseline_inventory,
        ["filename", "byte_size", "sha256"],
        [{
            "filename": path.name,
            "byte_size": path.stat().st_size,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        }],
    )
    retrieval_root = tmp_path / "retrieval"
    retrieval_root.mkdir()
    run_root = retrieval_root / "remaining-chunk-100"
    run_root.mkdir()
    (run_root / "run_manifest.json").write_text(
        json.dumps({"downloaded_payload_bytes_all_runs": 10}),
        encoding="utf-8",
    )
    baseline_attempts = tmp_path / "baseline-attempts.csv"
    write_csv(baseline_attempts, ["accession", "downloaded_bytes"], [])
    monkeypatch.setattr(preflight.shutil, "which", lambda _command: None)
    output = tmp_path / "preflight"
    report = preflight.build_preflight(
        accessions, "assembly_accession", fasta_root, retrieval_root,
        baseline_results, baseline_attempts, baseline_inventory, None, None, None, output, 1,
    )
    rows = preflight.read_csv(output / "input_integrity.csv")[1]
    assert len(rows) == 2
    assert rows[0]["input_integrity_status"] == "integrity_verified"
    assert rows[0]["verification_outcome"] == "compressed_and_sequence_verified"
    assert rows[0]["recorded_fasta_sha256"] == rows[0]["fasta_sha256"]
    assert rows[1]["input_integrity_status"] == "missing"
    assert not report["retrieval_complete_and_reconciled"]
    assert report["unlisted_fasta_accessions"] == ["GCA_9.1"]
    assert report["retrieval_byte_accounting"]["reported_user_discrepancy_bytes"] == 36273066
    assert report["retrieval_byte_accounting"]["observed_manifest_minus_accession_sum_bytes"] == 0
    assert not report["retrieval_byte_accounting_resolved"]


def test_byte_totals_reconcile_manifest_attempts_and_final_accession_rows(tmp_path):
    baseline = tmp_path / "baseline"
    retrieval_root = tmp_path / "retrieval"
    chunk = retrieval_root / "remaining-chunk-100" / "chunk-001"
    chunk.mkdir(parents=True)
    baseline.mkdir()
    write_csv(
        baseline / "results.csv",
        ["accession", "outcome", "downloaded_bytes", "fasta_sha256"],
        [{"accession": "GCA_1.1", "outcome": "retrieved", "downloaded_bytes": "40", "fasta_sha256": "a" * 64}],
    )
    write_csv(
        baseline / "attempts.csv",
        ["accession", "downloaded_bytes"],
        [{"accession": "GCA_1.1", "downloaded_bytes": "40"}],
    )
    write_csv(
        chunk / "accession_status.csv",
        [
            "accession", "status", "source_endpoint", "downloaded_bytes",
            "retained_bytes", "retained_sha256", "fasta_sha256",
        ],
        [
            {
                "accession": "GCA_2.1", "status": "retrieved",
                "source_endpoint": "NCBI", "downloaded_bytes": "100",
                "retained_bytes": "100", "retained_sha256": "b" * 64,
                "fasta_sha256": "b" * 64,
            },
            {
                "accession": "GCA_3.1", "status": "retrieved",
                "source_endpoint": "recovered_existing_file", "downloaded_bytes": "0",
                "retained_bytes": "100", "retained_sha256": "c" * 64,
                "fasta_sha256": "c" * 64,
            },
        ],
    )
    write_csv(
        chunk / "endpoint_attempts.csv",
        ["accession", "downloaded_bytes", "outcome", "http_status", "fasta_sha256"],
        [
            {"accession": "GCA_2.1", "downloaded_bytes": "100", "outcome": "retrieved", "http_status": "200", "fasta_sha256": "b" * 64},
            {"accession": "GCA_3.1", "downloaded_bytes": "30", "outcome": "retrieved", "http_status": "200", "fasta_sha256": "c" * 64},
        ],
    )
    (chunk.parent / "run_manifest.json").write_text(
        json.dumps({"downloaded_payload_bytes_all_runs": 130}),
        encoding="utf-8",
    )
    _, _, accounting = preflight.load_retrieval_records(
        retrieval_root, baseline / "results.csv", None, baseline / "attempts.csv"
    )
    assert accounting["accounting_methodology_reconciled"]
    assert accounting["batch_1_accession_result_downloaded_bytes"] == 40
    assert accounting["remaining_accession_status_downloaded_bytes"] == 100
    assert accounting["remaining_endpoint_attempt_downloaded_bytes"] == 130
    assert accounting["observed_manifest_minus_accession_sum_bytes"] == -10
    assert accounting["remaining_recovered_existing_file_records"] == [{
        "accession": "GCA_3.1",
        "status_bytes": 0,
        "matching_successful_attempt_bytes": 30,
    }]


def test_duplicate_retrieval_status_records_are_reported(tmp_path):
    retrieval = tmp_path / "retrieval"
    for chunk in ("chunk-001", "chunk-002"):
        directory = retrieval / "remaining-chunk-100" / chunk
        directory.mkdir(parents=True)
        write_csv(
            directory / "accession_status.csv",
            ["accession", "status", "downloaded_bytes"],
            [{"accession": "GCA_1.1", "status": "retrieved", "downloaded_bytes": "0"}],
        )
    _, _, accounting = preflight.load_retrieval_records(retrieval, None, None)
    assert accounting["duplicate_accession_status_records"] == ["GCA_1.1"]


def test_duplicate_batch_one_inventory_rows_are_reported(tmp_path):
    inventory = tmp_path / "inventory.csv"
    row = {
        "filename": "GCA_1.1.fasta.gz",
        "byte_size": "10",
        "sha256": "a" * 64,
    }
    write_csv(inventory, list(row), [row, row])
    _, _, accounting = preflight.load_retrieval_records(None, None, inventory)
    assert accounting["duplicate_batch_1_inventory_records"] == ["GCA_1.1"]


def test_uncompressed_fasta_checksum_mismatch_is_invalid(tmp_path):
    path = tmp_path / "GCA_5.1.fasta.gz"
    gzip_fasta(path, b">contig\nACGT\n")
    row = preflight.inspect_accession(
        "GCA_5.1", [path], "retrieved",
        {
            "size": str(path.stat().st_size),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "fasta_sha256": "0" * 64,
        },
    )
    assert row["input_integrity_status"] == "invalid"
    assert "uncompressed FASTA SHA-256" in row["error"]


def test_threshold_json_is_loaded_without_approving_values(tmp_path):
    path = tmp_path / "thresholds.json"
    path.write_text(
        json.dumps({"status": "proposed", "completeness_pass": 97}),
        encoding="utf-8",
    )
    loaded = qc.thresholds_from_args(SimpleNamespace(
        completeness_pass=95,
        contamination_pass=5,
        completeness_fail_below=90,
        contamination_fail_above=10,
        minimum_assembly_length=None,
        maximum_assembly_length=None,
        maximum_contigs=None,
        taxonomy_ani=95,
        taxonomy_min_query_fraction=0.65,
        thresholds_json=path,
    ))
    assert loaded["completeness_pass"] == 97
    assert loaded["status"] == "proposed_operational_candidates_not_researcher_approved"


def test_invalid_threshold_configuration_is_rejected(tmp_path):
    path = tmp_path / "thresholds.json"
    path.write_text(json.dumps({"taxonomy_min_query_fraction": 1.5}), encoding="utf-8")
    args = SimpleNamespace(
        completeness_pass=95,
        contamination_pass=5,
        completeness_fail_below=90,
        contamination_fail_above=10,
        minimum_assembly_length=None,
        maximum_assembly_length=None,
        maximum_contigs=None,
        taxonomy_ani=95,
        taxonomy_min_query_fraction=0.65,
        thresholds_json=path,
    )
    with pytest.raises(ValueError, match="taxonomy_min_query_fraction"):
        qc.thresholds_from_args(args)


def test_threshold_classification_keeps_borderline_as_uncertain():
    thresholds = {
        "completeness_pass": 95,
        "contamination_pass": 5,
        "completeness_fail_below": 90,
        "contamination_fail_above": 10,
        "minimum_assembly_length": None,
        "maximum_assembly_length": None,
        "maximum_contigs": None,
    }
    quast_result = {"status": "complete", "total_length": "5,000,000", "contigs": "100"}
    assert qc.classify_qc(
        "integrity_verified", quast_result,
        {"status": "complete", "completeness": 92, "contamination": 3},
        {"taxonomy_status": "taxonomy_unresolved"}, thresholds,
    ) == "qc_uncertain"
    assert qc.classify_qc(
        "integrity_verified", quast_result,
        {"status": "complete", "completeness": 99, "contamination": 1},
        {"taxonomy_status": "taxonomy_unresolved"}, thresholds,
    ) == "qc_pass_candidate"


def test_taxonomy_without_fastani_hit_stays_unresolved(tmp_path):
    references = [{
        "reference_id": "ref",
        "species": "Escherichia coli",
        "source": "RefSeq",
        "version": "release",
        "sha256": "x",
        "fasta_path": str(tmp_path / "ref.fna"),
        "resolved_path": str(tmp_path / "ref.fna"),
    }]
    result = qc.parse_fastani_output(
        tmp_path / "no_hits.tsv", ["GCA_1.1"], references,
        95, 0.65, "FastANI test", "manifest-hash",
    )
    assert result["GCA_1.1"]["taxonomy_status"] == "taxonomy_unresolved"
    assert result["GCA_1.1"]["execution_status"] == "complete"


def test_reference_checksum_mismatch_blocks_taxonomy(tmp_path):
    reference = tmp_path / "ref.fna"
    reference.write_text(">ref\nACGT\n", encoding="ascii")
    manifest = tmp_path / "references.csv"
    write_csv(
        manifest,
        ["reference_id", "species", "source", "version", "sha256", "fasta_path"],
        [{
            "reference_id": "ref",
            "species": "Escherichia coli",
            "source": "RefSeq",
            "version": "release",
            "sha256": "0" * 64,
            "fasta_path": str(reference),
        }],
    )
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        qc.verify_reference_manifest(manifest)


def test_duplicate_taxonomy_reference_ids_are_rejected(tmp_path):
    refs = []
    for index, species in enumerate(("Escherichia coli", "Escherichia albertii")):
        fasta = tmp_path / f"ref-{index}.fna"
        fasta.write_text(f">ref{index}\nACGT\n", encoding="ascii")
        refs.append({
            "reference_id": "duplicate",
            "species": species,
            "source": "test",
            "version": "test",
            "sha256": hashlib.sha256(fasta.read_bytes()).hexdigest(),
            "fasta_path": str(fasta),
        })
    manifest = tmp_path / "references.csv"
    write_csv(manifest, list(refs[0]), refs)
    with pytest.raises(ValueError, match="IDs must be nonempty and unique"):
        qc.verify_reference_manifest(manifest)


def test_taxonomy_tool_failures_are_counted_separately_from_qc(tmp_path):
    row = {
        "accession": "GCA_1.1",
        "input_integrity_status": "compressed_mismatch_sequence_verified",
        "retrieval_status": "retrieved",
        "quast_status": "complete",
        "checkm2_status": "complete",
        "taxonomy_execution_status": "failed",
        "taxonomy_status": "taxonomy_unresolved",
        "qc_classification": "qc_pass_candidate",
    }
    summary = qc.summarize(
        [row], 1, tmp_path,
        {"status": "proposed", "threshold_sensitivity_completeness": [],
         "threshold_sensitivity_contamination": []},
    )
    assert summary["tool_execution_failures"] == 1
    assert summary["taxonomy_tool_execution_failures"] == 1
    assert summary["compressed_mismatch_sequence_verified"] == 1


def test_nonempty_output_without_run_manifest_is_not_reused(tmp_path):
    output = tmp_path / "qc-output"
    output.mkdir()
    (output / "assembly_metrics.csv").write_text("stale\n", encoding="utf-8")
    with pytest.raises(ValueError, match="nonempty but has no run manifest"):
        qc.ensure_output_directory_reusable(output, output / "qc_run_manifest.json")


def make_tool_inputs(tmp_path):
    accession = "GCA_10.1"
    fasta_path = tmp_path / f"{accession}.fasta.gz"
    gzip_fasta(fasta_path, b">contig\nACGTACGT\n")
    reference_path = tmp_path / "reference.fna"
    reference_path.write_text(">reference\nACGTACGT\n", encoding="ascii")
    comparator_path = tmp_path / "comparator.fna"
    comparator_path.write_text(">comparator\nACGTACGT\n", encoding="ascii")
    reference_manifest = tmp_path / "refs.csv"
    write_csv(
        reference_manifest,
        ["reference_id", "species", "source", "version", "sha256", "fasta_path"],
        [{
            "reference_id": "ref1",
            "species": "Escherichia coli",
            "source": "RefSeq",
            "version": "test fixture",
            "sha256": hashlib.sha256(reference_path.read_bytes()).hexdigest(),
            "fasta_path": str(reference_path),
        }, {
            "reference_id": "ref2",
            "species": "Escherichia albertii",
            "source": "RefSeq",
            "version": "test fixture",
            "sha256": hashlib.sha256(comparator_path.read_bytes()).hexdigest(),
            "fasta_path": str(comparator_path),
        }],
    )
    database = tmp_path / "checkm2.dmnd"
    database.write_bytes(b"synthetic-database")
    row = {
        "accession": accession,
        "input_integrity_status": "integrity_verified",
        "fasta_path": str(fasta_path),
        "fasta_uncompressed_bytes": "16",
    }
    thresholds = {
        "completeness_pass": 95,
        "contamination_pass": 5,
        "completeness_fail_below": 90,
        "contamination_fail_above": 10,
        "minimum_assembly_length": None,
        "maximum_assembly_length": None,
        "maximum_contigs": None,
        "taxonomy_ani": 95,
        "taxonomy_min_query_fraction": 0.65,
        "status": "test",
    }
    args = SimpleNamespace(local_reserve_bytes=0, minimum_drive_free_bytes=0)
    return accession, row, reference_manifest, database, thresholds, args


@pytest.mark.parametrize(
    "input_status",
    ["integrity_verified", "compressed_mismatch_sequence_verified"],
)
def test_completed_qc_chunk_resumes_without_rerunning_tools(tmp_path, monkeypatch, input_status):
    accession, row, references, database, thresholds, args = make_tool_inputs(tmp_path)
    row["input_integrity_status"] = input_status
    calls = []

    def fake_run_tool(command, cwd=None):
        calls.append(command[0])
        if command[0] == "quast.py":
            output = Path(command[command.index("-o") + 1])
            output.mkdir()
            (output / "report.tsv").write_text(
                f"Assembly\t{accession}.fasta\n"
                "# contigs\t1\nTotal length\t8\nLargest contig\t8\n"
                "N50\t8\nL50\t1\nGC (%)\t50\n",
                encoding="utf-8",
            )
        elif command[0] == "checkm2":
            assert "-x" in command
            assert command[command.index("-x") + 1] == "fna"
            checkm_input = Path(command[command.index("--input") + 1])
            assert all(path.suffix == ".fna" for path in checkm_input.iterdir())
            output = Path(command[command.index("--output-directory") + 1])
            output.mkdir()
            (output / "quality_report.tsv").write_text(
                "Name\tCompleteness\tContamination\n"
                f"{accession}.fasta\t99\t1\n",
                encoding="utf-8",
            )
        else:
            output = Path(command[command.index("-o") + 1])
            queries = Path(command[command.index("--ql") + 1]).read_text().splitlines()
            refs = Path(command[command.index("--rl") + 1]).read_text().splitlines()
            output.write_text(
                "".join(f"{query}\t{refs[0]}\t99.5\t1\t1\n" for query in queries),
                encoding="utf-8",
            )
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(qc, "run_tool", fake_run_tool)
    monkeypatch.setattr(qc, "version", lambda command, _args: f"{command} test-version")
    monkeypatch.setattr(qc.shutil, "which", lambda command: command)
    out = tmp_path / "qc-output"
    values = qc.run_chunk(
        1, [row], out, tmp_path / "temp", database, references, 1, thresholds, args
    )
    assert all(values[index] for index in range(3))
    assert len(calls) == 3
    qc.run_chunk(
        1, [row], out, tmp_path / "temp", database, references, 1, thresholds, args
    )
    assert len(calls) == 3


def test_local_storage_preflight_stops_before_tool_execution(tmp_path, monkeypatch):
    accession, row, references, database, thresholds, args = make_tool_inputs(tmp_path)
    monkeypatch.setattr(qc.shutil, "disk_usage", lambda _path: SimpleNamespace(free=0))
    calls = []
    monkeypatch.setattr(qc, "run_tool", lambda *_args, **_kwargs: calls.append(True))
    with pytest.raises(OSError, match="temporary storage insufficient"):
        qc.run_chunk(
            1, [row], tmp_path / "qc", tmp_path / "temp", database,
            references, 1, thresholds, args,
        )
    assert not calls


def test_drive_storage_preflight_stops_before_tool_execution(tmp_path, monkeypatch):
    accession, row, references, database, thresholds, args = make_tool_inputs(tmp_path)
    args.minimum_drive_free_bytes = 1
    monkeypatch.setattr(qc.shutil, "disk_usage", lambda _path: SimpleNamespace(free=0))
    calls = []
    monkeypatch.setattr(qc, "run_tool", lambda *_args, **_kwargs: calls.append(True))
    with pytest.raises(OSError, match="Drive storage below configured reserve"):
        qc.run_chunk(
            1, [row], tmp_path / "qc", tmp_path / "temp", database,
            references, 1, thresholds, args,
        )
    assert not calls


def test_incomplete_tool_stage_recovers_without_rerunning_completed_quast(tmp_path, monkeypatch):
    accession, row, references, database, thresholds, args = make_tool_inputs(tmp_path)
    calls = []
    fail_checkm_once = [True]

    def fake_run_tool(command, cwd=None):
        tool = command[0]
        calls.append(tool)
        if tool == "quast.py":
            output = Path(command[command.index("-o") + 1])
            output.mkdir()
            (output / "report.tsv").write_text(
                f"Assembly\t{accession}.fasta\n"
                "# contigs\t1\nTotal length\t8\nLargest contig\t8\n"
                "N50\t8\nL50\t1\nGC (%)\t50\n",
                encoding="utf-8",
            )
        elif tool == "checkm2":
            if fail_checkm_once[0]:
                fail_checkm_once[0] = False
                raise RuntimeError("synthetic CheckM2 interruption")
            output = Path(command[command.index("--output-directory") + 1])
            output.mkdir()
            (output / "quality_report.tsv").write_text(
                "Name\tCompleteness\tContamination\n"
                f"{accession}.fasta\t99\t1\n",
                encoding="utf-8",
            )
        else:
            output = Path(command[command.index("-o") + 1])
            queries = Path(command[command.index("--ql") + 1]).read_text().splitlines()
            refs = Path(command[command.index("--rl") + 1]).read_text().splitlines()
            output.write_text(
                "".join(f"{query}\t{refs[0]}\t99.5\t1\t1\n" for query in queries),
                encoding="utf-8",
            )
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(qc, "run_tool", fake_run_tool)
    monkeypatch.setattr(qc, "version", lambda command, _args: f"{command} test-version")
    monkeypatch.setattr(qc.shutil, "which", lambda command: command)
    out = tmp_path / "qc-output"
    with pytest.raises(RuntimeError, match="CheckM2 interruption"):
        qc.run_chunk(
            1, [row], out, tmp_path / "temp", database, references, 1, thresholds, args
        )
    assert calls.count("fastANI") == 1
    qc.run_chunk(
        1, [row], out, tmp_path / "temp", database, references, 1, thresholds, args
    )
    assert calls.count("quast.py") == 1
    assert calls.count("checkm2") == 2
    assert calls.count("fastANI") == 1
