import csv
import hashlib
import importlib.util
import io
import json
import zipfile
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]


def load_script(name, filename):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


panel_script = load_script(
    "prepare_taxonomy_references", "10_prepare_taxonomy_references.py"
)
qc = load_script("run_genome_qc_for_reference_tests", "09_run_genome_qc.py")


def write_csv(path, fields, rows):
    with Path(path).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def sample_panel():
    return [
        {
            "accession": f"GCF_{index:09d}.1",
            "expected_species": species,
            "role": role,
            "selection_rationale": f"test rationale {index}",
        }
        for index, (species, role) in enumerate([
            ("Escherichia coli", "ecoli"),
            ("Escherichia coli", "ecoli"),
            ("Escherichia coli", "ecoli"),
            ("Escherichia albertii", "close_relative"),
            ("Escherichia fergusonii", "close_relative"),
            ("Salmonella enterica", "broad_comparator"),
            ("Klebsiella pneumoniae", "broad_comparator"),
        ], start=1)
    ]


class NCBIMock:
    def __init__(self, rows, fasta=b">contig\nACGT\n"):
        self.rows = {row["accession"]: row for row in rows}
        self.fasta = fasta
        self.downloads = 0

    def __call__(self, request, timeout):
        url = request.full_url
        if "dataset_report" in url:
            accession = url.split("/accession/")[1].split("/")[0]
            row = self.rows.get(accession)
            if row is None:
                return io.BytesIO(b'{"reports":[]}')
            report = {
                "accession": accession,
                "organism": {
                    "organism_name": row["expected_species"],
                    "tax_id": 562,
                },
                "assembly_info": {
                    "assembly_level": "Complete Genome",
                    "refseq_category": "reference genome",
                },
            }
            return io.BytesIO(json.dumps({"reports": [report]}).encode())
        self.downloads += 1
        accession = url.split("/accession/")[1].split("/")[0]
        archive_bytes = io.BytesIO()
        with zipfile.ZipFile(archive_bytes, "w") as archive:
            archive.writestr(
                f"ncbi_dataset/data/{accession}/{accession}_genomic.fna",
                self.fasta,
            )
        archive_bytes.seek(0)
        return archive_bytes


def make_panel_csv(tmp_path, rows=None):
    rows = rows or sample_panel()
    path = tmp_path / "panel.csv"
    write_csv(path, panel_script.INPUT_FIELDS, rows)
    return path


def test_prepare_panel_writes_pipeline_manifest_and_sha256(tmp_path):
    rows = sample_panel()
    panel_path = make_panel_csv(tmp_path, rows)
    output_dir = tmp_path / "drive-project" / "taxonomy_references"
    mock = NCBIMock(rows)

    manifest_path, provenance_path = panel_script.prepare_panel(
        panel_path, output_dir, opener=mock
    )

    fields, manifest_rows = qc.preflight.read_csv(manifest_path)
    assert set(("reference_id", "species", "source", "version", "sha256", "fasta_path")) <= set(fields)
    assert len(manifest_rows) == len(rows)
    for row in manifest_rows:
        fasta = Path(row["fasta_path"])
        assert fasta.is_file()
        assert row["sha256"] == hashlib.sha256(fasta.read_bytes()).hexdigest()
        assert row["source"] == "NCBI RefSeq via NCBI Datasets v2"
        assert row["source_accession"] == row["reference_id"]
        assert row["retrieved_at_utc"]
    assert qc.verify_reference_manifest(manifest_path)
    assert len(json.loads(provenance_path.read_text())["references"]) == len(rows)
    assert mock.downloads == len(rows)


def test_resume_reuses_hash_verified_fasta_without_redownloading(tmp_path):
    rows = sample_panel()
    panel_path = make_panel_csv(tmp_path, rows)
    output_dir = tmp_path / "drive-project" / "taxonomy_references"
    mock = NCBIMock(rows)
    panel_script.prepare_panel(panel_path, output_dir, opener=mock)

    panel_script.prepare_panel(panel_path, output_dir, opener=mock)

    assert mock.downloads == len(rows)


def test_changed_cached_fasta_checksum_blocks_resume(tmp_path):
    rows = sample_panel()
    panel_path = make_panel_csv(tmp_path, rows)
    output_dir = tmp_path / "drive-project" / "taxonomy_references"
    panel_script.prepare_panel(panel_path, output_dir, opener=NCBIMock(rows))
    fasta = output_dir / "fastas" / f"{rows[0]['accession']}_genomic.fna"
    fasta.write_bytes(b">changed\nTTTT\n")

    with pytest.raises(ValueError, match="cached reference FASTA SHA-256 mismatch"):
        panel_script.prepare_panel(panel_path, output_dir, opener=NCBIMock(rows))


def test_missing_ncbi_reference_is_rejected_without_manifest(tmp_path):
    rows = sample_panel()
    panel_path = make_panel_csv(tmp_path, rows)
    with pytest.raises(ValueError, match="no unique assembly report"):
        panel_script.prepare_panel(
            panel_path,
            tmp_path / "drive-project" / "taxonomy_references",
            opener=lambda request, timeout: io.BytesIO(b'{"reports":[]}'),
        )


def test_ncbi_species_assignment_mismatch_is_rejected(tmp_path):
    rows = sample_panel()
    panel_path = make_panel_csv(tmp_path, rows)
    mock = NCBIMock(rows)
    mock.rows[rows[0]["accession"]]["expected_species"] = "Escherichia albertii"

    with pytest.raises(ValueError, match="NCBI organism mismatch"):
        panel_script.prepare_panel(
            panel_path,
            tmp_path / "drive-project" / "taxonomy_references",
            opener=mock,
        )
    assert mock.downloads == 0


def test_invalid_ncbi_fasta_is_rejected(tmp_path):
    rows = sample_panel()
    panel_path = make_panel_csv(tmp_path, rows)
    with pytest.raises(ValueError, match="sequence before FASTA header"):
        panel_script.prepare_panel(
            panel_path,
            tmp_path / "drive-project" / "taxonomy_references",
            opener=NCBIMock(rows, fasta=b"not a FASTA\n"),
        )


def test_shigella_is_not_counted_as_a_non_ecoli_comparator(tmp_path):
    rows = sample_panel()
    rows[-1] = {
        **rows[-1],
        "expected_species": "Shigella sonnei",
        "role": "shigella_context",
    }
    with pytest.raises(ValueError, match="broad-comparator species"):
        make_panel_csv(tmp_path, rows)
        panel_script.read_panel(tmp_path / "panel.csv")


def test_fastani_manifest_validation_rejects_missing_and_invalid_fastas(tmp_path):
    missing_manifest = tmp_path / "missing.csv"
    write_csv(
        missing_manifest,
        panel_script.MANIFEST_FIELDS,
        [{
            "reference_id": "GCF_000000001.1",
            "species": "Escherichia coli",
            "source": "NCBI RefSeq",
            "version": "1",
            "sha256": "0" * 64,
            "fasta_path": str(tmp_path / "missing.fna"),
        }],
    )
    with pytest.raises(ValueError, match="reference file is missing"):
        qc.verify_reference_manifest(missing_manifest)

    invalid_fasta = tmp_path / "invalid.fna"
    invalid_fasta.write_text("not a FASTA\n", encoding="ascii")
    invalid_manifest = tmp_path / "invalid.csv"
    write_csv(
        invalid_manifest,
        panel_script.MANIFEST_FIELDS,
        [{
            "reference_id": "GCF_000000001.1",
            "species": "Escherichia coli",
            "source": "NCBI RefSeq",
            "version": "1",
            "sha256": hashlib.sha256(invalid_fasta.read_bytes()).hexdigest(),
            "fasta_path": str(invalid_fasta),
        }],
    )
    with pytest.raises(ValueError, match="sequence before FASTA header"):
        qc.verify_reference_manifest(invalid_manifest)
