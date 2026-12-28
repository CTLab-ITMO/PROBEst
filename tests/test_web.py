"""Cover upload names used by /process and the FASTA response format."""

import io
import zipfile

from app import app as web


def test_process_uploaded_archive_and_plain_input(tmp_path, monkeypatch):
    monkeypatch.setitem(web.app.config, "UPLOAD_FOLDER", str(tmp_path))
    archive = io.BytesIO()
    with zipfile.ZipFile(archive, "w") as z:
        z.writestr("nested/db.fa", ">db\nAAAA\n")
    archive.seek(0)
    monkeypatch.setattr(web, "run_prep_db", lambda *args: None)

    def fake_pipeline(args, session_id):
        assert args["input"].endswith(".fa")
        output = tmp_path / "output.fa"
        output.write_text(">H12_first\nAC\nGT\n>H1_second\nAA\n")
        probes = web.parse_fasta_output(output)
        return dict(success=True, probes=probes, top_probes=probes, output_dir=str(tmp_path))

    monkeypatch.setattr(web, "run_pipeline", fake_pipeline)
    response = web.app.test_client().post("/process", data={
        "input_file": (io.BytesIO(b">query\nAAAA\n"), "query.fa"),
        "true_base_file": (archive, "db.zip"),
    })
    assert response.status_code == 200
    assert response.json["total_probes"] == 2
    assert response.json["top_probes"][0] == dict(name="first", hits=12, sequence="ACGT")
