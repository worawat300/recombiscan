"""Tests for the local web GUI: the API, the figures and the downloads."""
from __future__ import annotations

import json
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request
import uuid
import zipfile
from http.server import ThreadingHTTPServer
from io import BytesIO
from pathlib import Path

import pytest

from recombiscan.pipeline import Params
from recombiscan.report import figures
from recombiscan.web.runner import RunManager
from recombiscan.web.server import Handler, _params_from

ROOT = Path(__file__).resolve().parents[1]
SIM = ROOT / "examples" / "simulate.py"

FAST = dict(
    max_parents=10,
    phi_permutations=40,
    bootscan_replicates=80,
    confirm=False,
)


@pytest.fixture(scope="module")
def fasta(tmp_path_factory) -> Path:
    out = tmp_path_factory.mktemp("websim") / "sim"
    subprocess.run(
        [sys.executable, str(SIM), "-o", str(out), "--tips", "8"],
        check=True, capture_output=True,
    )
    return out / "simulated.fasta"


@pytest.fixture(scope="module")
def server(tmp_path_factory, fasta):
    runs = tmp_path_factory.mktemp("webruns")
    handler = type("Bound", (Handler,), {"manager": RunManager(runs)})
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    base = f"http://127.0.0.1:{httpd.server_address[1]}"
    yield base
    httpd.shutdown()
    httpd.server_close()


def get(base: str, path: str):
    with urllib.request.urlopen(base + path, timeout=60) as response:
        return json.loads(response.read())


def raw(base: str, path: str):
    with urllib.request.urlopen(base + path, timeout=60) as response:
        return response.read(), dict(response.headers)


def upload(base: str, path: Path, name: str = "simulated.fasta"):
    boundary = uuid.uuid4().hex
    body = (
        f'--{boundary}\r\nContent-Disposition: form-data; name="file"; '
        f'filename="{name}"\r\nContent-Type: text/plain\r\n\r\n'
    ).encode()
    body += path.read_bytes() + f"\r\n--{boundary}--\r\n".encode()
    request = urllib.request.Request(
        base + "/api/upload",
        data=body,
        headers={"Content-Type": f"multipart/form-data; boundary={boundary}"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        return json.loads(response.read())


def start(base: str, run_id: str, payload: dict):
    request = urllib.request.Request(
        base + f"/api/runs/{run_id}/start",
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        return json.loads(response.read())


def wait(base: str, run_id: str, timeout: float = 300.0) -> dict:
    deadline = time.time() + timeout
    while time.time() < deadline:
        state = get(base, f"/api/runs/{run_id}")["run"]
        if state["status"] not in {"queued", "running"}:
            return state
        time.sleep(0.5)
    raise AssertionError("the run did not finish in time")


# ------------------------------------------------------------- unit tests


def test_params_keep_defaults_for_anything_not_sent():
    defaults = Params()
    built = _params_from({"window": "300", "methods": "rdp,maxchi"})
    assert built.window == 300
    assert built.methods == ["rdp", "maxchi"]
    assert built.step == defaults.step
    assert built.bootstrap == defaults.bootstrap


def test_params_ignore_values_that_are_not_numbers():
    built = _params_from({"window": "wide", "alpha": ""})
    assert built.window == Params().window
    assert built.alpha == Params().alpha


def test_standalone_svg_gets_a_namespace():
    out = figures.standalone('<svg viewBox="0 0 10 10"><rect/></svg>')
    assert out.startswith("<?xml")
    assert 'xmlns="http://www.w3.org/2000/svg"' in out


def test_standalone_svg_keeps_an_existing_namespace_once():
    src = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 10 10"></svg>'
    assert figures.standalone(src).count("xmlns=") == 1


def test_figure_filenames_are_safe():
    name = figures.filename("REC_1|LinA_01/x|LinB_01", "null-distribution")
    assert name == "REC_1__LinA_01_x__LinB_01.null-distribution.svg"
    assert "/" not in name and "|" not in name


# -------------------------------------------------------------- API tests


def test_static_files_and_environment(server):
    body, headers = raw(server, "/")
    assert b"RecombiScan" in body and "text/html" in headers["Content-Type"]
    css, _ = raw(server, "/static/app.css")
    js, _ = raw(server, "/static/app.js")
    assert css and js
    env = get(server, "/api/environment")
    assert "nj" in env["backends"]
    assert env["resolved"] in {"nj", "fasttree", "iqtree"}
    assert env["defaults"]["window"] == Params().window


def test_asset_path_traversal_is_refused(server):
    with pytest.raises(urllib.error.HTTPError) as excinfo:
        raw(server, "/static/../server.py")
    assert excinfo.value.code in (400, 404)


def test_upload_rejects_a_file_that_is_not_fasta(server, tmp_path):
    junk = tmp_path / "notes.txt"
    junk.write_text("this is not a sequence file\n")
    with pytest.raises(urllib.error.HTTPError) as excinfo:
        upload(server, junk, "notes.txt")
    assert excinfo.value.code == 400


def test_unknown_run_is_a_404(server):
    with pytest.raises(urllib.error.HTTPError) as excinfo:
        get(server, "/api/runs/does-not-exist")
    assert excinfo.value.code == 404


@pytest.fixture(scope="module")
def finished(server, fasta):
    created = upload(server, fasta)
    assert created["sequences"] > 10
    run_id = created["run"]["id"]
    start(server, run_id, FAST)
    state = wait(server, run_id)
    assert state["status"] == "done", state["error"]
    return run_id


def test_every_step_is_reported(server, finished):
    state = get(server, f"/api/runs/{finished}")["run"]
    assert [s["key"] for s in state["steps"]][:3] == ["load", "qc", "identity"]
    assert all(s["state"] in {"done", "skipped"} for s in state["steps"])
    assert state["summary"]["sequences"] > 10


def test_the_log_is_captured_and_paged(server, finished):
    first = get(server, f"/api/runs/{finished}?log_offset=0")
    assert first["log_total"] > 0
    assert any("loaded" in line["text"] for line in first["log"])
    later = get(server, f"/api/runs/{finished}?log_offset={first['log_total']}")
    assert later["log"] == []


def test_events_carry_their_verdict(server, finished):
    data = get(server, f"/api/runs/{finished}/events")
    assert data["events"], "the run found nothing to show"
    for event in data["events"]:
        assert {"query", "parent_major", "parent_minor", "start", "end"} <= set(event)


def test_each_figure_downloads_on_its_own(server, finished):
    data = get(server, f"/api/runs/{finished}/events")
    index = data["figures"]
    assert index, "no figure was written"
    for key, files in index.items():
        assert files
        for name in files:
            body, headers = raw(
                server, f"/api/runs/{finished}/figure/{name}"
            )
            assert body.startswith(b"<?xml"), name
            assert b"<svg" in body and b"xmlns" in body
            assert "svg" in headers["Content-Type"]
            assert name in headers.get("Content-Disposition", "")


def test_figures_zip_holds_every_figure(server, finished):
    index = get(server, f"/api/runs/{finished}/events")["figures"]
    expected = {name for files in index.values() for name in files}
    body, headers = raw(server, f"/api/runs/{finished}/figures.zip")
    assert "attachment" in headers["Content-Disposition"]
    with zipfile.ZipFile(BytesIO(body)) as archive:
        inside = set(archive.namelist())
    assert expected <= inside


def test_bundle_holds_the_report_and_the_tables(server, finished):
    body, _ = raw(server, f"/api/runs/{finished}/bundle.zip")
    with zipfile.ZipFile(BytesIO(body)) as archive:
        names = set(archive.namelist())
    for wanted in ("report.html", "events.csv", "run.json"):
        assert wanted in names, names


def test_report_is_served_and_has_download_buttons(server, finished):
    body, headers = raw(server, f"/api/runs/{finished}/file/report.html")
    assert "text/html" in headers["Content-Type"]
    assert b"figure class=\"fig\"" in body
    assert b"savePng" in body, "the report lost its figure download script"


def test_a_file_outside_the_run_cannot_be_fetched(server, finished):
    with pytest.raises(urllib.error.HTTPError) as excinfo:
        raw(server, f"/api/runs/{finished}/file/../../state.json")
    assert excinfo.value.code in (400, 404)


def test_only_one_run_at_a_time(server, fasta, finished):
    first = upload(server, fasta)["run"]["id"]
    second = upload(server, fasta)["run"]["id"]
    start(server, first, dict(FAST, phi_permutations=200, bootscan_replicates=400))
    try:
        with pytest.raises(urllib.error.HTTPError) as excinfo:
            start(server, second, FAST)
        assert excinfo.value.code == 409
    finally:
        wait(server, first)


# --------------------------------------------------------------------- the
# desktop launcher: what happens when the program icon is clicked.

def test_find_port_skips_a_busy_one():
    import socket

    from recombiscan.web import launcher

    with socket.socket() as taken:
        taken.bind(("127.0.0.1", 0))
        taken.listen(1)
        busy = taken.getsockname()[1]
        assert launcher.find_port("127.0.0.1", busy) == busy + 1


def test_nothing_is_mistaken_for_a_running_recombiscan():
    import socket

    from recombiscan.web import launcher

    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        free = sock.getsockname()[1]
    assert launcher.existing_instance("127.0.0.1", free, timeout=0.5) is False


def test_a_running_server_is_recognised(tmp_path):
    """Clicking the icon twice must find the window that is already open."""
    from recombiscan.web.launcher import existing_instance
    from recombiscan.web.server import build_server

    httpd, url = build_server("127.0.0.1", 0, tmp_path)
    port = httpd.server_address[1]
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    try:
        assert existing_instance("127.0.0.1", port) is True
    finally:
        httpd.shutdown()
        httpd.server_close()


def _shutdown(base: str, payload: dict):
    request = urllib.request.Request(
        base + "/api/shutdown",
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
    )
    try:
        with urllib.request.urlopen(request, timeout=10) as response:
            return response.status, json.loads(response.read())
    except urllib.error.HTTPError as exc:
        return exc.code, json.loads(exc.read())


def test_quit_needs_the_token(tmp_path):
    """Any page in the browser can POST to 127.0.0.1, so the Quit endpoint is
    gated by a per-process token that only this origin can read."""
    from recombiscan.web.server import build_server

    httpd, url = build_server("127.0.0.1", 0, tmp_path)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    base = url.rstrip("/")
    try:
        token = get(base, "/api/environment")["token"]
        assert token
        assert _shutdown(base, {})[0] == 403
        assert _shutdown(base, {"token": "guessed"})[0] == 403
        assert thread.is_alive()

        status, body = _shutdown(base, {"token": token})
        assert status == 200 and body["stopping"] is True
        thread.join(15)
        assert not thread.is_alive(), "the Quit button did not stop the server"
    finally:
        httpd.server_close()
