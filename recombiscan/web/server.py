"""The local web GUI: a small HTTP server on the standard library only.

No framework. This runs on one machine for one person, and a dependency the
user has to install is a dependency that stops them using the tool.
"""
from __future__ import annotations

import io
import json
import logging
import mimetypes
import re
import secrets
import threading
import webbrowser
import zipfile
from email.parser import BytesParser
from email.policy import HTTP
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, unquote, urlparse

from .. import clock
from ..pipeline import DEFAULT_METHODS, Params
from ..phylo import backends as tree_backends
from .runner import RunManager

log = logging.getLogger("recombiscan.web")

STATIC = Path(__file__).parent / "static"
MAX_UPLOAD = 256 * 1024 * 1024
SAFE_NAME = re.compile(r"^[A-Za-z0-9._-]+$")


def _params_from(payload: dict) -> Params:
    """Build pipeline parameters from the form, keeping defaults for the rest."""
    defaults = Params()
    methods = payload.get("methods") or list(DEFAULT_METHODS)
    if isinstance(methods, str):
        methods = [m.strip() for m in methods.split(",") if m.strip()]

    def number(key, cast, default):
        try:
            return cast(payload[key])
        except (KeyError, TypeError, ValueError):
            return default

    return Params(
        window=number("window", int, defaults.window),
        step=number("step", int, defaults.step),
        alpha=number("alpha", float, defaults.alpha),
        min_methods=number("min_methods", int, defaults.min_methods),
        max_parents=number("max_parents", int, defaults.max_parents),
        methods=methods,
        correction=payload.get("correction", defaults.correction),
        chimaera_sites=number("chimaera_sites", int, defaults.chimaera_sites),
        bootscan_replicates=number(
            "bootscan_replicates", int, defaults.bootscan_replicates
        ),
        phi_permutations=number("phi_permutations", int, defaults.phi_permutations),
        max_ambiguous=number("max_ambiguous", float, defaults.max_ambiguous),
        align=bool(payload.get("align", False)),
        threads=number("threads", int, defaults.threads),
        confirm=bool(payload.get("confirm", True)),
        tree_backend=payload.get("tree_backend", defaults.tree_backend),
        bootstrap=number("bootstrap", int, defaults.bootstrap),
        null_replicates=number("null_replicates", int, defaults.null_replicates),
        min_support=number("min_support", float, defaults.min_support),
    )


class Handler(BaseHTTPRequestHandler):
    server_version = "RecombiScan"
    manager: RunManager
    httpd = None       # set by build_server, so /api/shutdown can stop it
    token = ""         # guards /api/shutdown (see _shutdown)

    # ------------------------------------------------------------ helpers

    def log_message(self, fmt, *args):  # quieter than the default
        log.debug("%s - %s", self.address_string(), fmt % args)

    def _send(self, code: int, body: bytes, ctype: str, extra: dict | None = None):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        for key, value in (extra or {}).items():
            self.send_header(key, value)
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _json(self, data, code: int = 200):
        self._send(code, json.dumps(data).encode(), "application/json; charset=utf-8")

    def _error(self, code: int, message: str):
        self._json({"error": message}, code)

    def _body(self) -> bytes:
        length = int(self.headers.get("Content-Length") or 0)
        if length > MAX_UPLOAD:
            raise ValueError("upload too large")
        return self.rfile.read(length) if length else b""

    def _file(self, path: Path, download: str | None = None):
        if not path.is_file():
            return self._error(404, f"not found: {path.name}")
        ctype = mimetypes.guess_type(path.name)[0] or "application/octet-stream"
        if path.suffix in {".treefile", ".bed", ".log", ".fasta"}:
            ctype = "text/plain; charset=utf-8"
        extra = {}
        if download:
            extra["Content-Disposition"] = f'attachment; filename="{download}"'
        self._send(200, path.read_bytes(), ctype, extra)

    # ----------------------------------------------------------------- GET

    def do_GET(self):  # noqa: N802
        parsed = urlparse(self.path)
        route = unquote(parsed.path)
        query = parse_qs(parsed.query)
        try:
            self._route_get(route, query)
        except BrokenPipeError:
            pass
        except Exception as exc:  # noqa: BLE001
            log.exception("GET %s failed", route)
            self._error(500, str(exc))

    def _route_get(self, route: str, query: dict):
        if route in ("/", "/index.html"):
            return self._file(STATIC / "index.html")
        if route.startswith("/static/"):
            name = route[len("/static/") :]
            if not SAFE_NAME.match(name):
                return self._error(400, "bad asset name")
            return self._file(STATIC / name)

        if route == "/api/environment":
            found = tree_backends.available()
            info = tree_backends.iqtree_info()
            return self._json(
                {
                    "backends": found,
                    "iqtree_version": info.label if info else None,
                    "iqtree_v1": bool(info and info.is_v1),
                    "resolved": tree_backends.resolve("auto"),
                    "defaults": Params().as_dict(),
                    "methods": list(DEFAULT_METHODS),
                    "active_run": self.manager.active,
                    "timezone": clock.describe(),
                    "token": self.token,
                }
            )

        if route == "/api/runs":
            return self._json({"runs": self.manager.list()})

        match = re.match(r"^/api/runs/([^/]+)(/.*)?$", route)
        if match:
            run_id, rest = match.group(1), match.group(2) or ""
            state = self.manager.state(run_id)
            if state is None:
                return self._error(404, "no such run")
            outdir = self.manager.outdir(run_id)

            if rest in ("", "/"):
                offset = int((query.get("log_offset") or ["0"])[0])
                lines, total = self.manager.logs(run_id, offset)
                return self._json(
                    {"run": state.as_dict(), "log": lines, "log_total": total}
                )
            if rest == "/events":
                return self._json(self._events(run_id, outdir))
            if rest == "/figures":
                return self._json(self._figures(outdir))
            if rest == "/figures.zip":
                return self._zip(outdir / "figures", f"{run_id}-figures.zip")
            if rest == "/bundle.zip":
                return self._zip(outdir, f"{run_id}-recombiscan.zip")
            match_file = re.match(r"^/figure/([A-Za-z0-9._-]+)$", rest)
            if match_file:
                return self._file(
                    outdir / "figures" / match_file.group(1), match_file.group(1)
                )
            match_dl = re.match(r"^/file/([A-Za-z0-9._/-]+)$", rest)
            if match_dl:
                name = match_dl.group(1)
                if ".." in name:
                    return self._error(400, "bad path")
                path = outdir / name
                inline = name.endswith(".html")
                return self._file(path, None if inline else Path(name).name)
            return self._error(404, "unknown run endpoint")

        return self._error(404, "not found")

    def _events(self, run_id: str, outdir: Path) -> dict:
        data_path = outdir / "run.json"
        if not data_path.is_file():
            return {"events": [], "note": "the run produced no results file"}
        data = json.loads(data_path.read_text())
        figures = self._figures(outdir)
        # events and confirmations are stored separately; the table wants them
        # together, so the verdict travels with the event it belongs to
        confirmations = data.get("confirmations", {})
        events = []
        for event in data.get("events", []):
            key = f"{event['query']}|{event['parent_major']}|{event['parent_minor']}"
            conf = confirmations.get(key)
            merged = dict(event)
            if conf:
                merged["verdict"] = conf.get("verdict", "")
                merged["verdict_reason"] = conf.get("verdict_reason", "")
                merged["checks_passed"] = conf.get("checks_passed", "")
            events.append(merged)
        return {
            "events": events,
            "confirmations": confirmations,
            "profiles": data.get("similarity_profiles", {}),
            "phi": data.get("phi_test", {}),
            "params": data.get("params", {}),
            "excluded": data.get("excluded", []),
            "method_counts": data.get("method_counts", {}),
            "alignment_length": data.get("alignment_length"),
            "figures": figures,
        }

    def _figures(self, outdir: Path) -> dict:
        index = outdir / "figures" / "index.json"
        if index.is_file():
            try:
                return json.loads(index.read_text())
            except ValueError:
                pass
        return {}

    def _zip(self, folder: Path, filename: str):
        if not folder.is_dir():
            return self._error(404, "nothing to download yet")
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
            for path in sorted(folder.rglob("*")):
                if path.is_file():
                    archive.write(path, path.relative_to(folder))
        self._send(
            200,
            buffer.getvalue(),
            "application/zip",
            {"Content-Disposition": f'attachment; filename="{filename}"'},
        )

    # ---------------------------------------------------------------- POST

    def do_POST(self):  # noqa: N802
        parsed = urlparse(self.path)
        route = unquote(parsed.path)
        try:
            if route == "/api/upload":
                return self._upload()
            if route == "/api/shutdown":
                return self._shutdown()
            match = re.match(r"^/api/runs/([^/]+)/start$", route)
            if match:
                return self._start(match.group(1))
            return self._error(404, "not found")
        except BrokenPipeError:
            pass
        except Exception as exc:  # noqa: BLE001
            log.exception("POST %s failed", route)
            self._error(500, str(exc))

    def _upload(self):
        ctype = self.headers.get("Content-Type", "")
        if "multipart/form-data" not in ctype:
            return self._error(400, "expected a multipart upload")
        raw = b"Content-Type: " + ctype.encode() + b"\r\n\r\n" + self._body()
        message = BytesParser(policy=HTTP).parsebytes(raw)
        filename, data, name = None, None, ""
        for part in message.iter_parts():
            disposition = part.get("Content-Disposition", "")
            if "filename=" in disposition:
                filename = part.get_filename() or "input.fasta"
                data = part.get_payload(decode=True)
            elif 'name="name"' in disposition:
                name = (part.get_payload(decode=True) or b"").decode(
                    "utf-8", "replace"
                )
        if not data:
            return self._error(400, "no file in the upload")
        try:
            text = data.decode("utf-8", "replace")
        except Exception:  # noqa: BLE001
            text = ""
        if ">" not in text:
            return self._error(400, "that does not look like a FASTA file")
        state = self.manager.create(filename, data, name=name)
        n_seq = text.count(">")
        return self._json(
            {"run": state.as_dict(), "sequences": n_seq, "filename": filename}
        )

    def _shutdown(self):
        """Stop the server so the icon's launcher exits and the port is freed.

        Any page in the user's browser can POST to 127.0.0.1, so a per-process
        token gates this one. The token is handed out by /api/environment,
        which the browser's same-origin policy keeps another site from reading.
        """
        payload = {}
        body = self._body()
        if body:
            try:
                payload = json.loads(body)
            except ValueError:
                return self._error(400, "the request body is not valid JSON")
        if not self.token or not secrets.compare_digest(
            str(payload.get("token", "")), self.token
        ):
            return self._error(403, "wrong or missing token")
        if self.manager.active and not payload.get("force"):
            return self._error(
                409, "a run is still going; send force to stop anyway"
            )
        if self.httpd is None:
            return self._error(500, "this server cannot stop itself")
        self._json({"stopping": True})
        # serve_forever() cannot be stopped from inside a request it is serving
        threading.Thread(target=self.httpd.shutdown, daemon=True).start()

    def _start(self, run_id: str):
        payload = {}
        body = self._body()
        if body:
            try:
                payload = json.loads(body)
            except ValueError:
                return self._error(400, "the request body is not valid JSON")
        try:
            state = self.manager.start(run_id, _params_from(payload))
        except KeyError:
            return self._error(404, "no such run")
        except RuntimeError as exc:
            return self._error(409, str(exc))
        return self._json({"run": state.as_dict()})


def build_server(
    host: str = "127.0.0.1",
    port: int = 8000,
    runs_dir: str | Path = "recombiscan_runs",
) -> tuple[ThreadingHTTPServer, str]:
    """Bind the server and return it with its URL, without serving yet.

    The caller decides what owns the main thread: `serve` gives it to
    serve_forever, the desktop launcher gives it to the tray icon.
    """
    token = secrets.token_urlsafe(16)
    handler = type(
        "BoundHandler",
        (Handler,),
        {"manager": RunManager(runs_dir), "token": token},
    )
    httpd = ThreadingHTTPServer((host, port), handler)
    handler.httpd = httpd
    return httpd, f"http://{host}:{httpd.server_address[1]}/"


def serve(
    host: str = "127.0.0.1",
    port: int = 8000,
    runs_dir: str | Path = "recombiscan_runs",
    open_browser: bool = True,
) -> None:
    httpd, url = build_server(host, port, runs_dir)
    print(f"RecombiScan is running at {url}")
    print(f"Runs are saved in {Path(runs_dir).resolve()}")
    print("Press Ctrl-C to stop.")
    if open_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nstopping")
    finally:
        httpd.server_close()
