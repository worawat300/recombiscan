"""Desktop launcher: what the program icon runs.

The GUI is a web page served by a local process, so the icon cannot simply
open a file the way a static page could. This module does the four things
that have to happen instead: find a free port, start the server, open the
browser, and give the user a way to stop it again.

Stopping has two routes on purpose. The button in the page works everywhere,
because it only needs the browser that is already open. The tray icon is
nicer -- it shows that the program is running even with every tab closed --
but it needs pystray, which is not available on every machine, so its
absence degrades the launcher instead of breaking it.
"""
from __future__ import annotations

import json
import logging
import socket
import sys
import threading
import urllib.error
import urllib.request
import webbrowser
from pathlib import Path

from .. import clock
from .server import build_server

log = logging.getLogger("recombiscan.web")

ICON = Path(__file__).resolve().parents[1] / "assets" / "icons" / "recombiscan-256.png"


def port_is_free(host: str, port: int) -> bool:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        try:
            sock.bind((host, port))
        except OSError:
            return False
    return True


def existing_instance(host: str, port: int, timeout: float = 1.5) -> bool:
    """True if a RecombiScan server is already answering on this port.

    Double-clicking the icon twice is the normal way to end up here. Opening
    the browser at the server that is already running is what the user meant;
    starting a second copy on another port is not.
    """
    url = f"http://{host}:{port}/api/environment"
    try:
        with urllib.request.urlopen(url, timeout=timeout) as response:  # noqa: S310
            if response.headers.get("Server", "").startswith("RecombiScan"):
                return True
            data = json.loads(response.read().decode("utf-8", "replace"))
            return isinstance(data, dict) and "backends" in data
    except (urllib.error.URLError, OSError, ValueError, TimeoutError):
        return False


def find_port(host: str, preferred: int, tries: int = 20) -> int:
    """The preferred port, else the next free one, else let the OS choose."""
    for candidate in range(preferred, preferred + tries):
        if port_is_free(host, candidate):
            return candidate
    return 0


def _tray(url: str, stop) -> object | None:
    """A system-tray icon, when pystray and an image library are installed."""
    try:
        import pystray
        from PIL import Image
    except Exception as exc:  # noqa: BLE001 - optional by design
        log.debug("no tray icon: %s", exc)
        return None
    try:
        image = Image.open(ICON)
    except Exception as exc:  # noqa: BLE001
        log.debug("no tray icon: cannot read %s: %s", ICON, exc)
        return None
    menu = pystray.Menu(
        pystray.MenuItem("Open RecombiScan", lambda *_: webbrowser.open(url),
                         default=True),
        pystray.MenuItem("Quit", lambda icon, *_: (stop(), icon.stop())),
    )
    return pystray.Icon("recombiscan", image, "RecombiScan", menu)


def launch(
    host: str = "127.0.0.1",
    port: int = 8000,
    runs_dir: str | Path = "recombiscan_runs",
    open_browser: bool = True,
    tray: bool = True,
) -> int:
    if existing_instance(host, port):
        url = f"http://{host}:{port}/"
        print(f"RecombiScan is already running at {url} — opening it.")
        if open_browser:
            webbrowser.open(url)
        return 0

    chosen = find_port(host, port)
    httpd, url = build_server(host, chosen, runs_dir)
    if chosen != port:
        print(f"Port {port} was busy, using {httpd.server_address[1]} instead.")
    print(f"RecombiScan is running at {url}")
    print(f"Runs are saved in {Path(runs_dir).resolve()}")

    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    if open_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()

    icon = _tray(url, httpd.shutdown) if tray else None
    try:
        if icon is not None:
            # pystray wants the main thread, and on macOS it must have it
            print("Quit from the tray icon, the button in the page, or Ctrl-C.")
            icon.run()
            httpd.shutdown()
        else:
            print("Quit with the button in the page, or Ctrl-C.")
            while thread.is_alive():
                thread.join(0.4)
    except KeyboardInterrupt:
        print("\nstopping")
        httpd.shutdown()
    finally:
        thread.join(5)
        httpd.server_close()
    return 0


def main(argv: list[str] | None = None) -> int:
    """Entry point for the `recombiscan-gui` command the desktop icon runs."""
    import argparse

    p = argparse.ArgumentParser(
        prog="recombiscan-gui",
        description="Open the RecombiScan window (local web interface).",
    )
    p.add_argument("--host", default="127.0.0.1")
    p.add_argument("--port", type=int, default=8000)
    p.add_argument("--runs-dir", default=None,
                   help="where uploads and results are kept "
                        "(default: RecombiScan in your home folder)")
    p.add_argument("--no-browser", dest="browser", action="store_false")
    p.add_argument("--no-tray", dest="tray", action="store_false")
    p.add_argument(
        "--timezone",
        default=None,
        metavar="ZONE",
        help="the zone to write times in, e.g. Asia/Bangkok",
    )
    p.add_argument("-v", "--verbose", action="store_true")
    args = p.parse_args(argv)

    clock.configure(args.timezone)
    handler = logging.StreamHandler(sys.stderr)
    handler.setFormatter(
        clock.Formatter("%(asctime)s %(levelname)-5s %(message)s", "%H:%M:%S")
    )
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        handlers=[handler],
    )
    logging.getLogger("recombiscan").info(
        "times are shown in %s", clock.describe()
    )
    # an icon has no working directory the user chose, so results go somewhere
    # they can find rather than wherever the shortcut happened to start
    runs = args.runs_dir or str(Path.home() / "RecombiScan" / "runs")
    Path(runs).mkdir(parents=True, exist_ok=True)
    return launch(
        host=args.host,
        port=args.port,
        runs_dir=runs,
        open_browser=args.browser,
        tray=args.tray,
    )


if __name__ == "__main__":
    raise SystemExit(main())
