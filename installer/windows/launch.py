"""The Windows program icon: start the engine in WSL, open the browser, wait.

On macOS and Linux the icon runs the server directly (recombiscan.web.launcher).
Windows is different only because MAFFT and IQ-TREE have no Windows builds on
bioconda, so the server runs inside the bundled WSL distribution and this
process is the Windows-side wrapper around it.

Quitting works the same way as everywhere else: the Quit button in the page
stops the server, the `wsl` process ends, and this wrapper exits with it.
"""
from __future__ import annotations

import ctypes
import datetime
import json
import os
import socket
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request
import webbrowser
from pathlib import Path

DISTRO = "RecombiScan"
ENGINE_PY = "/usr/local/bin/recombiscan"  # wrapper that puts the tools on PATH
NO_WINDOW = 0x08000000  # CREATE_NO_WINDOW: no console flashes up
DEFAULT_PORT = 8000


def message(text: str, title: str = "RecombiScan", icon: int = 0x40) -> None:
    try:
        ctypes.windll.user32.MessageBoxW(None, text, title, icon)
    except Exception:  # noqa: BLE001 - never let a dialog be the thing that crashes
        print(text, file=sys.stderr)


def run(args: list[str], timeout: int = 30) -> subprocess.CompletedProcess:
    return subprocess.run(
        args, capture_output=True, text=True, timeout=timeout,
        creationflags=NO_WINDOW, errors="replace",
    )


def distro_installed() -> bool:
    try:
        out = run(["wsl.exe", "-l", "-q"]).stdout
    except (OSError, subprocess.SubprocessError):
        return False
    # wsl -l -q output is UTF-16 on older builds and arrives with NULs
    return DISTRO.lower() in out.replace("\x00", "").lower()


def free_port(preferred: int = 8000, tries: int = 20) -> int:
    for port in range(preferred, preferred + tries):
        with socket.socket() as sock:
            sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
            try:
                sock.bind(("127.0.0.1", port))
                return port
            except OSError:
                continue
    return 0


def answers(port: int) -> bool:
    try:
        url = f"http://127.0.0.1:{port}/api/environment"
        with urllib.request.urlopen(url, timeout=1.5) as response:  # noqa: S310
            json.loads(response.read())
            return True
    except (urllib.error.URLError, OSError, ValueError, TimeoutError):
        return False


def host_clock_env() -> dict[str, str]:
    """Hand the engine the clock of the computer it is running on.

    The engine is a Linux distribution of its own, and unless it is told
    otherwise it keeps the zone it was built with. When that disagrees with
    Windows, every run is filed under the wrong hour and the log appears to
    be reporting a different afternoon than the one the user is in.

    The offset is read once, at startup, and passed as a POSIX TZ string with
    no daylight-saving rules: it is right for this session, which is what
    matters here, rather than carrying a rule set that could be wrong.
    """
    offset = datetime.datetime.now().astimezone().utcoffset()
    seconds = int(offset.total_seconds()) if offset else 0
    hours, rest = divmod(abs(seconds), 3600)
    minutes = rest // 60
    sign = "+" if seconds >= 0 else "-"
    name = f"<{sign}{hours:02d}{minutes:02d}>" if minutes else f"<{sign}{hours:02d}>"
    # POSIX writes the offset with the sign the other way round to everyone else
    posix = f"{name}{'-' if seconds >= 0 else '+'}{hours}"
    if minutes:
        posix += f":{minutes:02d}"
    shared = os.environ.get("WSLENV", "")
    parts = [p for p in shared.split(":") if p and not p.startswith("TZ/")]
    return {"TZ": posix, "WSLENV": ":".join(parts + ["TZ/u"])}


def runs_dir_in_wsl() -> str:
    """Keep results on the Windows side, where the user can open them."""
    windows_dir = Path.home() / "RecombiScan" / "runs"
    windows_dir.mkdir(parents=True, exist_ok=True)
    out = run(["wsl.exe", "-d", DISTRO, "wslpath", "-a", str(windows_dir)]).stdout
    path = out.replace("\x00", "").strip()
    return path or "/root/RecombiScan/runs"


def main() -> int:
    if not distro_installed():
        message(
            "The RecombiScan engine is not set up yet.\n\n"
            "If WSL is not enabled on this computer, ask your IT staff to run "
            "this once in an administrator terminal and restart:\n\n"
            "    wsl --install --no-distribution\n\n"
            "Then reinstall RecombiScan.",
            icon=0x30,
        )
        return 1

    # double-clicking the icon again should return to the window that is
    # already open, not start a second engine on the next port along
    if answers(DEFAULT_PORT):
        webbrowser.open(f"http://127.0.0.1:{DEFAULT_PORT}/")
        return 0

    port = free_port(DEFAULT_PORT)
    runs = runs_dir_in_wsl()
    proc = subprocess.Popen(
        ["wsl.exe", "-d", DISTRO, "-e", ENGINE_PY, "serve",
         "--host", "127.0.0.1", "--port", str(port),
         "--runs-dir", runs, "--no-browser"],
        env={**os.environ, **host_clock_env()},
        creationflags=NO_WINDOW,
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )

    deadline = time.time() + 60
    while time.time() < deadline:
        if proc.poll() is not None:
            message("The RecombiScan engine stopped before it finished starting.",
                    icon=0x10)
            return 1
        if answers(port):
            break
        time.sleep(0.5)
    else:
        proc.terminate()
        message(
            "RecombiScan started inside WSL but this computer could not reach "
            f"it on 127.0.0.1:{port}.\n\n"
            "This usually means WSL localhost forwarding is off. Add these two "
            "lines to the file .wslconfig in your user folder and run "
            "'wsl --shutdown':\n\n"
            "    [wsl2]\n    localhostForwarding=true",
            icon=0x30,
        )
        return 1

    url = f"http://127.0.0.1:{port}/"
    webbrowser.open(url)

    icon = None
    try:
        import pystray
        from PIL import Image

        here = Path(getattr(sys, "_MEIPASS", Path(__file__).parent))
        image = Image.open(here / "recombiscan-256.png")
        icon = pystray.Icon(
            "recombiscan", image, "RecombiScan",
            pystray.Menu(
                pystray.MenuItem("Open RecombiScan",
                                 lambda *_: webbrowser.open(url), default=True),
                pystray.MenuItem("Quit",
                                 lambda i, *_: (proc.terminate(), i.stop())),
            ),
        )
    except Exception:  # noqa: BLE001 - the Quit button in the page still works
        icon = None

    if icon is not None:
        threading.Thread(
            target=lambda: (proc.wait(), icon.stop()), daemon=True
        ).start()
        icon.run()
    proc.wait()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
