"""Start the installed app the way its icon does, and check what matters.

Usage: python ci/launch_check.py <launcher command> [--expect-tools]

An installer that produces a program which starts but cannot find IQ-TREE is
the failure this guards against: RecombiScan would still run and still report
events, just with three of the four confirmation checks silently missing.
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
import urllib.error
import urllib.request

PORT = 8787


def environment(port: int, timeout: float = 2.0) -> dict | None:
    try:
        url = f"http://127.0.0.1:{port}/api/environment"
        with urllib.request.urlopen(url, timeout=timeout) as response:  # noqa: S310
            return json.loads(response.read())
    except (urllib.error.URLError, OSError, ValueError, TimeoutError):
        return None


def main() -> int:
    args = sys.argv[1:]
    expect_tools = "--expect-tools" in args
    command = [a for a in args if a != "--expect-tools"]
    if not command:
        print("usage: launch_check.py <launcher command> [--expect-tools]")
        return 2

    proc = subprocess.Popen(
        command + ["--port", str(PORT), "--no-browser", "--no-tray"],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    env = None
    deadline = time.time() + 90
    while time.time() < deadline:
        if proc.poll() is not None:
            print("the app exited before it served anything:")
            print(proc.stdout.read())
            return 1
        env = environment(PORT)
        if env:
            break
        time.sleep(0.5)
    if not env:
        proc.kill()
        print("the app never answered on port", PORT)
        return 1

    print("backends:", json.dumps(env.get("backends"), indent=None))
    print("iqtree version:", env.get("iqtree_version"))
    print("confirmation would use:", env.get("resolved"))

    failures = []
    if expect_tools:
        if not env.get("backends", {}).get("iqtree"):
            failures.append(
                "IQ-TREE is missing from the installed environment, so the AU "
                "test and the clade-support check cannot run"
            )
        if env.get("resolved") != "iqtree":
            failures.append(f"confirmation resolved to {env.get('resolved')!r}")

    # the Quit button must actually stop the process, or the icon leaves
    # servers running after every use
    request = urllib.request.Request(
        f"http://127.0.0.1:{PORT}/api/shutdown",
        data=json.dumps({"token": env.get("token"), "force": True}).encode(),
        headers={"Content-Type": "application/json"},
    )
    try:
        urllib.request.urlopen(request, timeout=10).read()  # noqa: S310
    except Exception as exc:  # noqa: BLE001
        failures.append(f"the shutdown endpoint failed: {exc}")

    try:
        proc.wait(timeout=30)
        print("quit cleanly, exit code", proc.returncode)
    except subprocess.TimeoutExpired:
        proc.kill()
        failures.append("the app did not exit after the Quit button")

    for line in failures:
        print("FAIL:", line)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
