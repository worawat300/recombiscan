"""
Build the installer for this platform:  python installer/build.py <output dir>

Builds the app wheel, fills in construct.yaml from the template, and runs
`constructor`. Needs: constructor (conda-forge), pip.
"""
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def main():
    out = os.path.abspath(
        sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "dist")
    )
    os.makedirs(out, exist_ok=True)
    version = re.search(
        r'__version__\s*=\s*"([^"]+)"',
        open(os.path.join(ROOT, "recombiscan", "__init__.py"), encoding="utf-8").read(),
    ).group(1)
    with tempfile.TemporaryDirectory() as work:
        subprocess.run(
            [sys.executable, "-m", "pip", "wheel", ROOT, "--no-deps", "-w", work],
            check=True,
        )
        wheel = os.path.basename(glob.glob(os.path.join(work, "recombiscan-*.whl"))[0])
        shutil.copy(os.path.join(HERE, "post_install.sh"), work)
        # The Linux installer is a shell script with the licence text inside
        # it, and constructor refuses anything outside ASCII there. Catch it
        # here, by name, instead of three minutes into the build.
        notice = "RecombiScan %s\n\n%s" % (
            version,
            open(os.path.join(ROOT, "THIRD_PARTY_NOTICES.md"), encoding="utf-8").read(),
        )
        for old_char, new_char in (
            ("\u2014", "--"), ("\u2013", "-"), ("\u2019", "'"),
            ("\u201c", '"'), ("\u201d", '"'), ("\u2026", "..."),
        ):
            notice = notice.replace(old_char, new_char)
        stray = sorted({c for c in notice if ord(c) > 127})
        if stray:
            raise SystemExit(
                "THIRD_PARTY_NOTICES.md has characters the Linux installer "
                "cannot carry: " + " ".join(stray)
            )
        with open(os.path.join(work, "NOTICE.txt"), "w", encoding="ascii") as fh:
            fh.write(notice)
        tpl = open(os.path.join(HERE, "construct.yaml.in"), encoding="utf-8").read()
        stray = sorted({c for c in tpl if ord(c) > 127})
        if stray:
            raise SystemExit(
                "construct.yaml.in has characters the Linux installer cannot "
                "carry: " + " ".join(stray)
            )
        open(os.path.join(work, "construct.yaml"), "w", encoding="utf-8").write(
            tpl.replace("@VERSION@", version).replace("@WHEEL@", wheel)
        )
        print(open(os.path.join(work, "construct.yaml")).read(), flush=True)
        subprocess.run(["constructor", work, "--output-dir", out], check=True)
    for f in sorted(os.listdir(out)):
        print(f"{f}\t{os.path.getsize(os.path.join(out, f)) / 1e6:.0f} MB")


if __name__ == "__main__":
    main()
