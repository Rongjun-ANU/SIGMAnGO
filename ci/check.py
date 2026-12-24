"""Run the public synthetic checks locally or on a GitHub-hosted runner."""

import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]


def check(work):
    # Keep the build tools out of the installation under test.
    env = os.environ.copy()
    for key in ("PYTHONPATH", "PYTHONHOME", "PYTEST_ADDOPTS", "PYTHONOPTIMIZE"):
        env.pop(key, None)
    env.update(
        PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", PYTEST_DISABLE_PLUGIN_AUTOLOAD="1",
        PIP_DISABLE_PIP_VERSION_CHECK="1", PIP_NO_COMPILE="1",
        MPLBACKEND="Agg", MPLCONFIGDIR=str(work / "mpl"),
        OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
    )

    def run(*args, cwd=work, capture=False):
        print("+", *args, flush=True)
        result = subprocess.run(args, cwd=cwd, env=env, check=True, text=True,
                                stdout=subprocess.PIPE if capture else None)
        if capture:
            print(result.stdout.strip(), flush=True)
            return result.stdout.strip()

    run(sys.executable, "-I", "-m", "venv", "builder", "installed")
    builder = work / "builder/bin/python"
    python = work / "installed/bin/python"
    cli = python.with_name("sigmango")
    dist = work / "dist"
    run(builder, "-m", "pip", "install", "build==1.6.1")
    # The default build makes the wheel from the source distribution.
    run(builder, "-m", "build", "--outdir", dist, ROOT)
    archive, = dist.glob("*.tar.gz")
    wheel, = dist.glob("*.whl")
    for path in (archive, wheel):
        print(hashlib.sha256(path.read_bytes()).hexdigest(), path.name, flush=True)

    run(python, "-m", "pip", "install", wheel)
    run(python, "-m", "pip", "check")
    run(python, "-I", "-c", """
from importlib import metadata, util
from pathlib import Path
import sys
import sigmango
assert Path(sigmango.__file__).resolve().is_relative_to(sys.prefix)
assert sigmango.__version__ == metadata.version("sigmango")
for name in ("scipy", "pyneb", "pyqz", "NebulaBayes", "pytest"):
    assert util.find_spec(name) is None, name
""")
    version = run(cli, "--version", capture=True)
    ref = os.environ.get("GITHUB_REF", "")
    if ref.startswith("refs/tags/") and version != "sigmango " + ref.removeprefix("refs/tags/v"):
        raise SystemExit(f"Tag {ref} disagrees with {version}")

    # The example checks Hα equivalent widths, uncertainties and sample counts.
    manifest = run(python, "-I", "-m", "sigmango.synthetic_run", "demo", capture=True)
    for action in ("validate", "inspect"):
        report = json.loads(run(cli, action, manifest, "--module", "ew", capture=True))
        if not report["verified"] or report["module"] != "ew" or report["schema"] != "0.6":
            raise SystemExit(f"Unexpected EW result from {action}")

    run(python, "-m", "pip", "install", f"{wheel}[stellar,plasma,grids]", "pytest==9.1.1")
    run(python, "-m", "pip", "check")
    run(python, "-I", "-c", """
from importlib.metadata import version
import capfit.capfit, ppxf.ppxf, pyneb
from speclite.filters import load_filter
assert load_filter("bessell-R").name == "bessell-R"
for name in ("pyqz", "NebulaBayes"):
    print(name, version(name))
""")

    tests = ("-m", "pytest", "-q", "-W", "error::RuntimeWarning", "-p", "no:cacheprovider", "tests")
    print("Testing the checkout", flush=True)
    run(python, *tests, cwd=ROOT)
    # Leave src/ and the checkout's pytest pythonpath setting behind.
    for folder in ("tests", "examples"):
        shutil.copytree(ROOT / folder, work / folder, ignore=shutil.ignore_patterns("__pycache__"))
    print("Testing the installed wheel", flush=True)
    run(python, *tests)


if __name__ == "__main__":
    print(platform.platform(), sys.version, flush=True)
    with TemporaryDirectory(prefix="sigmango-ci-") as tmp:
        check(Path(tmp).resolve())
