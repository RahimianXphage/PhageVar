"""Run the bundled synthetic MSA through the installed engine and check its outputs."""

from pathlib import Path
from collections import Counter
import argparse, csv, json, os, subprocess, sys

ROOT = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--outdir", type=Path, default=ROOT / "demo-results")
    p.add_argument("--tree", choices=["none", "unrooted", "midpoint"], default="none")
    a = p.parse_args()
    expected = json.loads((ROOT / "examples/demo/expected.json").read_text())
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    probe = "import phagevar,pathlib,hashlib,json; p=pathlib.Path(phagevar.__file__).parent; print(json.dumps({'version':phagevar.__version__,'files':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in p.glob('*.py')}}))"
    installed = json.loads(subprocess.check_output([sys.executable, "-I", "-c", probe], env=env, text=True))
    frozen = json.loads((ROOT / "docs/FROZEN_ENGINE_SOURCE_SHA256.json").read_text())
    if installed["version"] != "0.16.1a0" or installed["files"] != frozen:
        raise RuntimeError("Example requires the bundled frozen engine; use its virtual environment")
    cmd = [
        sys.executable,
        "-I",
        "-m",
        "phagevar",
        "analyze",
        "--msa",
        str(ROOT / "examples/demo/MSA.fasta"),
        "--genbank",
        str(ROOT / "examples/demo/reference.gbk"),
        "--reference-id",
        expected["reference_id"],
        "--outdir",
        str(a.outdir),
    ]
    if a.tree != "none":
        cmd += ["--tree", str(ROOT / "examples/demo/tree.nwk"), "--tree-rooting", a.tree]
    subprocess.run(cmd, check=True, env=env)
    subprocess.run([sys.executable, "-I", "-m", "phagevar", "run-verify", "--run", str(a.outdir)], check=True, env=env)
    variants = list(csv.DictReader((a.outdir / "variants.tsv").open(), delimiter="\t"))
    for sample, wanted in expected["expected_event_counts"].items():
        got = dict(Counter(r["class"] for r in variants if r["sample"] == sample))
        if got != wanted:
            raise RuntimeError("Demo event mismatch: " + sample)
    effects = list(csv.DictReader((a.outdir / "consequences.tsv").open(), delimiter="\t"))
    unknown = [r for r in effects if r["sample"] == expected["unknown_sample"]]
    if not unknown or any(r["interpretation_status"] == "evaluated" for r in unknown):
        raise RuntimeError("Unknown bases must remain unresolved")
    print("Example checks passed: three definite events; unchanged control clear; unknown base remains unresolved.")
    print("Read:", a.outdir / "run_summary.md")


if __name__ == "__main__":
    main()
