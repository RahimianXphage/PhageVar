"""Check the original frozen source; no claim of biological validation."""

from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parents[1]
expected = json.loads((ROOT / "docs/FROZEN_ENGINE_SOURCE_SHA256.json").read_text())
source = ROOT / "src/phagevar"
actual = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in source.glob("*.py")}
if actual != expected:
    raise SystemExit(
        "Frozen source mismatch: inspect/version intentional engine changes before updating the evidence identity."
    )
print(f"Frozen engine source verified: {len(actual)} modules. Integrity only.")
