"""Command-line entrypoints for weft-repair."""
from __future__ import annotations

import subprocess
import sys

from weft_repair.paths import get_repo_root


def verify_main() -> int:
    """Run all standalone parity and SHA256 verifiers."""
    root = get_repo_root()
    scripts = [
        root / "scripts" / "verify_vault_final_parity.py",
        root / "scripts" / "verify_audit1_pass2_parity.py",
    ]
    for script in scripts:
        print(f"=== Running {script.name} ===", flush=True)
        proc = subprocess.run([sys.executable, str(script)], check=False)
        if proc.returncode != 0:
            print(f"[ERROR] {script.name} exited with code {proc.returncode}", file=sys.stderr)
            return proc.returncode
    print("All weft-repair parity verifiers PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(verify_main())
