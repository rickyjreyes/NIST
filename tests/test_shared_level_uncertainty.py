"""Execute synthetic-only audit identity checks within the existing Python CI suite."""
from pathlib import Path
import subprocess
import sys


def test_mathematical_audit_identities():
    root = Path(__file__).resolve().parents[1]
    subprocess.run(
        [sys.executable, str(root / "validation/atomic_signatures/shared_level_covariance_check.py")],
        cwd=root,
        check=True,
        timeout=30,
    )
