from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]

def test_manuscript_source_has_clean_math_and_author_metadata():
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "validate_manuscript.py"), str(ROOT / "manuscript.md")],
        cwd=ROOT, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
