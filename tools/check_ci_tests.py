"""Fail when a tests/test_*.py file is not named in any workflow under .github/workflows (learning log, 2027-01-01:
test_m7 and five other test files were never run by CI because ci.yml lists test files explicitly)."""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]


def missing(root=ROOT):
    named = set()
    for wf in (root / ".github" / "workflows").glob("*.y*ml"):
        named |= set(re.findall(r"tests/(test_\w+\.py)", wf.read_text()))
    return sorted(p.name for p in (root / "tests").glob("test_*.py") if p.name not in named)


if __name__ == "__main__":
    m = missing()
    for name in m:
        print(f"tests/{name} is not run by any workflow")
    print(f"{len(m)} test file(s) missing from CI" if m else "every tests/test_*.py is named in a workflow")
    sys.exit(1 if m else 0)
