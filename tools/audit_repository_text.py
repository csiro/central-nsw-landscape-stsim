"""
Report potentially private, sensitive, or temporary text in repository files.

This utility reviews publication-facing text files. Findings require manual
review because valid documentation may intentionally contain terms such as
test, diagnostic, or historical.
"""

from pathlib import Path
import re


PROJECT_ROOT = Path(__file__).resolve().parents[1]

TEXT_SUFFIXES = {
    ".py",
    ".r",
    ".R",
    ".md",
    ".txt",
    ".yml",
    ".yaml",
    ".cff",
    ".csv",
}

TEXT_FILENAMES = {
    ".gitignore",
    "LICENSE",
    "CITATION.cff",
    "README",
    "README.md",
}

EXCLUDED_DIRECTORIES = {
    ".git",
    ".pytest_cache",
    ".spyproject",
    ".ipynb_checkpoints",
    ".Rproj.user",
    "__pycache__",
    "data",
    "figures",
    "model",
}

EXCLUDED_FILENAMES = {
    "repository_inventory.txt",
    "audit_repository_text.py",
}

CHECKS = [
    (
        "Windows drive path",
        re.compile(
            r"(?i)\b[A-Z]:[\\/]"
        ),
    ),
    (
        "UNC or network path",
        re.compile(
            r"\\\\[^\\\s]+\\[^\\\s]+"
        ),
    ),
    (
        "CSIRO network location",
        re.compile(
            r"(?i)fs1-cbr|nexus\.csiro\.au|af-sandpit"
        ),
    ),
    (
        "Potential username",
        re.compile(
            r"(?i)\bsze015\b|Katrina"
        ),
    ),
    (
        "Potential credential",
        re.compile(
            r"(?i)\bapi[_ -]?key\b|"
            r"\baccess[_ -]?token\b|"
            r"\bclient[_ -]?secret\b|"
            r"\bpassword\s*="
        ),
    ),
    (
        "Exploratory marker",
        re.compile(
            r"(?i)\bmore test\b|"
            r"\bold sloppy\b|"
            r"\btemporary workaround\b|"
            r"\bdebug only\b|"
            r"\bdo not publish\b"
        ),
    ),
]


def should_scan(path):
    """Return True for publication-facing text files."""

    relative_path = path.relative_to(PROJECT_ROOT)

    if any(
        part in EXCLUDED_DIRECTORIES
        for part in relative_path.parts
    ):
        return False

    if path.name in EXCLUDED_FILENAMES:
        return False

    if path.name in TEXT_FILENAMES:
        return True

    return path.suffix in TEXT_SUFFIXES


def collect_repository_files():
    """Collect publication-facing repository files."""

    files = []

    for path in PROJECT_ROOT.rglob("*"):
        if path.is_file() and should_scan(path):
            files.append(path)

    return sorted(files)


def scan_file(path):
    """Return potential findings for one text file."""

    try:
        text = path.read_text(
            encoding="utf-8"
        )
    except UnicodeDecodeError:
        text = path.read_text(
            encoding="utf-8",
            errors="replace",
        )

    findings = []
    relative_path = path.relative_to(PROJECT_ROOT)

    for line_number, line in enumerate(
        text.splitlines(),
        start=1,
    ):
        for label, pattern in CHECKS:
            if pattern.search(line):
                findings.append(
                    {
                        "path": relative_path,
                        "line": line_number,
                        "label": label,
                        "text": line.strip(),
                    }
                )

    return findings


def main():
    """Run the repository text audit."""

    repository_files = collect_repository_files()
    findings = []

    for path in repository_files:
        findings.extend(
            scan_file(path)
        )

    print(
        "Repository files checked:",
        len(repository_files),
    )
    print(
        "Potential findings:",
        len(findings),
    )

    if not findings:
        print(
            "No potential publication issues were found."
        )
        return

    print()
    print("Potential publication issues")
    print("----------------------------")

    for finding in findings:
        print(
            f"{finding['path']}:"
            f"{finding['line']} "
            f"[{finding['label']}]"
        )
        print(
            "  "
            + finding["text"]
        )


if __name__ == "__main__":
    main()
