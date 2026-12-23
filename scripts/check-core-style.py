#!/usr/bin/env python3
"""Checks naming and documentation rules for Sources/spinswift/core.

This complements `swift-format lint`: Swift-format enforces formatting and public
documentation, while this script enforces the project's explicit physics-symbol
allowlist and internal documentation coverage.
"""

from __future__ import annotations

import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
CORE = ROOT / "Sources" / "spinswift" / "core"

# Conventional physics notation allowed as source identifiers.
# Keep this list in sync with CONSTRAINTS.md.
PHYSICS_SYMBOLS = {
    # Single-symbol and subscripted constants
    "α", "β", "γ", "δ", "ε", "ζ", "η", "θ", "κ", "λ", "μ", "ξ", "π", "ρ",
    "σ", "τ", "φ", "χ", "ψ", "ω", "Γ", "Δ", "Θ", "Λ", "Ξ", "Π", "Σ", "Φ",
    "Ψ", "Ω", "ℏ", "Δt", "ΔT", "μ_B", "μ_0", "k_B", "g_e", "τ_ls",
    # Conventional local shorthand for temperature and heat-capacity sub-systems
    "T", "Tc", "T_ref", "Te", "Ti", "Ts", "Ce", "Cp", "Cs", "Cp0", "Kb",
    "Gep", "N_os", "kB", "g", "n", "m", "h", "t", "r",
}

ASCII_LOWER_CAMEL = re.compile(r"^[a-z][A-Za-z0-9]*$")
UPPER_CAMEL_TYPE = re.compile(r"^[A-Z][A-Za-z0-9]*$")

FUNC_RE = re.compile(
    r"^\s*(?:(?:public|internal|private|fileprivate|open|static|class|mutating|override|"
    r"nonisolated|final|@\w+(?:\([^)]*\))?)\s+)*func\s+([A-Za-z_][A-Za-z0-9_]*)"
)
VAR_RE = re.compile(
    r"^\s*(?:(?:public|internal|private|fileprivate|open|static|lazy|weak|nonisolated|"
    r"@\w+(?:\([^)]*\))?)\s+)*(?:var|let)\s+([A-Za-z_][A-Za-z0-9_]*)\s*[:=]"
)
TYPE_RE = re.compile(
    r"^\s*(?:(?:public|internal|private|fileprivate|open|final|indirect|"
    r"@\w+(?:\([^)]*\))?)\s+)*(?:struct|enum|protocol|typealias|actor|"
    r"class(?!\s+(?:func|var|subscript|let)\b))\s+([A-Za-z_][A-Za-z0-9_]*)"
)
CASE_RE = re.compile(r"^\s*case\s+(.+)$")
INIT_RE = re.compile(
    r"^\s*(?:(?:public|internal|private|fileprivate|open|required|convenience|"
    r"override|nonisolated)\s+)*init\s*\([^)]*\)"
)
ACCESS_PRIVATE_RE = re.compile(r"\b(?:private|fileprivate)\b")
ACCESS_PUBLIC_RE = re.compile(r"\bpublic\b")
DECL_START_RE = re.compile(
    r"^\s*(?:(?:public|internal|private|fileprivate|open|static|class|final|mutating|"
    r"override|required|convenience|nonisolated|lazy|weak|@\w+(?:\([^)]*\))?)\s+)*"
    r"(?:func|var|let|init|subscript|struct|class|enum|protocol|typealias|extension)\b"
)
ATTR_RE = re.compile(r"^\s*@")
DOC_RE = re.compile(r"^\s*///")


def source_files(args: list[str]) -> list[pathlib.Path]:
    if args:
        return [pathlib.Path(a) for a in args]
    try:
        out = subprocess.check_output(
            ["git", "ls-files", "Sources/spinswift/core/*.swift"], cwd=ROOT
        ).decode()
        files = [ROOT / p for p in out.splitlines() if p.endswith(".swift")]
        if files:
            return sorted(files)
    except (OSError, subprocess.CalledProcessError):
        pass
    return sorted(p for p in CORE.glob("*.swift") if p.name != "ParallelSpinIntegration.swift")


def strip_line(line: str, in_block: bool) -> tuple[str, bool]:
    """Remove strings and comments well enough for brace/scope tracking."""
    out: list[str] = []
    i = 0
    n = len(line)
    while i < n:
        if in_block:
            end = line.find("*/", i)
            if end == -1:
                return "".join(out), True
            i = end + 2
            in_block = False
            continue
        if line.startswith("//", i):
            break
        if line.startswith("/*", i):
            in_block = True
            i += 2
            continue
        if line[i] == '"':
            # skip a simple single-line string (including interpolation)
            i += 1
            while i < n:
                if line[i] == "\\":
                    i += 2
                    continue
                if line[i] == '"':
                    i += 1
                    break
                i += 1
            continue
        out.append(line[i])
        i += 1
    return "".join(out), in_block


def split_top_level_commas(text: str) -> list[str]:
    """Split comma-separated items without splitting inside delimiters."""
    parts: list[str] = []
    depth = 0
    start = 0
    for index, char in enumerate(text):
        if char in "([{<":
            depth += 1
        elif char in ")]}>":
            depth = max(0, depth - 1)
        elif char == "," and depth == 0:
            parts.append(text[start:index])
            start = index + 1
    parts.append(text[start:])
    return parts


def has_doc_before(lines: list[str], index: int) -> bool:
    j = index - 1
    while j >= 0:
        s = lines[j].strip()
        if not s or ATTR_RE.match(lines[j]):
            j -= 1
            continue
        return bool(DOC_RE.match(lines[j]))
    return False


def check_file(path: pathlib.Path) -> list[str]:
    text = path.read_text()
    lines = text.splitlines()
    errors: list[str] = []

    if "Creative Commons Attribution-ShareAlike 4.0" not in "\n".join(lines[:5]):
        errors.append(f"{path}:1: [license] missing CC BY-SA license header")

    # Scope stack: 'func', 'type', 'other'
    scopes: list[str] = []
    in_block = False
    pending_func = False

    for lineno, line in enumerate(lines, 1):
        raw = line
        code, in_block = strip_line(line, in_block)
        stripped = code.strip()

        # Check declarations before updating braces for this line.
        m_type = TYPE_RE.match(raw)
        m_func = FUNC_RE.match(raw)
        m_var = VAR_RE.match(raw)
        m_case = CASE_RE.match(raw)
        m_init = INIT_RE.match(raw)

        in_func = any(scope != "type" for scope in scopes)
        is_private = bool(ACCESS_PRIVATE_RE.search(raw))

        if m_type:
            name = m_type.group(1)
            if not UPPER_CAMEL_TYPE.match(name):
                errors.append(f"{path}:{lineno}: [naming] type '{name}' must be UpperCamelCase")
        if m_func:
            name = m_func.group(1)
            if name not in PHYSICS_SYMBOLS and not ASCII_LOWER_CAMEL.match(name):
                errors.append(
                    f"{path}:{lineno}: [naming] function '{name}' must be lowerCamelCase "
                    "or an allowlisted physics symbol"
                )
        if m_var:
            name = m_var.group(1)
            if (
                not name.startswith("_")
                and name not in PHYSICS_SYMBOLS
                and not ASCII_LOWER_CAMEL.match(name)
            ):
                errors.append(
                    f"{path}:{lineno}: [naming] variable '{name}' must be lowerCamelCase "
                    "or an allowlisted physics symbol"
                )
        if m_case:
            for part in split_top_level_commas(m_case.group(1)):
                token = part.strip().split("(")[0].split("=")[0].strip()
                if not token or not re.match(r"^[A-Za-z_]", token):
                    continue
                name = token.split()[0]
                if name.startswith("`") and name.endswith("`"):
                    continue
                if (
                    name not in PHYSICS_SYMBOLS
                    and not ASCII_LOWER_CAMEL.match(name)
                ):
                    errors.append(
                        f"{path}:{lineno}: [naming] enum case '{name}' must be lowerCamelCase"
                    )

        # Documentation requirement for type/module-scope declarations.
        decl_kind = None
        if m_type:
            decl_kind = "type"
        elif m_init or (m_func and not m_func.group(1).startswith("_")) or m_var:
            decl_kind = "member"
        if (
            decl_kind
            and not in_func
            and not is_private
            and not has_doc_before(lines, lineno - 1)
        ):
            errors.append(
                f"{path}:{lineno}: [docs] missing '///' documentation comment"
            )

        # Update scope tracking.
        if m_type and not re.match(r"^\s*.*\btypealias\b", raw):
            pending_func = False
        if m_func or m_init or re.search(r"\bfunc\b", code):
            pending_func = "{" not in code

        opens = code.count("{")
        closes = code.count("}")
        if opens:
            # Determine kind for braces opened on this line. A function signature
            # can span lines and contain balanced closure default arguments, so only
            # consume the pending body brace when the line opens more scopes than it closes.
            if m_func or m_init or pending_func or re.search(r"\bfunc\b|\binit\b", code):
                kind = "func"
                if opens > closes:
                    pending_func = False
            elif m_type or re.match(r"^\s*.*\bextension\b", raw):
                kind = "type"
            else:
                kind = "other"
            for _ in range(opens):
                scopes.append(kind)
        for _ in range(closes):
            if scopes:
                scopes.pop()

    return errors


def main() -> int:
    files = source_files(sys.argv[1:])
    errors: list[str] = []
    for path in files:
        errors.extend(check_file(path))
    if errors:
        print("\n".join(errors))
        print(f"\n{len(errors)} core style violation(s) found.", file=sys.stderr)
        return 1
    print(f"Core naming and documentation checks passed ({len(files)} files).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
