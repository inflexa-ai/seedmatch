"""The conformance test of the Agent-Ready Package Standard 1.0."""

import ast
import re
from collections import Counter
from pathlib import Path

STANDARD_VERSION = "1.0"
RULES = (
    "NET-01",
    "NET-02",
    "NET-03",
    "NET-04",
    "RES-01",
    "RES-02",
    "RES-03",
    "RES-04",
    "RES-05",
    "ENV-01",
    "ENV-02",
    "ENV-03",
    "ENV-04",
    "ENV-05",
    "ENV-06",
    "ENV-07",
    "ENV-08",
    "REQ-01",
    "REQ-02",
    "REQ-03",
    "REQ-04",
    "REQ-05",
    "ERR-01",
    "ERR-02",
    "ERR-03",
    "ERR-04",
    "ERR-05",
    "ERR-06",
    "ERR-07",
    "ERR-08",
    "OUT-01",
    "OUT-02",
    "OUT-03",
    "OUT-04",
    "OUT-05",
    "OUT-06",
    "DOC-01",
    "DOC-02",
    "DOC-03",
    "DOC-04",
    "DOC-05",
    "DOC-06",
    "API-01",
    "API-02",
    "API-03",
    "API-04",
)
INFLEXA_RULES = (
    "INF-01",
    "INF-02",
    "INF-03",
    "INF-04",
    "INF-05",
    "INF-06",
    "INF-07",
    "INF-08",
    "INF-09",
)
ROOT = Path(__file__).resolve().parents[1]
TEST_FILES = "tests/**/test_*.py"

PART_1 = "Part 1"
PART_2 = "Part 2: Inflexa"
MAX_SHOWN = 20
INFLEXA_FORM = "`inflexa-ai/inflexa@<commit>:<path>`"
ROW_FORMS = "| <rule> | obeys | <proof> | or | <rule> | not applicable | <reason> |"
STATUSES = ("obeys", "not applicable")
DEFINITIONS = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)
AREAS = "|".join(sorted({rule[:3].lower() for rule in RULES + INFLEXA_RULES}))

_TITLE = re.compile(r"^# Agent-Ready Package Standard (\S+)$")
_FENCE = re.compile(r"^ {0,3}(`{3,}|~{3,})")
_HEADING = re.compile(r"^ {0,3}#{1,6}\s+(.*?)(?:\s+#+)?\s*$")
_SEPARATOR = re.compile(r"^:?-+:?$")
_RULE = re.compile(r"^[A-Z]{3}-\d{2}$")
_PATH = re.compile(r"^`([^`:#\s]+)((?:::\w+(?:\[[^\]`]*\])?)*)(?:#([\w-]+))?`$")
_INFLEXA = re.compile(r"^`inflexa-ai/inflexa@[0-9a-f]{7,40}:[^`\s]+`$")
_TEST_ID = re.compile(rf"^test_({AREAS})_(\d{{2}})(?:_|$)")


def _assert_none(problems):
    shown = problems[:MAX_SHOWN]
    if len(problems) > MAX_SHOWN:
        shown.append(f"... and {len(problems) - MAX_SHOWN} more")
    assert not problems, "\n".join(shown)


def _read(path):
    return path.read_text(encoding="utf-8-sig")


def _prose(path):
    """Yield each line of a Markdown file outside a fenced code block."""
    fence = ""
    for line in _read(path).splitlines():
        if fence:
            closer = line.strip()
            if set(closer) == {fence[0]} and len(closer) >= len(fence):
                fence = ""
            continue
        opener = _FENCE.match(line)
        if opener:
            fence = opener.group(1)
            continue
        yield line


def _cells(line):
    return [cell.strip() for cell in line.strip().strip("|").split("|")]


def _tables():
    """Return the rows (rule, status, proof) of each section of AGENT-READY.md."""
    tables, current, problems = {}, None, []
    for line in _prose(ROOT / "AGENT-READY.md"):
        if line.startswith("## "):
            current = tables.setdefault(line[3:].strip(), [])
            continue
        if current is None or not line.lstrip().startswith("|"):
            continue
        cells = _cells(line)
        if [cell.lower() for cell in cells] == ["rule", "status", "proof"]:
            continue
        if all(_SEPARATOR.match(cell) for cell in cells):
            continue
        if len(cells) == 3 and _RULE.match(cells[0]) and cells[1] in STATUSES and cells[2]:
            current.append(tuple(cells))
        else:
            problems.append(f"the row {line.strip()!r} is not valid; expected {ROW_FORMS}")
    _assert_none(problems)
    return tables


def _parse(path):
    return ast.parse(_read(path), str(path))


def _defines(path, names):
    """Return True if the file defines the names, each name inside the definition before it."""
    scope = _parse(path).body
    for name in names:
        found = [node for node in scope if isinstance(node, DEFINITIONS) and node.name == name]
        if not found:
            return False
        scope = found[0].body
    return True


def _anchors(path):
    """Return the anchor of each Markdown heading, as GitHub makes it."""
    anchors, counts = set(), Counter()
    for line in _prose(path):
        heading = _HEADING.match(line)
        if heading:
            slug = re.sub(r"[^\w\- ]", "", heading.group(1).lower()).replace(" ", "-")
            anchors.add(f"{slug}-{counts[slug]}" if counts[slug] else slug)
            counts[slug] += 1
    return anchors


def _path_problems(rule, proof, name, suffix, anchor):  # noqa: PLR0911
    path = (ROOT / name).resolve()
    if not path.is_relative_to(ROOT):
        return [f"{rule} has the proof {proof}, but {name} is outside the repository"]
    if not path.exists():
        return [f"{rule} has the proof {proof}, but {name} does not exist"]
    if suffix:
        if path.suffix != ".py":
            return [f"{rule} has the proof {proof}, but {name} is not a Python file"]
        names = [re.sub(r"\[.*\]$", "", part) for part in suffix.split("::")[1:]]
        try:
            defined = _defines(path, names)
        except SyntaxError as error:
            return [f"{rule} has the proof {proof}, but {name} does not parse: {error.msg}"]
        if not defined:
            missing = "::".join(names)
            return [f"{rule} has the proof {proof}, but {name} has no definition {missing}"]
    if anchor and not (path.is_file() and anchor in _anchors(path)):
        return [f"{rule} has the proof {proof}, but {name} has no heading for #{anchor}"]
    return []


def test_the_file_names_the_version():
    lines = _read(ROOT / "AGENT-READY.md").splitlines()
    first = lines[0] if lines else ""
    title = _TITLE.match(first)
    expected = f"# Agent-Ready Package Standard {STANDARD_VERSION}"
    assert title, f"the first line {first!r} is not valid; expected {expected!r}"
    assert title.group(1) == STANDARD_VERSION, (
        f"version {title.group(1)} is not valid; expected {STANDARD_VERSION}"
    )


def test_each_rule_has_one_row():
    tables = _tables()
    expected = {PART_1: RULES}
    if PART_2 in tables:
        expected[PART_2] = INFLEXA_RULES
    problems = []
    for section, section_rules in expected.items():
        counts = Counter(rule for rule, _, _ in tables.get(section, []))
        for rule in section_rules:
            if counts[rule] != 1:
                count = "no row" if not counts[rule] else f"{counts[rule]} rows"
                problems.append(f"{rule} has {count} in the section {section!r}; expected 1")
        problems += [
            f"{rule} is not a rule of the section {section!r} of version {STANDARD_VERSION}"
            for rule in counts
            if rule not in section_rules
        ]
    _assert_none(problems)


def test_each_proof_path_exists():
    tables = _tables()
    problems = []
    for section in (PART_1, PART_2):
        for rule, status, proof in tables.get(section, []):
            if status != "obeys":
                continue
            path = _PATH.match(proof)
            if path:
                problems += _path_problems(rule, proof, *path.groups())
            elif section == PART_1:
                problems.append(
                    f"{rule} has the proof {proof}; expected a path of the package in a code span"
                )
    _assert_none(problems)


def test_each_rule_id_of_a_test_name_has_a_row():
    tables = _tables()
    statuses = {
        rule: status for section in (PART_1, PART_2) for rule, status, _ in tables.get(section, [])
    }
    problems = []
    for path in sorted(ROOT.glob(TEST_FILES)):
        where = path.relative_to(ROOT).as_posix()
        try:
            tree = _parse(path)
        except SyntaxError as error:
            problems.append(f"{where} does not parse as Python: {error.msg} at line {error.lineno}")
            continue
        names = {node.name for node in ast.walk(tree) if isinstance(node, DEFINITIONS)}
        for name in sorted(names):
            match = _TEST_ID.match(name)
            if not match:
                continue
            rule = f"{match.group(1).upper()}-{match.group(2)}"
            if rule not in statuses:
                problems.append(f"{rule} has no row, but {where} has the test {name}")
            elif statuses[rule] != "obeys":
                status = statuses[rule]
                problems.append(f"{rule} has the status {status}, but {where} has the test {name}")
    _assert_none(problems)


def test_each_inflexa_row_has_the_form_of_a_proof():
    problems = [
        (
            f"{rule} has the proof {proof}; expected {INFLEXA_FORM} "
            "or a path of the package in a code span"
        )
        for rule, status, proof in _tables().get(PART_2, [])
        if status == "obeys" and not (_INFLEXA.match(proof) or _PATH.match(proof))
    ]
    _assert_none(problems)
