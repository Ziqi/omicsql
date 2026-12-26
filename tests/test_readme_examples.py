"""Execute every code and CLI block in README.md and README.zh-CN.md to prevent doc drift."""

from __future__ import annotations

import importlib.util
import re
import shlex
from pathlib import Path

import pytest

from omicsql.cli import main as cli_main

ROOT = Path(__file__).resolve().parent.parent
HAS_DUCKDB_EXTRA = (
    importlib.util.find_spec("duckdb") is not None and importlib.util.find_spec("pyarrow") is not None
)
_FENCE_RE = re.compile(r"```(?P<lang>python|bash)\n(?P<body>.*?)```", re.DOTALL)


def _iter_code_blocks(readme_path: Path) -> list[tuple[str, str]]:
    text = readme_path.read_text(encoding="utf-8")
    return [(m.group("lang"), m.group("body").strip()) for m in _FENCE_RE.finditer(text)]


@pytest.mark.parametrize("readme_name", ["README.md", "README.zh-CN.md"])
def test_readme_has_no_em_dash_or_emoji(readme_name: str) -> None:
    text = (ROOT / readme_name).read_text(encoding="utf-8")
    assert "\u2014" not in text, f"Em-dash found in {readme_name}"
    for ch in text:
        cp = ord(ch)
        assert not (0x1F300 <= cp <= 0x1FAFF or 0x2600 <= cp <= 0x27BF), f"Emoji U+{cp:04X} in {readme_name}"


@pytest.mark.parametrize("readme_name", ["README.md", "README.zh-CN.md"])
def test_readme_python_and_cli_examples_execute(readme_name: str, capsys) -> None:
    blocks = _iter_code_blocks(ROOT / readme_name)
    executed_py = 0
    executed_cli = 0

    for lang, body in blocks:
        if lang == "python":
            needs_duckdb = "import duckdb" in body or "omicsql.duckdb" in body
            if needs_duckdb and not HAS_DUCKDB_EXTRA:
                continue
            exec(compile(body, f"{readme_name}:python", "exec"), {})
            executed_py += 1
        elif lang == "bash":
            for raw_line in body.splitlines():
                line = raw_line.strip()
                if not line or line.startswith("#") or line.startswith("pip "):
                    continue
                tokens = shlex.split(line)
                if tokens and tokens[0] == "omicsql":
                    rc = cli_main(tokens[1:])
                    capsys.readouterr()
                    assert rc == 0, f"README CLI example failed ({readme_name}): {line}"
                    executed_cli += 1

    assert executed_py >= (2 if HAS_DUCKDB_EXTRA else 1)
    assert executed_cli >= 3
