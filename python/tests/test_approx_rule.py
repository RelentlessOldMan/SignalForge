"""pytest.approx adds abs=1e-12 unless given one, which hides a stated relative tolerance below
it; every approx that gives rel gives abs too (docs/testing.md, Tolerances)."""

import ast
import pathlib


def test_every_approx_with_rel_gives_abs() -> None:
    bad = []
    for path in sorted(pathlib.Path(__file__).parent.glob("*.py")):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "approx"
            ):
                names = {k.arg for k in node.keywords}
                if "rel" in names and "abs" not in names:
                    bad.append(f"{path.name}:{node.lineno}")
    assert bad == []
