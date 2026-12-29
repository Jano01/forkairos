"""Module dependency graph of forkairos, from its imports (docs/desarrollo/GUIA_DESARROLLO.md).

    python verification/module_graph.py [src/forkairos] > graph.mmd

Prints a Mermaid graph: one edge per internal import, deferred imports (inside a function)
dashed. Third-party imports are listed per module as a comment at the end.
"""
import ast
import sys
from pathlib import Path

root = Path(sys.argv[1] if len(sys.argv) > 1 else "src/forkairos")
STDLIB = set(sys.stdlib_module_names)
edges, external = set(), {}


def name_of(p: Path) -> str:
    parts = p.relative_to(root.parent).with_suffix("").parts
    return ".".join(parts[1:-1] if parts[-1] == "__init__" else parts[1:]) or "forkairos"


modules = {name_of(p): p for p in root.rglob("*.py")}
for mod, p in sorted(modules.items()):
    tree = ast.parse(p.read_text(encoding="utf-8"))
    top = {id(n) for n in tree.body}
    ext = set()
    for n in ast.walk(tree):
        targets = []
        if isinstance(n, ast.ImportFrom) and n.module:
            if n.module.startswith("forkairos"):
                base = n.module[len("forkairos."):] if n.module != "forkairos" else ""
                for a in n.names:
                    full = f"{base}.{a.name}".strip(".")
                    targets.append(full if full in modules else base or "forkairos")
            elif not n.level:
                ext.add(n.module.split(".")[0])
        elif isinstance(n, ast.Import):
            for a in n.names:
                if a.name.startswith("forkairos"):
                    targets.append(a.name[len("forkairos."):])
                else:
                    ext.add(a.name.split(".")[0])
        for t in targets:
            if t and t != mod and t in modules:
                edges.add((mod, t, id(n) in top or isinstance(n, ast.ImportFrom) and id(n) in top))
    external[mod] = sorted(ext - STDLIB - {"__future__"})

deferred = set()
for mod, p in modules.items():
    tree = ast.parse(p.read_text(encoding="utf-8"))
    top_nodes = {id(n) for n in tree.body}
    for n in ast.walk(tree):
        if isinstance(n, ast.ImportFrom) and n.module and n.module.startswith("forkairos") and id(n) not in top_nodes:
            for a in n.names:
                base = n.module[len("forkairos."):] if n.module != "forkairos" else ""
                full = f"{base}.{a.name}".strip(".")
                deferred.add((mod, full if full in modules else base))

print("graph LR")
for a, b in sorted({(a, b) for a, b, _ in edges}):
    arrow = "-.->" if (a, b) in deferred else "-->"
    print(f"  {a.replace('.', '_')}[{a}] {arrow} {b.replace('.', '_')}[{b}]")
print("%% third-party imports per module:")
for mod, ext in sorted(external.items()):
    if ext:
        print(f"%%   {mod}: {', '.join(ext)}")
