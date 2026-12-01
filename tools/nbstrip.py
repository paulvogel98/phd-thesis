"""Git clean filter: strip outputs and execution metadata from a Jupyter notebook.

Reads the notebook on stdin, writes the stripped notebook to stdout.
Only the copy stored in git is stripped; the working file keeps its outputs.
Registered in .git/config as filter "nbstrip" (see README.md).
"""
import json
import sys

nb = json.loads(sys.stdin.buffer.read().decode("utf-8"))
for cell in nb.get("cells", []):
    if cell.get("cell_type") == "code":
        cell["outputs"] = []
        cell["execution_count"] = None
    md = cell.get("metadata", {})
    for key in ("execution", "collapsed", "scrolled", "ExecuteTime"):
        md.pop(key, None)
nb.get("metadata", {}).pop("widgets", None)
out = json.dumps(nb, indent=1, sort_keys=True, ensure_ascii=False) + "\n"
sys.stdout.buffer.write(out.encode("utf-8"))
