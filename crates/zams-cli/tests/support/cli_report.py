"""Read complete result/3 tables for numerical CLI oracles."""
import json
from pathlib import Path
import subprocess
import tempfile


def run_report(args, **kwargs):
    if "--json" not in args:
        return subprocess.run(args, **kwargs)
    with tempfile.TemporaryDirectory() as work:
        path = Path(work).resolve() / "result.json"
        command = [arg for arg in args if arg != "--json"]
        output = subprocess.run([*command, "-o", path], **kwargs)
        if output.returncode not in (0, 5):
            return output
        doc = json.loads(path.read_text())
        assert doc["schema"] == "zams.result/3" and not doc["truncated"]
        if output.returncode and not doc["runs"]:
            return output
        run, = doc["runs"]
        table = run["table"]
        assert not table["truncated"] and len(table["rows"]) == table["total_rows"]
        table["columns"] = [column["name"] for column in table["columns"]]
        text = json.dumps(table)
        output.stdout = text if kwargs.get("text") else text.encode()
        return output
