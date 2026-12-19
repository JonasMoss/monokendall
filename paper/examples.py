"""Run from paper/. Requires openpyxl and pyarrow. Only aggregate results go into Git."""
import csv
import hashlib
import io
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile
import openpyxl
import pyarrow.feather as ft

root = Path("build/data")
root.mkdir(parents=True, exist_ok=True)

def obtain(name, url, check):
    path = root / name
    if not path.exists():
        with urlopen(url, timeout=90) as src:
            path.write_bytes(src.read())
    assert hashlib.sha256(path.read_bytes()).hexdigest() == check.lower()
    return path

book = obtain("grammar.feather",
    "https://raw.githubusercontent.com/langcog/wordbank-book/859392a25660f7253c5f4b9ec1f1efc3eb4409b7/data/grammar/grammar_summary.feather",
    "F169FD09D5C4C7A901A8906EE0A622A7CAA1984A9805C389230D81A03974E2BD")
rows = [r for r in ft.read_table(book).to_pylist()
        if r["language"] == "Danish" and r["form"] == "WS"
        and r["coded_type"] == "combine" and r["num_items"] == 1]
assert len(rows) == len({r["data_id"] for r in rows}) == 3606
with (root/"danish.csv").open("w",newline="") as f:
    w = csv.writer(f)
    w.writerow(["words","combines","months"])
    w.writerows((r["production"],r["positive"],r["age"]) for r in rows)

grades = obtain("grades.zip","https://archive.ics.uci.edu/static/public/320/student+performance.zip",
    "82AE9D66437B9808DF42E8C89D2BB179C46E9CFBCF06F38ABC1D20B3B747E177")
with ZipFile(io.BytesIO(ZipFile(grades).read("student.zip"))) as z:
    for course in ("por","mat"):
        name = "student-"+course+".csv"
        (root/name).write_bytes(z.read(name))

lineups = obtain("rnpb8","https://osf.io/download/rnpb8/",
    "107860D26D891DE1B819AA21A95CD118CEB83629AEE1F4578C3A2D22B7A16C58")
wb = openpyxl.load_workbook(io.BytesIO(lineups.read_bytes()),read_only=True,data_only=True)
records = list(wb["Simultaneous Data"].values)
assert records[0][6]=="SIM DECISION CODED" and records[0][10]=="SIM_CONF"
assert len({r[0] for r in records[1:]}) == len(records)-1 == 2773
with (root/"witness.csv").open("w",newline="") as f:
    w = csv.writer(f)
    w.writerow(["confidence","correct","decision"])
    for r in records[1:]:
        present, decision = int(r[4]), int(r[6])
        assert decision in (0,1,2) and present in (0,1)
        # Include filler choices. Count a hit or a correct rejection as correct.
        correct = decision==1 or (decision==0 and present==0)
        assert correct == ("1" in (r[7], r[8]))
        w.writerow([int(r[10]),int(correct),decision])
