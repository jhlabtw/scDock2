"""Turn the CSV from Get_CAS_from_compound_name.py into fda.txt.

Keeps the unique "Parent CAS" values, drops the leading ' that the script adds
(so Excel keeps them as text) and the rows with no parent CAS ("Not found" or
"Error"), and sorts them the way the original fda.txt is sorted (as text,
ignoring the hyphens).

    python csv_to_fda_txt.py fda_compounds.csv fda.txt

Run on the original scDock's FDA_202509_compounds.xlsx (saved as CSV), this
gives back the original fda.txt exactly (1829 CAS numbers).
"""
import csv
import re
import sys

CAS_RE = re.compile(r"^\d{2,7}-\d{2}-\d$")

src, dst = sys.argv[1], sys.argv[2]
with open(src, encoding="utf-8", newline="") as f:
    cas = {row["Parent CAS"].lstrip("'") for row in csv.DictReader(f)}
cas = sorted((c for c in cas if CAS_RE.match(c)), key=lambda c: c.replace("-", ""))
with open(dst, "w") as f:
    f.write("\n".join(cas) + "\n")
print(f"{len(cas)} CAS numbers -> {dst}")
