"""Main-text table: COI summary for the Mongolian Oeneis specimens sequenced in this study.

The K2P distances are those calculated with MEGA-CC (Kimura 2-parameter model, pairwise deletion)
on the alignment of Supplementary material 3 by script/1_supplementary5_distances.py (run it first);
BINs and countries come from Supplementary material 2.
Place this script in script/.
Input : results/megacc/K2P.meg (megacc output written by 1_supplementary5_distances.py)
        data/Supplementary_material_3_alignment.fasta (sequence names)
        data/Supplementary_material_2.xlsx (BIN and Country)
Output: results/Table_2/Table_2_COI_summary.xlsx (table and its footnote)

Usage : python3 script/2_table2_coi_summary.py
"""
import argparse, re
from pathlib import Path
from collections import Counter
from openpyxl import Workbook, load_workbook
from openpyxl.cell.rich_text import CellRichText, TextBlock
from openpyxl.cell.text import InlineFont
from openpyxl.styles import Alignment, Border, Font, Side

ROOT = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser()
p.add_argument("--sup2", default=str(ROOT / "data/Supplementary_material_2.xlsx"))
p.add_argument("--meg", default=str(ROOT / "results/megacc/K2P.meg"))
p.add_argument("--alignment", default=str(ROOT / "data/Supplementary_material_3_alignment.fasta"))
p.add_argument("--out-xlsx", default=str(ROOT / "results/Table_2/Table_2_COI_summary.xlsx"))
p.add_argument("--bin-date", default="7 December 2026", help="date of the BOLD download")
a = p.parse_args()

# ---- BINs and countries of this study's records (Supplementary material 2) ----
bin_of, country_of = {}, {}
sup2 = load_workbook(a.sup2, read_only=True).active.iter_rows(values_only=True)
head = next(sup2)
for r in sup2:
    r = dict(zip(head, r))
    if r["BOLD Process ID"]:
        country_of[r["BOLD Process ID"]] = r["Country"]
        bin_of[r["BOLD Process ID"]] = "" if r["BIN"] in (None, "–") else r["BIN"]

# ---- sequences (names as in Supplementary material 3, e.g. Oeneis_melissa_OESMJ001-26) ----
names = [l[1:].strip() for l in open(a.alignment, encoding="utf-8") if l.startswith(">")]
SYN = {"pseudosculda": "sculda"}
taxa = {}
for k in names:
    parts = k.split("_")                      # e.g. Oeneis_melissa_OESMJ001-26
    genus, ep, ident = parts[0], parts[1], parts[-1]
    if genus != "Oeneis" or ep == "sp.":
        continue
    taxa[k] = ("Oeneis " + SYN.get(ep, ep), "ThisStudy" if ident.startswith("OESMJ") else "Other")

# ---- K2P distances from MEGA-CC (lower-left matrix) ----
def read_meg(path):
    """Names and lower-left distance matrix of a MEGA distance file (.meg)."""
    names, mat, cols = [], {}, None
    for line in open(path, encoding="utf-8", errors="replace"):
        m = re.match(r"\s*\[\s*(\d+)\]\s*#(.+?)\s*$", line)
        if m:                                   # [  1] #Oeneis_melissa_OESMJ001-26
            names.append(m.group(2))
            continue
        m = re.match(r"\s*\[\s*(\d+(?:\s+\d+)+)\s*\]\s*$", line)
        if m:                                   # column header of a block: [ 1 2 3 ... ]
            cols = [int(x) for x in m.group(1).split()]
            continue
        m = re.match(r"\s*\[\s*(\d+)\]\s*(.*)$", line)
        if m and names:                         # [  5]   0.0000 0.0021 ...
            i, vals = int(m.group(1)), m.group(2).split()
            for j, v in zip(cols or range(1, len(vals) + 1), vals):
                if j < i:
                    mat[i, j] = float(v) if v not in ("?", "n/c") else float("nan")
    out = {}
    for (i, j), v in mat.items():
        out[names[i - 1], names[j - 1]] = out[names[j - 1], names[i - 1]] = v
    n = len(names)
    if len(mat) != n * (n - 1) // 2:
        raise SystemExit(f"{path}: expected {n * (n - 1) // 2} distances, read {len(mat)}")
    return names, out


mnames, D = read_meg(a.meg)
missing = [k for k in taxa if k not in mnames]
if missing:
    raise SystemExit(f"Not in the MEGA matrix: {missing[:5]} ... ({len(missing)})")

pid = lambda k: k.split("_")[-1]
mongolia = [k for k, v in taxa.items() if v[1] == "ThisStudy" and country_of.get(pid(k)) == "Mongolia"]
sp_of = {k: taxa[k][0] for k in taxa}

TIE = 1e-12
abbr = lambda s: s.replace("Oeneis ", "O. ")
rows = []
for s in sorted(set(sp_of[k] for k in mongolia)):
    ms = [k for k in mongolia if sp_of[k] == s]
    intra = [D[x, y] for i, x in enumerate(ms) for y in ms[i + 1:]]
    near = {}
    for k in ms:
        het = [(D[k, o], sp_of[o]) for o in mongolia if sp_of[o] != s]
        d = min(h[0] for h in het)
        near[k] = (d, {h[1] for h in het if abs(h[0] - d) <= TIE})
    mn = min(v[0] for v in near.values())
    nearest = sorted(set().union(*(v[1] for v in near.values() if abs(v[0] - mn) <= TIE)))
    n_match = sum(v[0] == 0 for v in near.values())
    bins = Counter(bin_of.get(pid(k), "") for k in ms)
    rows.append([
        s, len(ms),
        "; ".join(f"{b.replace('BOLD:', '') or 'n.a.'} ({n})"
                  for b, n in sorted(bins.items(), key=lambda x: (x[0] == "", -x[1], x[0]))),
        f"{max(intra) * 100:.2f}" if intra else "–",
        f"{'; '.join(abbr(x) for x in nearest)} ({mn * 100:.2f})",
        n_match])

HEAD = ["Species", "n", "BIN (n)", "Max. intra (%)",
        "Nearest species (min. inter, %)", "Shared"]
TITLE = ("Table 2. COI barcode summary of the Oeneis specimens from Mongolia "
         "sequenced in this study.")
NOTE = (f"n, number of COI-5P sequences; BIN, Barcode Index Number assigned by BOLD Systems "
        f"(as of {a.bin_date}; given without the prefix \"BOLD:\"; n.a., not assigned); Max. intra, maximum intraspecific K2P distance; "
        "Nearest species, species with the minimum interspecific K2P distance (min. inter); "
        "Shared, number of sequences identical to at least one sequence of another species. "
        f"Distances were calculated among the {len(mongolia)} Mongolian sequences of this study "
        "in the 481-bp COI region used for Fig. 15 (K2P, MEGA12). Distances among all 249 "
        "sequences of Fig. 15 are given in Supplementary material 5.")

EPI = sorted({v[0].split()[1] for v in taxa.values()}, key=len, reverse=True)
NAME_RE = re.compile(r"(?:\bOeneis|\bO\.) (?:%s)\b|\bOeneis\b" % "|".join(EPI))


def put(cell, text, bold=False):
    cell.font = Font(name="Arial", size=9, bold=bold)
    cell.alignment = Alignment(wrap_text=True, vertical="top", horizontal="left")
    if not isinstance(text, str) or not NAME_RE.search(text):
        cell.value = text
        return
    parts, last = [], 0
    for m in NAME_RE.finditer(text):
        if m.start() > last:
            parts.append(TextBlock(InlineFont(rFont="Arial", sz=9, b=bold), text[last:m.start()]))
        parts.append(TextBlock(InlineFont(rFont="Arial", sz=9, b=bold, i=True), m.group()))
        last = m.end()
    if last < len(text):
        parts.append(TextBlock(InlineFont(rFont="Arial", sz=9, b=bold), text[last:]))
    cell.value = CellRichText(parts)


wb = Workbook()
ws = wb.active
ws.title = "Table"
put(ws.cell(1, 1), TITLE, bold=True)
ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=len(HEAD))
line = Side(style="thin")
for j, h in enumerate(HEAD, 1):
    put(ws.cell(2, j), h, bold=True)
    ws.cell(2, j).border = Border(top=line, bottom=line)
for i, r in enumerate(rows, 3):
    for j, v in enumerate(r, 1):
        put(ws.cell(i, j), v)
        if i == len(rows) + 2:
            ws.cell(i, j).border = Border(bottom=line)
put(ws.cell(len(rows) + 3, 1), NOTE)
ws.merge_cells(start_row=len(rows) + 3, start_column=1, end_row=len(rows) + 3, end_column=len(HEAD))
ws.row_dimensions[1].height = 26
ws.row_dimensions[len(rows) + 3].height = 75
for j, w in enumerate([14, 4, 20, 8, 24, 7], 1):
    ws.column_dimensions[ws.cell(2, j).column_letter].width = w
Path(a.out_xlsx).parent.mkdir(parents=True, exist_ok=True)
wb.save(a.out_xlsx)
print(f"{len(mongolia)} Mongolian sequences of this study, {len(rows)} species -> {a.out_xlsx}")