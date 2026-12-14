"""COI distances among all taxa of the phylogenetic analysis (Supplementary material 5).

The K2P distances are calculated with MEGA-CC (megacc; Kimura 2-parameter model, pairwise
deletion; settings in script/K2P_pairwise.mao) on the alignment of Supplementary
material 3; this script runs megacc and summarises its distance matrix in one table, one row
per taxon (all taxa of Fig. 15: Oeneis species, Oeneis sp., and the other genera).
Nearest species are searched among the named Oeneis species only.

Place this script in script/.
Input : data/Supplementary_material_3_alignment.fasta
            the 249 aligned sequences (481 bp) used for Fig. 15
        script/K2P_pairwise.mao       MEGA analysis options
Output: results/megacc/K2P.meg   (megacc output;
            K2P.meg is also read by script/2_table2_coi_summary.py)
        results/Supplementary_material_5/
          Supplementary_material_5.xlsx                 one table (header in the first row)
          Supplementary_material_5_data_dictionary.csv  (Supplementary material, Column, Definition)
          Supplementary_material_5_description.csv      (Supplementary material, Item, Text)

Usage : python3 script/1_supplementary5_distances.py
"""
import argparse, csv, re, statistics, subprocess
from pathlib import Path
from collections import Counter
from openpyxl import Workbook
from openpyxl.cell.rich_text import CellRichText, TextBlock
from openpyxl.cell.text import InlineFont
from openpyxl.styles import Font

ROOT = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser()
p.add_argument("--mao", default=str(ROOT / "script/K2P_pairwise.mao"))
p.add_argument("--megacc-dir", default=str(ROOT / "results/megacc"))
p.add_argument("--alignment", default=str(ROOT / "data/Supplementary_material_3_alignment.fasta"))
p.add_argument("--out-xlsx", default=str(ROOT / "results/Supplementary_material_5/Supplementary_material_5.xlsx"))
a = p.parse_args()

SUPPLEMENT_NO = "5"
DICTIONARY_REF = "Supplementary material 6"   # the supplementary file with all column definitions
TITLE = "COI genetic distances among the taxa of the phylogenetic analysis (Fig. 15)"
DATA_TYPE = "xlsx"
REGION = ("481-bp COI region corresponding to positions 1678–2158 of the "
          "O. buddha mitochondrial genome (NC_066987)")
MIN_SITES = 385

# aligned sequences, named as in Supplementary material 3 (e.g. Oeneis_melissa_OESMJ001-26)
seqs, name = {}, None
for line in open(a.alignment, encoding="utf-8"):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:]; seqs[name] = []
    elif name:
        seqs[name].append(line.upper())
seqs = {k: "".join(v) for k, v in seqs.items()}

SYN = {"pseudosculda": "sculda"}
taxa = {}   # sequence name -> (taxon, sequence, source, named Oeneis species?)
for k, v in seqs.items():
    parts = k.split("_")                      # e.g. Oeneis_melissa_OESMJ001-26
    genus, ep, ident = parts[0], parts[1], parts[-1]
    src = ("ThisStudy" if ident.startswith("OESMJ")
           else "Public" if re.fullmatch(r"[A-Z]+\d+-\d+", ident) else "Reference")
    if genus == "Oeneis":
        ep = SYN.get(ep, ep)
    taxa[k] = (f"{genus} {ep}", v, src, genus == "Oeneis" and ep != "sp.")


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


# K2P distances: run MEGA-CC on the alignment, then read its matrix
Path(a.megacc_dir).mkdir(parents=True, exist_ok=True)
prefix = Path(a.megacc_dir) / "K2P"
for old in Path(a.megacc_dir).glob("K2P*"):          # no stale result from an earlier run
    old.unlink()
run = subprocess.run(["megacc", "-a", a.mao, "-d", a.alignment, "-o", str(prefix)],
                     capture_output=True, text=True)
Path(f"{prefix}_megacc.log").write_text(run.stdout + run.stderr, encoding="utf-8")
if not Path(f"{prefix}.meg").exists():
    print((run.stdout + run.stderr)[-3000:])
    raise SystemExit(f"megacc failed (exit status {run.returncode}); log: {prefix}_megacc.log")
mega_names, mega = read_meg(f"{prefix}.meg")
missing = [k for k in taxa if k not in mega_names]
if missing:
    raise SystemExit(f"Not in the MEGA matrix: {missing[:5]} ... ({len(missing)})")


def sites(x, y):
    """Number of sites compared: both sequences have A, C, G or T (pairwise deletion)."""
    return sum(c1 in "ACGT" and c2 in "ACGT" for c1, c2 in zip(x, y))


keys = list(taxa)
dist = {}
for i in range(len(keys)):
    for j in range(i + 1, len(keys)):
        d = (mega[keys[i], keys[j]], sites(taxa[keys[i]][1], taxa[keys[j]][1]))
        dist[keys[i], keys[j]] = dist[keys[j], keys[i]] = d
all_sites = [L for _, L in dist.values()]

TIE = 1e-12
pct = lambda x: round(x * 100, 2)


def order(t):
    """Named Oeneis species first, then Oeneis sp., then the other genera."""
    genus, ep = t.split(" ", 1)
    return (0 if genus == "Oeneis" and ep != "sp." else 1 if genus == "Oeneis" else 2, t)


def analyse(subset):
    sp_of = {k: taxa[k][0] for k in subset}
    species = sorted(set(sp_of.values()), key=order)
    members = {s: [k for k in subset if sp_of[k] == s] for s in species}
    named = [k for k in subset if taxa[k][3]]          # candidates for the nearest species

    # per-specimen nearest heterospecific sequence(s), among the named Oeneis species
    near = {}
    for k in subset:
        best, partners, sites = 9.0, set(), 0
        for o in named:
            if sp_of[o] == sp_of[k]:
                continue
            d, L = dist[k, o]
            if d < best - TIE:
                best, partners, sites = d, {sp_of[o]}, L
            elif abs(d - best) <= TIE:
                partners.add(sp_of[o]); sites = max(sites, L)
        near[k] = (best, partners, sites)

    rows = []
    for s in species:
        ms = members[s]
        intra = [dist[x, y][0] for i, x in enumerate(ms) for y in ms[i + 1:]]
        mn = min(near[k][0] for k in ms)
        nearest = sorted(set().union(*(near[k][1] for k in ms if abs(near[k][0] - mn) <= TIE)))
        sites = max(near[k][2] for k in ms if abs(near[k][0] - mn) <= TIE)
        mx = max(intra) if intra else None

        ident = [k for k in ms if near[k][0] == 0]
        partner_n = Counter(p for k in ident for p in near[k][1])
        ident_sites = [dist[k, o][1] for k in ident for o in named
                       if sp_of[o] != s and dist[k, o][0] == 0]
        nd = [near[k][0] for k in ms]
        rows.append([
            s, len(ms), sum(taxa[k][2] == "ThisStudy" for k in ms),
            pct(statistics.mean(intra)) if intra else "–",
            pct(mx) if intra else "–",
            "; ".join(nearest), pct(mn),
            pct(statistics.median(nd)), pct(max(nd)), sites,
            ("Yes" if mn > mx else "No") if intra and taxa[ms[0]][3] else "–",
            len(ident), round(len(ident) / len(ms) * 100, 1),
            "; ".join(f"{p} ({n})" for p, n in sorted(partner_n.items(), key=lambda x: (-x[1], x[0])))
            or "–",
            f"{min(ident_sites)}–{max(ident_sites)}" if ident_sites else "–"])
    return rows


COLUMNS = {
    "Taxon": "Species (names of public sequences as recorded in BOLD/GenBank; O. pseudosculda "
             "treated as O. sculda), Oeneis sp., or a taxon of another genus.",
    "No. of sequences": "Number of sequences of the taxon in the analysis.",
    "No. of sequences (this study)": "Number of these sequences generated in this study.",
    "Mean intraspecific K2P distance (%)": "Mean distance between sequences of the taxon. "
                                           "–: only one sequence.",
    "Maximum intraspecific K2P distance (%)": "Maximum distance between sequences of the taxon. "
                                              "–: only one sequence.",
    "Nearest species": "Named Oeneis species yielding the minimum pairwise K2P distance to the "
                       "taxon. All species with the same minimum distance are listed. Oeneis sp. "
                       "and the other genera are not used as nearest species.",
    "Minimum interspecific K2P distance (%)": "Smallest distance between a sequence of the taxon "
                                              "and a sequence of another named Oeneis species.",
    "Median nearest heterospecific K2P distance (%)":
        "For each sequence, the minimum K2P distance to any sequence of another named Oeneis "
        "species was calculated; the median of these values over the sequences of the taxon.",
    "Maximum nearest heterospecific K2P distance (%)": "The maximum of the same values.",
    "Maximum sites compared at minimum distance":
        "Among the sequence pairs giving the minimum interspecific distance, the largest number "
        "of sites compared.",
    "Barcode gap": "Yes: the minimum interspecific distance exceeds the maximum intraspecific "
                   "distance. No: it is equal to or smaller. –: only one sequence, or not a "
                   "named Oeneis species.",
    "No. of sequences identical to another species":
        "Number of sequences showing zero nucleotide differences, across the sites compared, "
        "from at least one sequence of another named Oeneis species. Each sequence is counted "
        "only once.",
    "Sequences identical to another species (%)": "The above number divided by the number of "
                                                  "sequences of the taxon, × 100.",
    "Matching species (no. of sequences of this taxon identical to it)":
        "Species with identical sequences. Numbers in parentheses are the numbers of sequences "
        "of the taxon identical to a sequence of each listed species. A sequence may match more "
        "than one species. –: none.",
    "Sites compared in matching pairs (range)": "Range of the number of sites compared in the "
                                                "identical sequence pairs. –: none.",
}
HEAD = list(COLUMNS)

rows = analyse(keys)
n_named = sum(t[3] for t in taxa.values())
NOTE = (f"{REGION}; the same alignment as Fig. 15 (Supplementary material 3): {len(keys)} "
        f"sequences containing at least {MIN_SITES} unambiguous nucleotide sites (80% of the "
        "region), of which "
        f"{sum(t[2] == 'ThisStudy' for t in taxa.values())} were generated in this study. "
        "Kimura 2-parameter (K2P) distances were calculated with MEGA12 (MEGA-CC). Sites with a "
        "gap or an ambiguous base in either sequence were excluded from each pairwise comparison; "
        f"the number of sites compared per sequence pair ranged from {min(all_sites)} to "
        f"{max(all_sites)}. One row per taxon; nearest species were searched among the {n_named} "
        "sequences of named Oeneis species. Distances among the Mongolian sequences of this study "
        f"are summarised in Table 2. Column definitions are given in {DICTIONARY_REF}.")

# scientific names in italics (genus alone, or genus/abbreviation + epithet)
GENERA = sorted({t[0].split()[0] for t in taxa.values()}, key=len, reverse=True)
EPITHETS = sorted({t[0].split()[1] for t in taxa.values() if not t[0].endswith(" sp.")}
                  | {"buddha", "pseudosculda"}, key=len, reverse=True)
NAME_RE = re.compile(r"\b(?:%s|O\.) (?:%s)\b|\b(?:%s)\b"
                     % ("|".join(GENERA), "|".join(EPITHETS), "|".join(GENERA)))


def italicize(cell, bold=False):
    text = cell.value
    if not isinstance(text, str) or not NAME_RE.search(text):
        return
    parts, last = [], 0
    for m in NAME_RE.finditer(text):
        if m.start() > last:
            parts.append(TextBlock(InlineFont(rFont="Cambria", b=bold), text[last:m.start()]))
        parts.append(TextBlock(InlineFont(rFont="Cambria", b=bold, i=True), m.group()))
        last = m.end()
    if last < len(text):
        parts.append(TextBlock(InlineFont(rFont="Cambria", b=bold), text[last:]))
    cell.value = CellRichText(parts)


wb = Workbook()
ws = wb.active
ws.title = "Distances"
ws.append(HEAD)
for r in rows:
    ws.append(r)
for c in ws[1]:
    c.font = Font(name="Cambria", bold=True)
for row in ws.iter_rows(min_row=2):
    for c in row:
        c.font = Font(name="Cambria")
        italicize(c)
        if isinstance(c.value, float):
            c.number_format = "0.0" if ws.cell(1, c.column).value.startswith("Sequences identical") else "0.00"
ws.freeze_panes = "B2"
for col in ws.columns:
    ws.column_dimensions[col[0].column_letter].width = min(
        45, max(10, max(len(str(c.value or "")) for c in col) + 2))
out = Path(a.out_xlsx).parent
out.mkdir(parents=True, exist_ok=True)
wb.save(a.out_xlsx)


def write_csv(path, head, data):
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(head)
        w.writerows(data)


dictionary = out / "Supplementary_material_5_data_dictionary.csv"
write_csv(dictionary, ["Supplementary material", "Column", "Definition"],
          [[SUPPLEMENT_NO, h, d] for h, d in COLUMNS.items()])
description = out / "Supplementary_material_5_description.csv"
write_csv(description, ["Supplementary material", "Item", "Text"],
          [[SUPPLEMENT_NO, "Title", TITLE],
           [SUPPLEMENT_NO, "Data type", DATA_TYPE],
           [SUPPLEMENT_NO, "Explanation note", NOTE]])

print(f"{len(keys)} sequences ({sum(t[2] == 'ThisStudy' for t in taxa.values())} this study), "
      f"{len(rows)} taxa -> {a.out_xlsx}")
print(f"sites compared per pair: min {min(all_sites)}, max {max(all_sites)}")
print(f"Saved: {dictionary}\nSaved: {description}")