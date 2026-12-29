#!/usr/bin/env python3
"""
Re-summarise default PHoeNIx outputs at user-defined thresholds (default >=90% identity, >=80% coverage).

PHoeNIx itself is run with its defaults. This script reads the per-sample raw tool outputs and
applies one consistent reporting threshold across tools, in place of GRiPHin's built-in filters
(GRiPHin: SRST2 >=98% NT / >=90% cov, GAMMA >=98% AA / >=90% cov, plasmids >=95% NT / >=60% cov;
AMRFinderPlus is not included in GRiPHin at all).

Reads, for every <sample> folder in <phoenix_dir>:
  gamma_ar/<sample>_ResGANNCBI_*.gamma                    GAMMA  (G)  assembly-based
  srst2/<sample>__fullgenes__ResGANNCBI_*__results.(txt|tsv)  SRST2 (S)  read-based
  AMRFinder/<sample>_all_genes_*.tsv                      AMRFinderPlus (A), incl. --plus STRESS/VIRULENCE
  gamma_pf/<sample>_PF-Replicons_*.gamma                  GAMMA plasmid replicons

Identity / coverage used:
  GAMMA AR : BP_Percent (NT identity; use --gamma-id aa for Codon_Percent) and Percent_Length
  SRST2    : 100 - divergence, and coverage
  AMRFinder: %_Identity_to_reference and %_Coverage_of_reference (as reported by the tool)
  Plasmids : Match_Percent (GAMMA's identity metric, as used by GRiPHin) and Length_Percent

SRST2 reports several alleles per locus; only the best allele per SRST2 cluster and per gene family
(e.g. aadA*, qnrS*, blaKPC-*) is kept, because reads cross-map to related alleles.
Note: SRST2 run with PHoeNIx defaults only reports alleles with >=90% coverage, so read-based calls at
80-89% coverage cannot be recovered without re-running SRST2.

Cell codes (GRiPHin-like):  [99NT/100]S : [98NT/98AA/98:#131]G : [100ID/99]A
  '*' after a code = partial hit at a contig end (GAMMA "Contig Edge" / AMRFinder PARTIAL_CONTIG_END)

Output: <out>.xlsx with sheets Thresholds, AR_matrix, AR_long, AR_below_threshold,
        Plasmid_matrix, Plasmid_long, Plasmid_below_threshold
        (*_long = hits meeting the thresholds, i.e. what the matrices show; *_below_threshold = the rest)

Usage:
  python summarise_phoenix_90_80.py <phoenix_dir> [--min-id 90] [--min-cov 80]
         [--pf-min-id 90] [--pf-min-cov 80] [--gamma-id nt|aa] [--samples ...|--samples-file f]
         [--out PHoeNIx_AR_plasmid_90_80.xlsx]
Requires: pandas, openpyxl
"""
import argparse, glob, os, re, sys
from collections import defaultdict
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

ACC_RE = re.compile(r"(_\d+)?_[A-Z]{1,3}_?\d+(\.\d+)?(_.*)?$")


def allele_symbol(allele):
    """mph(C)_NG_047991.1 -> mph(C); erm(44)v_1_LN623525 -> erm(44)v; mph(C)_5_AM180067 -> mph(C)"""
    return ACC_RE.sub("", allele)


# Same gene, different names between the ResGANNCBI database (GAMMA/SRST2) and AMRFinderPlus.
# Keys and values are lower-case match keys; extend as needed.
SYNONYMS = {
    "teta": "tet(a)", "tetb": "tet(b)", "tetc": "tet(c)", "tetd": "tet(d)",
    "dfr1_rpt": "dfra1",
    "aac(3)-iia": "aac(3)-ii", "aac(3)-iie": "aac(3)-ii",
    "aac(6')-ib-cr5": "aac(6')-ib-cr",
    "stra": "aph(3'')-ib", "strb": "aph(6)-id",
    "catb4": "catb3",
    "cmla7": "cmla5", "cml": "cmla5",
    "ant(3'')-ia": "aada1",
    "fosa2": "fosa",
}

# allele families whose SRST2 reads cross-map between closely related alleles (collapsed to the best SRST2 allele)
CROSSMAP_FAMILIES = {"aada", "qnrs", "qnrb", "blakpc", "blaact", "blatem", "blactx-m", "blashv", "blacmh", "fosa"}


def family(key):
    """gene family for collapsing SRST2 cross-mapped alleles: aadA12 -> aada, qnrS6 -> qnrs, blaKPC-107 -> blakpc"""
    fam = re.sub(r"(?<=[a-z])-?\d+$", "", key)
    return fam if fam in CROSSMAP_FAMILIES else key


def norm(sym):
    """key used to match symbols across tools"""
    s = sym.split("/")[0]
    s = re.sub(r"_of_.*$", "", s)
    s = re.sub(r"_\d+$", "", s)          # ResFinder allele suffix, e.g. aph(3'')-Ib_5
    s = s.lower()
    return SYNONYMS.get(s, s)


def first(pattern):
    hits = sorted(glob.glob(pattern))
    return hits[0] if hits else None


def read_gamma_ar(path, sample, gamma_id):
    rows = []
    if not path:
        return rows
    df = pd.read_csv(path, sep="\t")
    for _, r in df.iterrows():
        parts = str(r["Gene"]).split("__")
        allele = parts[2] if len(parts) > 2 else parts[0]
        cls = parts[4] if len(parts) > 4 else ""
        nt, aa, cov = 100 * r["BP_Percent"], 100 * r["Codon_Percent"], 100 * r["Percent_Length"]
        contig = str(r["Contig"]).replace(sample, "").strip("_").split("_")[0]
        partial = "edge" in str(r["Match_Type"]).lower()
        rows.append(dict(Sample=sample, Tool="GAMMA", Symbol=allele_symbol(allele), Allele=allele, Class=cls,
                         Type="", Identity=round(nt if gamma_id == "nt" else aa, 2), NT_identity=round(nt, 2),
                         AA_identity=round(aa, 2), Coverage=round(cov, 2), Detail=r["Match_Type"],
                         Contig=contig, Partial=partial,
                         Code="[{:.0f}NT/{:.0f}AA/{:.0f}:#{}]G".format(nt, aa, cov, contig)))
    return rows


def read_srst2(path, sample):
    rows = []
    if not path:
        return rows
    with open(path) as fh:
        first_line = fh.readline()
    if not first_line.startswith("Sample"):
        return rows  # "No AR genes found" / failed
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    # SRST2 (--report_all_consensus) lists several alleles of the same locus; keep the best allele per cluster
    df["_cov"] = df["coverage"].astype(float)
    df["_id"] = 100 - pd.to_numeric(df["divergence"], errors="coerce").fillna(0)
    df = df.sort_values(["_cov", "_id"], ascending=False)
    if "clusterid" in df:
        df = df.drop_duplicates("clusterid")
    # reads from one gene also map to related alleles (e.g. aadA1 -> aadA12/aadA24); keep the best per family
    df["_fam"] = df["allele"].map(lambda x: family(norm(allele_symbol(x))))
    df = df.drop_duplicates("_fam")
    for _, r in df.iterrows():
        cov = float(r["coverage"]); ident = 100 - float(r["divergence"] or 0)
        ann = r.get("annotation", "").split(";")
        cls = ann[-2] if len(ann) >= 2 else ""
        rows.append(dict(Sample=sample, Tool="SRST2", Symbol=allele_symbol(r["allele"]), Allele=r["allele"],
                         Class=cls, Type="", Identity=round(ident, 2), NT_identity=round(ident, 2), AA_identity=None,
                         Coverage=round(cov, 2), Detail=r["diffs"], Contig="", Partial=False,
                         Code="[{:.0f}NT/{:.0f}]S".format(ident, cov)))
    return rows


def read_amrfinder(path, sample):
    rows = []
    if not path:
        return rows
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    sym_col = "Element_symbol" if "Element_symbol" in df else "Gene_symbol"
    for _, r in df.iterrows():
        ident = float(r["%_Identity_to_reference"]); cov = float(r["%_Coverage_of_reference"])
        method = r["Method"]
        contig = str(r.get("Contig_id", "")).replace(sample, "").strip("_").split("_")[0]
        rows.append(dict(Sample=sample, Tool="AMRFinderPlus", Symbol=r[sym_col],
                         Allele=r.get("Closest_reference_accession", ""), Class=r["Class"], Type=r["Type"],
                         Identity=round(ident, 2), NT_identity=None, AA_identity=None, Coverage=round(cov, 2),
                         Detail=method, Contig=contig, Partial="PARTIAL_CONTIG_END" in method,
                         Code="[{:.0f}ID/{:.0f}]A".format(ident, cov)))
    return rows


def read_gamma_pf(path, sample):
    rows = []
    if not path:
        return rows
    df = pd.read_csv(path, sep="\t")
    for _, r in df.iterrows():
        ident, cov = 100 * r["Match_Percent"], 100 * r["Length_Percent"]
        unw = 100 * r["Unweighted_Match_Percent"]
        contig = str(r["Contig"]).replace(sample, "").strip("_").split("_")[0]
        rows.append(dict(Sample=sample, Tool="GAMMA", Replicon=r["Gene"], Identity=round(ident, 2), Unweighted_identity=round(unw, 2),
                         Coverage=round(cov, 2), Contig=contig, Detail=r["Description"],
                         Code="[{:.0f}NT/{:.0f}:#{}]G".format(ident, cov, contig)))
    return rows


def style(ws, widths=None, rotate_from=None):
    for c in ws[1]:
        c.font = Font(bold=True, color="FFFFFF")
        c.fill = PatternFill("solid", fgColor="1F4E78")
        c.alignment = Alignment(wrap_text=True, vertical="center",
                                text_rotation=90 if rotate_from and c.column >= rotate_from else 0)
    for i in range(1, ws.max_column + 1):
        ws.column_dimensions[get_column_letter(i)].width = (widths or {}).get(i, 14)
    ws.freeze_panes = "B2"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("phoenix_dir")
    ap.add_argument("--min-id", type=float, default=90)
    ap.add_argument("--min-cov", type=float, default=80)
    ap.add_argument("--pf-min-id", type=float, default=None, help="default = --min-id")
    ap.add_argument("--pf-min-cov", type=float, default=None, help="default = --min-cov")
    ap.add_argument("--gamma-id", choices=["nt", "aa"], default="nt")
    ap.add_argument("--samples", nargs="*")
    ap.add_argument("--samples-file")
    ap.add_argument("--out", default="PHoeNIx_AR_plasmid_90_80.xlsx")
    ap.add_argument("--srst2-dir", help="take SRST2 results from this PHoeNIx run instead (e.g. the original reads run when "
                    "phoenix_dir is a --mode SCAFFOLDS run on decontaminated assemblies, which has no SRST2)")
    ap.add_argument("--exclude-taxa", nargs="*", default=[],
                    help="drop assembly-based hits (GAMMA, AMRFinderPlus, plasmids) on contigs whose PHoeNIx Kraken2 label "
                         "contains any of these, e.g. --exclude-taxa Staphylococcus Homo (contamination)")
    a = ap.parse_args()
    pf_id = a.pf_min_id if a.pf_min_id is not None else a.min_id
    pf_cov = a.pf_min_cov if a.pf_min_cov is not None else a.min_cov

    if a.samples:
        samples = a.samples
    elif a.samples_file:
        samples = [l.strip() for l in open(a.samples_file) if l.strip()]
    else:
        samples = sorted(d for d in os.listdir(a.phoenix_dir)
                         if os.path.isdir(os.path.join(a.phoenix_dir, d, "gamma_ar"))
                         or os.path.isdir(os.path.join(a.phoenix_dir, d, "AMRFinder")))
    if not samples:
        sys.exit("No sample folders found.")

    ar, pf = [], []
    for s in samples:
        d = os.path.join(a.phoenix_dir, s)
        ar += read_gamma_ar(first(f"{d}/gamma_ar/{s}_ResGANNCBI_*.gamma"), s, a.gamma_id)
        sd = os.path.join(a.srst2_dir, s) if a.srst2_dir else d
        ar += read_srst2(first(f"{sd}/srst2/{s}__fullgenes__ResGANNCBI_*__results.t[sx][vt]"), s)
        ar += read_amrfinder(first(f"{d}/AMRFinder/{s}_all_genes_*.tsv"), s)
        pf += read_gamma_pf(first(f"{d}/gamma_pf/{s}_PF-Replicons_*.gamma"), s)

    ar = pd.DataFrame(ar)
    pf = pd.DataFrame(pf)
    # per-contig Kraken2 labels (PHoeNIx kraken2_asmbld/*.classifiedreads.txt)
    klab = {}
    for s_ in samples:
        f = first(os.path.join(a.phoenix_dir, s_, "kraken2_asmbld", f"{s_}.kraken2_asmbld.classifiedreads.txt"))
        if f:
            for l in open(f):
                p = l.split("\t")
                if len(p) > 2:
                    klab[(s_, p[1].replace(s_, "").strip("_").split("_")[0])] = p[2]
    excl = []
    for name, df in (("AR", ar), ("Plasmid", pf)):
        if df.empty:
            continue
        df["Contig_Kraken2"] = [klab.get((s_, str(c)), "") if str(c) not in ("", "nan", "None") else ""
                                for s_, c in zip(df.Sample, df.Contig)]
        if a.exclude_taxa:
            bad = df.Contig_Kraken2.map(lambda t: any(x.lower() in t.lower() for x in a.exclude_taxa))
            e = df[bad].copy(); e.insert(0, "Table", name); excl.append(e)
            if name == "AR": ar = df[~bad].copy()
            else: pf = df[~bad].copy()
    excl = pd.concat(excl, ignore_index=True) if excl else pd.DataFrame()
    ar["Pass"] = (ar["Identity"] >= a.min_id) & (ar["Coverage"] >= a.min_cov)
    ar["Key"] = ar["Symbol"].map(norm)
    if not pf.empty:
        pf["Pass"] = (pf["Identity"] >= pf_id) & (pf["Coverage"] >= pf_cov)

    # gene labels/classes: prefer ResGANNCBI symbol, fill Type/Class from AMRFinder
    label, cls, typ = {}, {}, {}
    for _, r in ar.sort_values("Tool", key=lambda c: c.map({"AMRFinderPlus": 0, "GAMMA": 1, "SRST2": 2})).iterrows():
        label.setdefault(r.Key, r.Symbol)
        cls.setdefault(r.Key, str(r.Class).upper().replace("_", "/"))  # ResGANNCBI class first, else AMRFinderPlus
        if r.Tool == "AMRFinderPlus":
            typ.setdefault(r.Key, r.Type)       # AMR / STRESS / VIRULENCE
    order = {"SRST2": 0, "GAMMA": 1, "AMRFinderPlus": 2}

    wb = Workbook()
    ws = wb.active; ws.title = "Thresholds"
    for row in [["Setting", "Value"],
                ["AR / stress / virulence genes: minimum identity (%)", a.min_id],
                ["AR / stress / virulence genes: minimum coverage (%)", a.min_cov],
                ["GAMMA identity basis", "nucleotide (BP_Percent)" if a.gamma_id == "nt" else "amino acid (Codon_Percent)"],
                ["Plasmid replicons: minimum identity (%)", pf_id],
                ["Plasmid replicons: minimum coverage (%)", pf_cov],
                ["Gene called present if", "any tool (S, G or A) passes both thresholds"],
                ["Codes", "S = SRST2 (reads), G = GAMMA (assembly), A = AMRFinderPlus (assembly); * = partial hit at contig end"],
                ["Note", "SRST2 at PHoeNIx defaults reports only alleles with >=90% coverage"],
                ["Excluded contaminant contigs (Kraken2 label contains)", ", ".join(a.exclude_taxa) or "none"],
                ["SRST2 results taken from", a.srst2_dir or a.phoenix_dir],
                ["Samples", ", ".join(samples)]]:
        ws.append(row)
    style(ws, {1: 55, 2: 90})

    # AR matrix (passing calls only; best per tool per gene per sample)
    passed = ar[ar.Pass]
    tkey = lambda k: typ.get(k) or ("STRESS" if "QUATERNARY" in cls.get(k, "") else "AMR")
    keys = sorted(passed.Key.unique(), key=lambda k: (tkey(k), cls.get(k, ""), k))
    ws = wb.create_sheet("AR_matrix")
    ws.append(["Gene", "Type", "Class"] + samples + ["N_samples"])
    for k in keys:
        cells = []
        for s in samples:
            sub = passed[(passed.Key == k) & (passed.Sample == s)]
            codes = []
            for tool, g in sorted(sub.groupby("Tool"), key=lambda x: order[x[0]]):
                b = g.sort_values(["Partial", "Coverage", "Identity"], ascending=[True, False, False]).iloc[0]
                codes.append(b.Code + ("*" if b.Partial else ""))
            cells.append(":".join(codes))
        t = typ.get(k) or ("STRESS" if "QUATERNARY" in cls.get(k, "") else "AMR")
        ws.append([label[k], t, cls.get(k, "")] + cells + [sum(1 for c in cells if c)])
    style(ws, {1: 16, 2: 10, 3: 22}, rotate_from=4)
    fill = PatternFill("solid", fgColor="C6EFCE")
    for row in ws.iter_rows(min_row=2, min_col=4, max_col=3 + len(samples)):
        for c in row:
            if c.value:
                c.fill = fill
    for i in range(4, 4 + len(samples)):
        ws.column_dimensions[get_column_letter(i)].width = 22

    # AR long (all hits, pass flag)
    # AR long: hits meeting the thresholds, then those that do not (kept separately for transparency)
    cols = ["Sample", "Symbol", "Tool", "Type", "Class", "Allele", "Identity", "NT_identity", "AA_identity",
            "Coverage", "Detail", "Contig", "Contig_Kraken2", "Partial", "Code"]
    for name, sub in [("AR_long", ar[ar.Pass]), ("AR_below_threshold", ar[~ar.Pass])]:
        ws = wb.create_sheet(name)
        ws.append(cols)
        for _, r in sub.sort_values(["Sample", "Key", "Tool"]).iterrows():
            ws.append([None if (isinstance(r[c], float) and pd.isna(r[c])) else
                       (bool(r[c]) if c == "Partial" else r[c]) for c in cols])
        style(ws, {1: 13, 2: 14, 6: 26, 11: 30})

    # Plasmid sheets
    ws = wb.create_sheet("Plasmid_matrix")
    ws.append(["Replicon"] + samples + ["N_samples"])
    if not pf.empty:
        pp = pf[pf.Pass]
        for rep in sorted(pp.Replicon.unique()):
            cells = []
            for s in samples:
                g = pp[(pp.Replicon == rep) & (pp.Sample == s)]
                cells.append(g.sort_values("Coverage", ascending=False).iloc[0].Code if len(g) else "")
            ws.append([rep] + cells + [sum(1 for c in cells if c)])
    style(ws, {1: 30}, rotate_from=2)
    for row in ws.iter_rows(min_row=2, min_col=2, max_col=1 + len(samples)):
        for c in row:
            if c.value:
                c.fill = fill
    cols = ["Sample", "Replicon", "Identity", "Coverage", "Contig", "Contig_Kraken2", "Detail", "Code"]
    for name, keep in [("Plasmid_long", True), ("Plasmid_below_threshold", False)]:
        ws = wb.create_sheet(name)
        ws.append(cols)
        if not pf.empty:
            for _, r in pf[pf.Pass == keep].sort_values(["Sample", "Replicon"]).iterrows():
                ws.append([r[c] for c in cols])
        style(ws, {1: 13, 2: 30, 6: 40})

    if len(excl):
        ws = wb.create_sheet("Excluded_contaminant_contigs")
        ec = ["Table", "Sample", "Symbol", "Replicon", "Tool", "Identity", "Coverage", "Contig", "Contig_Kraken2"]
        ec = [c for c in ec if c in excl.columns]
        ws.append(ec)
        for _, r in excl.iterrows():
            ws.append([None if (isinstance(r[c], float) and pd.isna(r[c])) else r[c] for c in ec])
        style(ws, {1: 9, 2: 13, 9: 45})
        print("Excluded hits on contaminant contigs:", len(excl))
    wb.save(a.out)
    print(f"{len(samples)} samples | AR hits {len(ar)} ({int(ar.Pass.sum())} pass) | "
          f"genes passing {len(keys)} | plasmid hits {len(pf)} ({int(pf.Pass.sum()) if len(pf) else 0} pass)")
    print(f"Wrote {a.out}")


if __name__ == "__main__":
    main()
