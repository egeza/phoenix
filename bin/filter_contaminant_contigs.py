#!/usr/bin/env python3
"""
Remove contaminant contigs from PHoeNIx assemblies, using PHoeNIx's own per-contig Kraken2 labels,
so that the clean assemblies can be re-run through PHoeNIx (--mode SCAFFOLDS) and every downstream
analysis (AMR, plasmids, MLST, annotation, Panaroo, ABRicate...) starts from decontaminated contigs.

Input per sample (standard PHoeNIx output):
  <phoenix_dir>/<sample>/assembly/<sample>.filtered.scaffolds.fa.gz
  <phoenix_dir>/<sample>/kraken2_asmbld/<sample>.kraken2_asmbld.classifiedreads.txt

Recommended, works for any organism: --target <taxon name or taxid>, e.g. --target Enterobacteriaceae.
Using the Kraken2 report (<sample>.kraken2_asmbld.summary.txt) to reconstruct each contig's lineage, a contig is
  KEPT     if unclassified, if its taxon is the target or below it (e.g. Enterobacter kobei), or if its taxon is
           an ancestor of the target (Enterobacterales, Bacteria, root - i.e. not specific enough to call foreign);
  REMOVED  if it is classified to any other branch (Staphylococcus, Homo sapiens, Pseudomonas, ...).
Choose the target at FAMILY level (Enterobacteriaceae, Staphylococcaceae): plasmid and mobile-element contigs of
the isolate are often classified to related genera (Escherichia, Klebsiella), and a genus-level target would
remove them. Kraken2 cannot separate contaminants from the same family/genus (e.g. one Staphylococcus species
in another); check those with ConFindr/CheckM2 instead.

Alternatively/additionally, --exclude removes contigs whose label contains any of the given terms.

Output:
  <outdir>/<sample>.scaffolds.fa.gz          clean assembly, ready for PHoeNIx --mode SCAFFOLDS --indir <outdir>
  <outdir>/decontamination_report.tsv        per sample: contigs/bp kept and removed, by label

Usage:
  python filter_contaminant_contigs.py <phoenix_dir> --outdir clean_scaffolds \
         --target Enterobacteriaceae [--exclude ...] [--samples ...|--samples-file f] [--min-len 500]
"""
import argparse, gzip, os, re, sys
from collections import Counter

HIGH_RANK = ("unclassified", "root", "cellular organisms", "Bacteria")


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, seq = None, []
    with op(path, "rt") as fh:
        for l in fh:
            if l.startswith(">"):
                if name: yield name, "".join(seq)
                name, seq = l[1:].strip().split()[0], []
            else:
                seq.append(l.strip())
    if name: yield name, "".join(seq)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("phoenix_dir")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--target", help="taxon name or taxid to keep (with its descendants and ancestors), e.g. Enterobacteriaceae")
    ap.add_argument("--exclude", nargs="*", default=[], help="also remove contigs whose label contains any of these")
    ap.add_argument("--samples", nargs="*"); ap.add_argument("--samples-file")
    ap.add_argument("--min-len", type=int, default=0, help="also drop contigs shorter than this")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    samples = a.samples or ([l.strip() for l in open(a.samples_file) if l.strip()] if a.samples_file else
                            sorted(s for s in os.listdir(a.phoenix_dir) if os.path.isdir(os.path.join(a.phoenix_dir, s, "assembly"))))
    rep = open(os.path.join(a.outdir, "decontamination_report.tsv"), "w")
    rep.write("sample\tcontigs_in\tbp_in\tcontigs_removed\tbp_removed\tpct_bp_removed\tremoved_by_label\n")
    for s in samples:
        asm = os.path.join(a.phoenix_dir, s, "assembly", f"{s}.filtered.scaffolds.fa.gz")
        kr = os.path.join(a.phoenix_dir, s, "kraken2_asmbld", f"{s}.kraken2_asmbld.classifiedreads.txt")
        if not (os.path.exists(asm) and os.path.exists(kr)):
            print(f"skip {s}: missing assembly or kraken2_asmbld file", file=sys.stderr); continue
        lab = {}
        for l in open(kr):
            p = l.rstrip("\n").split("\t")
            if len(p) > 2: lab[p[1]] = p[2]
        keep_tax = None
        rpt = os.path.join(a.phoenix_dir, s, "kraken2_asmbld", f"{s}.kraken2_asmbld.summary.txt")
        if a.target and not os.path.exists(rpt):
            print(f"skip {s}: missing {rpt} (needed for --target)", file=sys.stderr); continue
        if a.target:
            parent, name2id, stack = {}, {}, []
            for l in open(rpt):
                p = l.rstrip("\n").split("\t")
                if len(p) < 6: continue
                tid, nm = p[4].strip(), p[5]
                depth = (len(nm) - len(nm.lstrip(" "))) // 2
                stack = stack[:depth]
                parent[tid] = stack[-1] if stack else None
                name2id[nm.strip().lower()] = tid
                stack.append(tid)
            tgt = a.target if a.target.isdigit() else name2id.get(a.target.lower())
            def lineage(t):
                out = []
                while t is not None and t in parent:
                    out.append(t); t = parent[t]
                return out
            tgt_lin = set(lineage(tgt)) if tgt else set()
            def keep_tax(label):
                m = re.search(r"taxid (\d+)", label)
                if not m or m.group(1) == "0": return True                 # unclassified
                t = m.group(1)
                if tgt is None: return True                               # target absent from this sample's report
                return tgt in lineage(t) or t in tgt_lin                  # below target, or ancestor of target
        n_in = bp_in = n_rm = bp_rm = 0; why = Counter()
        with gzip.open(os.path.join(a.outdir, f"{s}.scaffolds.fa.gz"), "wt") as out:
            for name, seq in read_fasta(asm):
                n_in += 1; bp_in += len(seq)
                t = lab.get(name, "unclassified")
                drop = any(x.lower() in t.lower() for x in a.exclude)
                if not drop and keep_tax is not None:
                    drop = not keep_tax(t)
                if not drop and len(seq) < a.min_len:
                    drop, t = True, f"<{a.min_len} bp"
                if drop:
                    n_rm += 1; bp_rm += len(seq); why[t.split(" (taxid")[0]] += len(seq); continue
                out.write(f">{name}\n")
                for i in range(0, len(seq), 80): out.write(seq[i:i + 80] + "\n")
        rep.write(f"{s}\t{n_in}\t{bp_in}\t{n_rm}\t{bp_rm}\t{100 * bp_rm / max(bp_in, 1):.2f}\t"
                  + "; ".join(f"{k}: {v} bp" for k, v in why.most_common()) + "\n")
        print(f"{s}: removed {n_rm}/{n_in} contigs ({bp_rm:,} bp, {100 * bp_rm / max(bp_in, 1):.2f}%)")
    rep.close()


if __name__ == "__main__":
    main()
