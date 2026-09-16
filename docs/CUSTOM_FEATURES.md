# PHoeNIx Custom Enhancements

This document describes features added to [egeza/phoenix](https://github.com/egeza/phoenix)
beyond the upstream CDCgov/phoenix v2.3.1 release.

---

## 1. DRR Accession Support

**Modes affected:** `SRA`, `CDC_SRA`, `MIXED`, `CDC_MIXED`

The `--input_sra` accession list now accepts accessions from all three international
SRA repositories:

| Prefix | Repository |
|--------|-----------|
| `SRR`  | NCBI (USA) |
| `ERR`  | ENA (Europe) |
| `DRR`  | DDBJ (Japan) |

**Example accession file:**
```
SRR12345678
ERR1234567
DRR098765
```

---

## 2. QUAST N50, L50, and Longest Contig in Summary

**File:** `bin/Phoenix_summary_line.py` (also `bin/GRiPHin.py`)

Assembly quality columns from QUAST are included in the per-sample summary
line, `Phoenix_Summary.tsv`, and the GRiPHin report:

| Column | Description |
|--------|-------------|
| `N50` | N50 contig length from QUAST |
| `L50` | Number of contigs that make up ≥50% of the assembly |
| `Longest_Contig` | Length of the longest contig from QUAST |

These appear after `#_of_Scaffolds_>500bp` / `Scaffolds` and before `GC_%` / `Assembly_Length`.

---

## 3b. ECTyper E. coli Serotyping (*Escherichia* only)

**Modes affected:** `PHOENIX`, `CDC_PHOENIX`, `SCAFFOLDS`, `CDC_SCAFFOLDS`, `MIXED`, `CDC_MIXED`, `SRA`, `CDC_SRA`, `CLIA`, `UPDATE_PHOENIX`

After ShigaPass taxa correction, isolates classified as genus **Escherichia** (not *Shigella*) are run through [ECTyper](https://github.com/phac-nml/ecoli_serotyping) (`staphb/ectyper:2.0.0`).

Per-sample results are published under `${outdir}/${sample}/ectyper/*.ectyper.tsv`.

Summary / GRiPHin columns:

| Column | Description |
|--------|-------------|
| `ECTyper_O` | Predicted O antigen |
| `ECTyper_H` | Predicted H antigen |
| `ECTyper_Serotype` | Combined serotype (e.g. `O157:H7`) |
| `ECTyper_QC` | ECTyper QC call |

ShigaPass continues to handle *Shigella*/EIEC serotyping and taxa correction.

---

## 3c. SISTR Salmonella Serovar Typing (*Salmonella* only)

**Modes affected:** same as ECTyper

Isolates classified as genus **Salmonella** are run through [SISTR](https://github.com/phac-nml/sistr_cmd) (`staphb/sistr:1.1.3`) for O/H antigen and serovar prediction.

Per-sample results: `${outdir}/${sample}/sistr/*.sistr.csv`

| Column | Description |
|--------|-------------|
| `SISTR_Serovar` | Predicted serovar (e.g. Typhimurium) |
| `SISTR_O` | O antigen formula |
| `SISTR_H1` | H1 antigen |
| `SISTR_H2` | H2 antigen |
| `SISTR_QC` | SISTR QC status |

---

## 3d. Kleborate Klebsiella Typing (*Klebsiella* only)

**Modes affected:** same as ECTyper

Isolates classified as genus **Klebsiella** are run through [Kleborate](https://github.com/klebgenomics/Kleborate) (`staphb/kleborate`, `-p kpsc --trim_headers`), which covers the *Klebsiella pneumoniae* species complex (KpSC): species confirmation, KpSC MLST, virulence/resistance scoring, and K/O locus (capsule/LPS) typing via Kaptive.

Per-sample results: `${outdir}/${sample}/kleborate/*.kleborate.tsv`

| Column | Description |
|--------|-------------|
| `Kleborate_Species` | Kleborate species call (e.g. *Klebsiella pneumoniae*) |
| `Kleborate_ST` | KpSC MLST sequence type |
| `Kleborate_Virulence_Score` | Kleborate virulence score (0-5) |
| `Kleborate_Resistance_Score` | Kleborate resistance score (0-3) |
| `Kleborate_K_Locus` | Predicted capsule (K) locus |
| `Kleborate_K_Type` | Predicted K serotype |
| `Kleborate_O_Locus` | Predicted O-antigen locus |
| `Kleborate_O_Type` | Predicted O serotype |

Previously Kleborate only ran under `CDC_PHOENIX` and its results were not merged into any summary output at all (the module existed but the isolate-count boolean it fed, `kleborate_var`, was never wired to anything). It now runs for every mode that runs ECTyper/SISTR, and its results are merged into:
- `GRiPHin_Summary.xlsx`/`.tsv` (both `GRiPHin.py` and `CLIA_GRiPHin.py`), the same way ECTyper/SISTR are, via `create_kleborate_df`/`merge_kleborate_df` in `bin/species_specific_griphin.py`.
- `Phoenix_Summary.tsv`, via a new `--kleborate` argument to `bin/Phoenix_summary_line.py` (`Get_Kleborate()`), threaded through the `CREATE_SUMMARY_LINE` process the same way `--ectyper`/`--sistr` are. Not available in `CLIA` mode, since that mode doesn't produce a `Phoenix_Summary.tsv` at all.

---

## 3e. sccmec SCCmec Cassette Typing (*Staphylococcus* only)

**Modes affected:** `PHOENIX`, `CDC_PHOENIX`, `SCAFFOLDS`, `CDC_SCAFFOLDS`, `MIXED`, `CDC_MIXED`, `SRA`, `CDC_SRA`, `CLIA` (griphin only, no `Phoenix_Summary.tsv` in this mode)

All isolates classified as genus **Staphylococcus** (S. aureus, S. pseudintermedius, S. epidermidis, S. haemolyticus, etc. — anything the pipeline calls as *Staphylococcus*, not just *S. aureus*) are run through [`sccmec`](https://github.com/rpetit3/sccmec) (rpetit3), which types SCCmec (Staphylococcal Cassette Chromosome *mec*) cassettes I-XV and subtypes from the assembly.

`sccmec` was chosen over the original web-based CGE `SCCmecFinder` because it has no ready-made container in the staphb ecosystem this pipeline otherwise uses (it needs a KMA/BLAST + CGE database bundle); `sccmec` is a simple BLAST-based CLI with a bioconda/biocontainers image, matching how ECTyper/SISTR/Kleborate are already wrapped here.

`modules/local/sccmec.nf` pins `quay.io/biocontainers/sccmec@sha256:6b8f6b25bd125bbc9b5997fbea9a2a61c56659594af65c47c3790b34d4c34a76` (tag `1.2.0--hdfd78af_0`), confirmed 2026-08-20 against the [quay.io biocontainers/sccmec API](https://quay.io/api/v1/repository/biocontainers/sccmec/tag/?specificTag=1.2.0--hdfd78af_0) — same digest-pinning convention as the other `modules/local/*.nf` files.

Per-sample results are published under `${outdir}/${sample}/sccmec/*.sccmec.tsv`.

Summary / GRiPHin columns:

| Column | Description |
|--------|-------------|
| `SCCmec_Type` | Predicted SCCmec type (I-XV) |
| `SCCmec_Subtype` | Predicted SCCmec subtype (e.g. IVa) |
| `SCCmec_mecA` | mecA presence (`+`/`-`) |
| `SCCmec_Coverage` | % coverage of the matched cassette region |

Implementation mirrors Kleborate exactly:
- `modules/local/sccmec.nf` — new process
- `workflows/{phoenix,cdc_phoenix,scaffolds,cdc_scaffolds,clia}.nf` — `sccmec_taxa_ch` filtered on `taxonomy.contains("Staphylococcus")`, wired into `ch_versions`, `griphin_inputs_ch`, and (all except CLIA) `line_summary_ch`
- `GRiPHin_Summary.xlsx`/`.tsv` — `create_sccmec_df`/`merge_sccmec_df` in `bin/species_specific_griphin.py`, called from `bin/GRiPHin.py` the same way Kleborate is
- `Phoenix_Summary.tsv` — new `--sccmec` argument to `bin/Phoenix_summary_line.py` (`Get_SCCmec()`), threaded through `modules/local/phoenix_summary_line.nf`

---

## 3. Abricate Virulence Gene Detection (All Samples)

**File:** `workflows/phoenix.nf`

Abricate is run on **all samples** for virulence gene detection. The database used
depends on the taxonomic classification of the sample:

| Organism | Database used |
|----------|--------------|
| *Escherichia* spp. | `ecoli_vf` |
| All other organisms | `vfdb` |

Results are merged into a single channel and passed to GRiPHin as the
`Virulence_Genes` column.

**Implementation:**
```groovy
// Escherichia → ecoli_vf
ABRICATE_ECOLI_VF(ecoli_vf_scaffolds_ch.map{ meta, scaffolds -> [meta, scaffolds, "ecoli_vf"] })

// All others → vfdb
ABRICATE_VFDB(non_ecoli_scaffolds_ch.map{ meta, scaffolds -> [meta, scaffolds, "vfdb"] })

abricate_vfdb_ch = ABRICATE_ECOLI_VF.out.report.mix(ABRICATE_VFDB.out.report)
```

---

## 4. Abricate PlasmidFinder Detection (All Samples)

**File:** `workflows/phoenix.nf`

Abricate is run on all samples using the `plasmidfinder` database to detect plasmid
replicons. Results appear in the GRiPHin report as the `Plasmid_Abricate` column,
complementing the existing GAMMA-based plasmid marker detection.

```groovy
ABRICATE_PF(BBMAP_REFORMAT.out.filtered_scaffolds
    .map{ meta, scaffolds -> [meta, scaffolds, "plasmidfinder"] })
```

---

## 5. MIXED Mode

**Files:** `main.nf`, `modules/local/merge_samplesheets.nf`

See [MIXED_MODE_USAGE.md](MIXED_MODE_USAGE.md) for full documentation.

---

---

## Tool Version Comparison: phoenix_v1 (v2.2.0) vs phoenix (v2.3.1)

`phoenix_v1` in this workspace is CDCgov/phoenix **v2.2.0**. The current `phoenix` is **v2.3.1** plus the custom enhancements above. The following tools were updated across those upstream releases:

| Tool | v2.2.0 (phoenix_v1) | v2.3.1 (phoenix) |
|------|--------------------|--------------------|
| AMRFinderPlus | v3.12.8 | **v4.2.7** |
| AMRFinder DB | 2024-01-31.1 | **2026-03-24.1** |
| SPAdes | v3.15.5 | **v4.2.0** |
| BUSCO | v5.4.7 | **v6.0.0** |
| QUAST | v5.0.2 | **v5.3.0** |
| BBTools | v39.01 | **v39.13** |
| MLST (tseemann) | v2.23.0 (2023-07-28) | **v2.25.0 (2025-12-31)** |
| MLST DB | 20231228 | **20260603** |
| SRA-tools | v3.1.1 | **v3.2.0** |
| Entrez-direct | v16.2 | **v24.0** |
| MultiQC | v1.14 | **v1.24.1** |
| ANI REFSEQ DB | 20241028 | **20260521** |
| names/nodes DB | — | **20260430** |

Tools with **unchanged** containers between v2.2.0 and v2.3.1: Abricate, Bakta, BBDuk, CheckM2, FastANI, FastP, FastQC, GAMMA, Kaptive, Kleborate, Kraken2, Krona, Mash, Prokka, SRST2, Shigapass, SerotypeFinder.

> Full upstream changelogs: [v2.2.0](https://github.com/CDCgov/phoenix/releases/tag/v2.2.0) | [v2.2.1](https://github.com/CDCgov/phoenix/releases/tag/v2.2.1) | [v2.3.0](https://github.com/CDCgov/phoenix/releases/tag/v2.3.0) | [v2.3.1](https://github.com/CDCgov/phoenix/releases/tag/v2.3.1)

---

## GRiPHin Summary Column Reference

Columns added or modified by these enhancements (relative to upstream v2.3.1):

| Column | Source | Notes |
|--------|--------|-------|
| `N50` | QUAST | New |
| `L50` | QUAST | New |
| `Longest_Contig` | QUAST | New |
| `Virulence_Genes` | Abricate (ecoli_vf / vfdb) | New; all samples |
| `Plasmid_Abricate` | Abricate (plasmidfinder) | New; all samples |
| `ECTyper_O` | ECTyper | New; *Escherichia* only |
| `ECTyper_H` | ECTyper | New; *Escherichia* only |
| `ECTyper_Serotype` | ECTyper | New; *Escherichia* only |
| `ECTyper_QC` | ECTyper | New; *Escherichia* only |
| `SISTR_Serovar` | SISTR | New; *Salmonella* only |
| `SISTR_O` | SISTR | New; *Salmonella* only |
| `SISTR_H1` | SISTR | New; *Salmonella* only |
| `SISTR_H2` | SISTR | New; *Salmonella* only |
| `SISTR_QC` | SISTR | New; *Salmonella* only |
| `Kleborate_Species` | Kleborate | New; *Klebsiella* only |
| `Kleborate_ST` | Kleborate | New; *Klebsiella* only |
| `Kleborate_Virulence_Score` | Kleborate | New; *Klebsiella* only |
| `Kleborate_Resistance_Score` | Kleborate | New; *Klebsiella* only |
| `Kleborate_K_Locus` | Kleborate | New; *Klebsiella* only |
| `Kleborate_K_Type` | Kleborate | New; *Klebsiella* only |
| `Kleborate_O_Locus` | Kleborate | New; *Klebsiella* only |
| `Kleborate_O_Type` | Kleborate | New; *Klebsiella* only |
| `SCCmec_Type` | sccmec | New; *Staphylococcus* only |
| `SCCmec_Subtype` | sccmec | New; *Staphylococcus* only |
| `SCCmec_mecA` | sccmec | New; *Staphylococcus* only |
| `SCCmec_Coverage` | sccmec | New; *Staphylococcus* only |
