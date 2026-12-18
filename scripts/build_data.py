#!/usr/bin/env python3
"""
Construye los datos de la web de cobertura de exomas comerciales.

Fuentes (públicas, reales):
  1. AstraZeneca-NGS/reference_data  (hg38/bed/*.bed)  -> regiones diana de diseño y CDS canónico
  2. NAR Genomics & Bioinformatics 2025, lqaf115 (PMC12408908) -> Tablas 1 y 2:
     cobertura de CCDS por el diseño y rendimiento empírico a 40M reads (10x/20x)

Salidas -> web/data/*.json
"""
import re
import json
import os
import glob
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BED_DIR = os.path.join(ROOT, "data", "raw", "bed")
NAR_XML = os.path.join(ROOT, "data", "raw", "nar_full.xml")
OUT_DIR = os.path.join(ROOT, "web", "data")

CANON = ["chr%d" % i for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
CHROM_SIZES = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555,
    "chr5": 181538259, "chr6": 170805979, "chr7": 159345973, "chr8": 145138636,
    "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189, "chr16": 90338345,
    "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
    "chr21": 46709983, "chr22": 50818468, "chrX": 156040895, "chrY": 57227415,
    "chrM": 16569,
}

# Metadatos de los diseños presentes en reference_data/hg38/bed
DESIGN_META = {
    "Exome-Agilent-OneSeq": {"vendor": "Agilent", "assay": "OneSeq", "family": "OneSeq (CNV + exoma)"},
    "Exome-Agilent_V2": {"vendor": "Agilent", "assay": "SureSelect Human All Exon V2", "family": "SureSelect"},
    "Exome-Agilent_V4": {"vendor": "Agilent", "assay": "SureSelect Human All Exon V4", "family": "SureSelect"},
    "Exome-Agilent_V4_UTR": {"vendor": "Agilent", "assay": "SureSelect Human All Exon V4 + UTR", "family": "SureSelect"},
    "Exome-Agilent_V5": {"vendor": "Agilent", "assay": "SureSelect Human All Exon V5", "family": "SureSelect"},
    "Exome-Agilent_V5_Clinical": {"vendor": "Agilent", "assay": "SureSelect Clinical Research Exome", "family": "SureSelect"},
    "Exome-Agilent_V5_Clinical_Padded": {"vendor": "Agilent", "assay": "SureSelect Clinical Research Exome (padded)", "family": "SureSelect"},
    "Exome-Agilent_V5_UTR": {"vendor": "Agilent", "assay": "SureSelect Human All Exon V5 + UTR", "family": "SureSelect"},
    "Exome-Agilent_V6": {"vendor": "Agilent", "assay": "SureSelect Human All Exon V6", "family": "SureSelect"},
    "Exome-Agilent_V6_Padded": {"vendor": "Agilent", "assay": "SureSelect Human All Exon V6 (padded)", "family": "SureSelect"},
    "Exome-Agilent_V6_UTR": {"vendor": "Agilent", "assay": "SureSelect Human All Exon V6 + UTR", "family": "SureSelect"},
    "Exome-Agilent_V6_UTR_Padded": {"vendor": "Agilent", "assay": "SureSelect Human All Exon V6 + UTR (padded)", "family": "SureSelect"},
    "Exome-AZ_V2": {"vendor": "AstraZeneca", "assay": "Explome AZ V2", "family": "Explome"},
    "Exome-IDT_V1": {"vendor": "IDT", "assay": "xGen Exome Research Panel v1.0", "family": "xGen"},
    "Exome-MedExome": {"vendor": "Roche", "assay": "SeqCap EZ MedExome", "family": "SeqCap EZ"},
    "Exome-MedExome_empirical_targets": {"vendor": "Roche", "assay": "SeqCap EZ MedExome (targets empíricos)", "family": "SeqCap EZ"},
    "Exome-NGv3": {"vendor": "Roche", "assay": "SeqCap EZ Exome v3", "family": "SeqCap EZ"},
}

# Enlace con la tabla empírica del NAR (nombre en la Tabla 1/2 -> id de diseño)
NAR_TO_DESIGN = {
    "SureSelect Human All Exon V5": "Exome-Agilent_V5",
    "SureSelect Human All Exon V6": "Exome-Agilent_V6",
    "xGen Exome Hybridisation Panel V1": "Exome-IDT_V1",
    "SureSelect Human All Exon V4": "Exome-Agilent_V4",
}

# --------------------------------------------------------------------------
# Utilidades de intervalos
# --------------------------------------------------------------------------

def read_bed(path):
    """BED -> dict chrom -> lista de (start,end,gene) ordenada."""
    byc = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            c = f[0]
            if not c.startswith("chr"):
                c = "chr" + c
            if c not in CHROM_SIZES:
                continue
            s, e = int(f[1]), int(f[2])
            if e <= s:
                continue
            gene = f[3] if len(f) > 3 else "."
            if gene in ("", "."):
                gene = None
            byc[c].append((s, e, gene))
    for c in byc:
        byc[c].sort()
    return byc


def merge(intervals):
    """Fusiona intervalos solapados/adyacentes. intervals: lista de (s,e)."""
    if not intervals:
        return []
    iv = sorted(intervals)
    out = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return [(s, e) for s, e in out]


def total_len(intervals):
    return sum(e - s for s, e in intervals)


def covered_bases(queries, merged_targets):
    """Bases de `queries` (intervalos, cualquier orden) cubiertas por `merged_targets`.
    Devuelve también por-intervalo (mismo orden que queries)."""
    mt = merged_targets
    n = len(mt)
    starts = [s for s, _ in mt]
    out_each = []
    tot = 0
    j = 0
    for s, e in queries:
        while j < n and mt[j][1] <= s:
            j += 1
        k = j
        cov = 0
        while k < n and mt[k][0] < e:
            a = max(s, mt[k][0])
            b = min(e, mt[k][1])
            if b > a:
                cov += b - a
            if mt[k][1] >= e:
                break
            k += 1
        out_each.append(cov)
        tot += cov
    return tot, out_each


def pad_intervals(merged, pad, chrom):
    lim = CHROM_SIZES.get(chrom, 1 << 40)
    out = []
    for s, e in merged:
        out.append((max(0, s - pad), min(lim, e + pad)))
    return merge(out)


# --------------------------------------------------------------------------
# Carga del exoma de referencia (CDS canónico)
# --------------------------------------------------------------------------

def load_cds():
    cds = read_bed(os.path.join(BED_DIR, "CDS-canonical.bed"))
    # por genes (agrupando por símbolo)
    gene_iv = defaultdict(lambda: defaultdict(list))  # gene -> chrom -> [(s,e)]
    gene_bp = defaultdict(int)
    for c, rows in cds.items():
        for s, e, g in rows:
            if g is None:
                g = "."
            gene_iv[g][c].append((s, e))
            gene_bp[g] += e - s
    # merged por gen para evitar doble conteo en el gen
    genes = sorted(gene_iv.keys())
    gene_merged = {}
    for g in genes:
        gene_merged[g] = {c: merge(iv) for c, iv in gene_iv[g].items()}
    return genes, gene_merged, gene_bp


# --------------------------------------------------------------------------
# Parseo de las tablas del NAR 2025 (XML full text)
# --------------------------------------------------------------------------

def parse_nar():
    t = open(NAR_XML, encoding="utf-8").read()
    tabs = re.findall(r"<table-wrap.*?</table-wrap>", t, re.S)
    out = []
    for tb in tabs:
        rows = re.findall(r"<tr>(.*?)</tr>", tb, re.S)
        parsed = []
        for r in rows:
            cells = [re.sub(r"\s+", " ", re.sub("<[^>]+>", "", c)).strip()
                     for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", r, re.S)]
            parsed.append(cells)
        cap = re.search(r"<caption>(.*?)</caption>", tb, re.S)
        out.append({
            "caption": re.sub(r"\s+", " ", re.sub("<[^>]+>", " ", cap.group(1))).strip() if cap else "",
            "rows": parsed,
        })
    return out


def build_empirical(tables):
    """Devuelve lista de dicts con Tabla 1 + Tabla 2 por kit."""
    t1, t2 = tables[0]["rows"], tables[1]["rows"]
    h1, h2 = t1[0], t2[0]
    # Table 1: kit, manufacturer, target size (bp), cov CCDS, cov CCDS +/-25
    d1 = {}
    for r in t1[1:]:
        if len(r) < 5:
            continue
        d1[r[0]] = {
            "manufacturer": r[1],
            "design_target_bp": int(r[2].replace(" ", "")),
            "design_ccds_pct": float(r[3]),
            "design_ccds25_pct": float(r[4]),
        }
    # Table 2 (cabecera verificada contra el HTML de PMC):
    # 0 kit | 1 fabricante | 2 tamaño diana (Mb) | 3 profundidad media sobre la diana (x)
    # 4-5 Fold-80 penalty (diana | CCDS) | 6-10 captura 10x (diana, ±25, ±100, CCDS, CCDS+25)
    # 11-15 captura 20x (mismas 5) | 16 secuenciador | 17 fuente
    rows = []
    for r in t2[2:]:
        if len(r) < 13:
            continue
        rec = {
            "kit": r[0],
            "manufacturer": r[1],
            "target_mb": float(r[2].replace(",", ".")),
            "depth": float(r[3]),
            "fold80_target": float(r[4]),
            "fold80_ccds": float(r[5]),
            "cov10_target": float(r[6]),
            "cov10_target25": float(r[7]),
            "cov10_target100": float(r[8]),
            "cov10_ccds": float(r[9]),
            "cov10_ccds25": float(r[10]),
            "cov20_target": float(r[11]),
            "cov20_target25": float(r[12]),
            "cov20_target100": float(r[13]),
            "cov20_ccds": float(r[14]),
            "cov20_ccds25": float(r[15]),
            "sequencer": r[16] if len(r) > 16 else "",
            "source": r[17] if len(r) > 17 else "",
        }
        rec.update(d1.get(r[0], {}))
        rows.append(rec)
    return rows


# --------------------------------------------------------------------------
# Cálculo de cobertura de diseño por kit
# --------------------------------------------------------------------------

def build_designs(cds_byc, genes, gene_merged, gene_bp):
    kits = []
    kit_gene_pct = {}
    chrom_cov = {}
    consensus = {c: None for c in cds_byc}  # cobertura mínima (core) entre los kits de exoma completo
    all_merged = {}

    for path in sorted(glob.glob(os.path.join(BED_DIR, "*.bed"))):
        name = os.path.splitext(os.path.basename(path))[0]
        if name == "CDS-canonical":
            continue
        meta = DESIGN_META.get(name, {"vendor": "?", "assay": name, "family": "?"})

        raw = read_bed(path)
        n_raw = sum(len(v) for v in raw.values())
        merged = {c: merge([(s, e) for s, e, _ in v]) for c, v in raw.items()}
        target_bp = sum(total_len(v) for v in merged.values())

        # Cobertura del CDS canónico (pad 0, 25, 100) y por gen
        cov_tot = {0: 0, 25: 0, 100: 0}
        tot_ref = {0: 0, 25: 0, 100: 0}

        # base a base: por gen
        gene_cov = {}
        kit_chrom = {}

        for c, rows in cds_byc.items():
            mt = merged.get(c, [])
            base_iv = merge([(s, e) for s, e, _ in rows])
            tot_ref[0] += total_len(base_iv)
            for pad in (25, 100):
                piv = pad_intervals(base_iv, pad, c)
                tot_ref[pad] += total_len(piv)
                cov_tot[pad] += covered_bases(piv, mt)[0]
            c0, _ = covered_bases(base_iv, mt)
            cov_tot[0] += c0
            kit_chrom[c] = c0 / total_len(base_iv) if base_iv else 0.0

        # por gen
        for g in genes:
            totg = 0
            covg = 0
            for c, ivs in gene_merged[g].items():
                mt = merged.get(c, [])
                t, _ = covered_bases(ivs, mt)
                covg += t
                totg += total_len(ivs)
            gene_cov[g] = (covg, totg)

        pct = [0] * len(genes)
        complete = 0
        zero = 0
        partial = 0
        for i, g in enumerate(genes):
            covg, totg = gene_cov[g]
            p = 100.0 * covg / totg if totg else 0.0
            pct[i] = int(round(p))
            if p >= 99.5:
                complete += 1
            elif p <= 0.0:
                zero += 1
            else:
                partial += 1
        kit_gene_pct[name] = pct
        chrom_cov[name] = kit_chrom

        # consenso: intersección entre los kits de exoma completo (no paneles reducidos como OneSeq)
        all_merged[name] = merged

        kits.append({
            "id": name,
            "kit": meta["assay"],
            "vendor": meta["vendor"],
            "family": meta["family"],
            "bed": os.path.basename(path),
            "n_intervals_raw": n_raw,
            "n_intervals_merged": sum(len(v) for v in merged.values()),
            "target_bp": target_bp,
            "target_mb": round(target_bp / 1e6, 2),
            "design_ccds_pct": round(100.0 * cov_tot[0] / tot_ref[0], 2),
            "design_ccds25_pct": round(100.0 * cov_tot[25] / tot_ref[25], 2),
            "design_ccds100_pct": round(100.0 * cov_tot[100] / tot_ref[100], 2),
            "genes_complete": complete,
            "genes_partial": partial,
            "genes_zero": zero,
            "genes_total": len(genes),
        })

    # consenso (core) entre los kits con cobertura de exoma completo (>= 50% del CDS)
    exome_kits = [k["id"] for k in kits if k["design_ccds_pct"] >= 50.0]
    for name in exome_kits:
        for c in cds_byc:
            if consensus[c] is None:
                consensus[c] = all_merged[name].get(c, [])
            else:
                consensus[c] = intersect_merged(consensus[c], all_merged[name].get(c, []))
    for k in kits:
        k["is_whole_exome"] = k["id"] in exome_kits

    core_bp = sum(total_len(v) for v in consensus.values() if v)
    return kits, kit_gene_pct, chrom_cov, core_bp


def intersect_merged(a, b):
    out = []
    i = j = 0
    while i < len(a) and j < len(b):
        s = max(a[i][0], b[j][0])
        e = min(a[i][1], b[j][1])
        if e > s:
            out.append((s, e))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return out


# --------------------------------------------------------------------------

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    print("Cargando CDS canónico...")
    cds_byc = read_bed(os.path.join(BED_DIR, "CDS-canonical.bed"))
    genes, gene_merged, gene_bp = load_cds()
    cds_total = sum(total_len(merge([(s, e) for s, e, _ in v])) for v in cds_byc.values())
    print("  CDS canónico: %.2f Mb, %d genes" % (cds_total / 1e6, len(genes)))

    print("Parseando tablas NAR 2025...")
    tabs = parse_nar()
    empirical = build_empirical(tabs)
    print("  %d kits empíricos" % len(empirical))

    print("Calculando cobertura de diseño por kit...")
    kits, kit_gene_pct, chrom_cov, core_bp = build_designs(cds_byc, genes, gene_merged, gene_bp)
    for k in kits:
        print("  %-34s %7.2f Mb  CCDS %6.2f%%  (genes 100%%: %5d, 0%%: %4d)" % (
            k["id"], k["target_mb"], k["design_ccds_pct"], k["genes_complete"], k["genes_zero"]))

    # enlace con empíricos
    for e in empirical:
        e["design_id"] = NAR_TO_DESIGN.get(e["kit"])
    for k in kits:
        k["empirical"] = [e["kit"] for e in empirical if e.get("design_id") == k["id"]] or None

    # genes: pct por kit (matriz genes x kits), sin el grupo sin símbolo
    genes_out = [g for g in genes if g not in (".", "")]
    out_genes = {
        "genes": genes_out,
        "cds_bp": [gene_bp[g] for g in genes_out],
        "kits": [k["id"] for k in kits],
        "pct": {k["id"]: [kit_gene_pct[k["id"]][genes.index(g)] for g in genes_out] for k in kits},
    }

    meta = {
        "build": "hg38 / GRCh38",
        "reference": "CDS canónico (Consensus CDS, BED de AstraZeneca-NGS/reference_data)",
        "cds_total_bp": cds_total,
        "core_cds_bp": core_bp,
        "core_cds_pct": round(100.0 * core_bp / cds_total, 2),
        "n_genes": len(genes),
        "sources": [
            {
                "name": "AstraZeneca-NGS/reference_data (hg38/bed)",
                "url": "https://github.com/AstraZeneca-NGS/reference_data",
                "use": "Regiones diana de diseño de 17 exomas comerciales + CDS canónico (denominador)"
            },
            {
                "name": "NAR Genomics & Bioinformatics 2025, lqaf115 (PMC12408908)",
                "url": "https://doi.org/10.1093/nargab/lqaf115",
                "use": "Tablas 1-2: cobertura de CCDS por el diseño y rendimiento empírico a 40M reads (10x/20x)"
            },
        ],
        "chrom": chrom_cov,
        "kits": kits,
        "empirical": empirical,
        "nar_tables": [t["caption"] for t in tabs],
    }

    with open(os.path.join(OUT_DIR, "exome_data.json"), "w") as fh:
        json.dump(meta, fh, separators=(",", ":"), ensure_ascii=False)
    with open(os.path.join(OUT_DIR, "genes_data.json"), "w") as fh:
        json.dump(out_genes, fh, separators=(",", ":"), ensure_ascii=False)
    print("Escrito", OUT_DIR)


if __name__ == "__main__":
    main()
