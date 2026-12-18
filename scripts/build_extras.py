#!/usr/bin/env python3
"""
Datos extra para la web (fusión con la antigua Exome Coverage Advisor):
  1. web/data/cds_intervals.json  -> intervalos CDS canónicos fusionados por gen,
     para calcular en el navegador la cobertura de un BED subido por el usuario.
  2. web/data/panels.json         -> paneles clínicos de PanelApp GEL (genes que
     existen en el CDS canónico, como índices de genes_data.json).

Caché de PanelApp en data/raw/panelapp/ (se reutiliza entre ejecuciones; borrar
para refrescar).
"""
import gzip
import json
import os
import sys
import time
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BED = os.path.join(ROOT, "data", "raw", "bed", "CDS-canonical.bed")
OUT = os.path.join(ROOT, "web", "data")
CACHE = os.path.join(ROOT, "data", "raw", "panelapp")
PANELAPP = "https://panelapp.genomicsengland.co.uk/api/v1"
CHROMS = ["chr%d" % i for i in range(1, 23)] + ["chrX", "chrY", "chrM"]


def merge(iv):
    if not iv:
        return []
    iv = sorted(iv)
    out = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return [(s, e) for s, e in out]


def build_intervals():
    gd = json.load(open(os.path.join(OUT, "genes_data.json")))
    genes = gd["genes"]
    gidx = {g: i for i, g in enumerate(genes)}
    per = defaultdict(lambda: defaultdict(list))  # gene -> chrom -> [(s,e)]
    with open(BED) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            g = f[3]
            if g not in gidx:
                continue
            per[g][f[0]].append((int(f[1]), int(f[2])))
    chroms = {c: [] for c in CHROMS}
    bp = [0] * len(genes)
    for g, byc in per.items():
        gi = gidx[g]
        for c, ivs in byc.items():
            if c not in chroms:
                continue
            m = merge(ivs)
            bp[gi] += sum(e - s for s, e in m)
            flat = chroms[c]
            for s, e in m:
                flat.extend((s, e, gi))
    for c in chroms:
        flat = chroms[c]
        # ordenar por inicio manteniendo las triplas
        trip = sorted(zip(flat[0::3], flat[1::3], flat[2::3]))
        chroms[c] = [x for t in trip for x in t]
    out = {"genes": len(genes), "bp": bp, "chroms": chroms}
    p = os.path.join(OUT, "cds_intervals.json")
    with open(p, "w") as fh:
        json.dump(out, fh, separators=(",", ":"))
    print("cds_intervals.json: %d intervalos, %.2f Mb, %d genes" % (
        sum(len(v) // 3 for v in chroms.values()), sum(bp) / 1e6, len(genes)))
    return genes, gidx


def get_json(url, cache_path=None):
    if cache_path and os.path.exists(cache_path):
        return json.load(open(cache_path))
    req = urllib.request.Request(url, headers={"User-Agent": "exome-coverage/1.0"})
    data = None
    for attempt in range(6):
        try:
            with urllib.request.urlopen(req, timeout=40) as r:
                data = json.load(r)
            break
        except urllib.error.HTTPError as e:
            if e.code == 404 or attempt == 5:
                raise
            if e.code == 429:
                time.sleep(5 * (attempt + 1))
            else:
                time.sleep(3 * (attempt + 1))
            continue
        except Exception:
            if attempt == 5:
                raise
            time.sleep(2 * (attempt + 1))
    if cache_path:
        with open(cache_path, "w") as fh:
            json.dump(data, fh)
    return data


def build_panels(genes, gidx):
    os.makedirs(CACHE, exist_ok=True)
    upper = {g.upper(): i for i, g in enumerate(genes)}
    # lista de paneles (paginada)
    panels, url = [], PANELAPP + "/panels/?format=json&page_size=500"
    while url:
        d = get_json(url)
        panels.extend(d["results"])
        url = d.get("next")
    print("PanelApp: %d paneles" % len(panels))

    def fetch_one(p):
        pid = p["id"]
        cp = os.path.join(CACHE, "panel_%d.json" % pid)
        if os.path.exists(cp):
            d = json.load(open(cp))
            genes_raw = [g.get("gene_data", {}).get("gene_symbol") for g in d]
        else:
            base = "%s/panels/%d/genes/?format=json" % (PANELAPP, pid)
            first = get_json(base + "&page_size=500")
            n_pages = max(1, -(-int(first.get("count") or len(first["results"])) // 100))
            if n_pages > 30:
                # superpaneles (p. ej. 486 "Paediatric disorders", 9 916 genes): la API
                # devuelve 500 en sus páginas profundas; no se pueden descargar enteros
                print("  panel %d: %d págs, omitido (superpanel)" % (pid, n_pages), file=sys.stderr, flush=True)
                return pid, [], 0
            pages = [first["results"]]
            def _page(pg):
                try:
                    return get_json(base + "&page=%d&page_size=500" % pg)["results"]
                except Exception as e:
                    print("  !! panel %d pág %d: %s" % (pid, pg, e), file=sys.stderr)
                    return None
            if n_pages > 1:
                with ThreadPoolExecutor(max_workers=3) as pe:
                    sub = list(pe.map(_page, range(2, n_pages + 1)))
                if any(x is None for x in sub):
                    return pid, [], 0
                pages.extend(sub)
            genes_raw = []
            for res in pages:
                for g in res:
                    sym = (g.get("gene_data") or {}).get("gene_symbol") or g.get("entity_name")
                    genes_raw.append(sym)
            print("  panel %d: %d genes (%d págs)" % (pid, len(genes_raw), n_pages), file=sys.stderr, flush=True)
            with open(cp, "w") as fh:
                json.dump([{"gene_data": {"gene_symbol": s}} for s in genes_raw if s], fh)
        idx = sorted({upper[s.upper()] for s in genes_raw if s and s.upper() in upper})
        time.sleep(0.3)
        return pid, idx, len(genes_raw)

    out = []
    with ThreadPoolExecutor(max_workers=1) as ex:
        for pid, idx, n in ex.map(fetch_one, panels):
            if not idx:
                continue
            out.append((pid, idx, n))
    out.sort(key=lambda t: t[0])
    by_id = {p["id"]: p for p in panels}
    res = []
    for pid, idx, n in out:
        p = by_id[pid]
        res.append({
            "id": pid,
            "name": p["name"],
            "group": p.get("disease_group") or "",
            "version": p.get("version") or "",
            "n_panel": n,
            "n_cds": len(idx),
            "g": idx,
        })
    res.sort(key=lambda r: r["name"].lower())
    data = {
        "source": "PanelApp Genomics England (panelapp.genomicsengland.co.uk), snapshot " + time.strftime("%Y-%m-%d"),
        "url": "https://panelapp.genomicsengland.co.uk/",
        "panels": res,
    }
    with open(os.path.join(OUT, "panels.json"), "w") as fh:
        json.dump(data, fh, separators=(",", ":"), ensure_ascii=False)
    print("panels.json: %d paneles con genes en CDS, %d genes en total" % (
        len(res), sum(r["n_cds"] for r in res)))


if __name__ == "__main__":
    genes, gidx = build_intervals()
    if "--no-panels" not in sys.argv:
        build_panels(genes, gidx)
