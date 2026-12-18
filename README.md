# Exomas comerciales: cobertura y profundidad

Web estática para comparar, de forma gráfica, la cobertura y la profundidad de los
exomas comerciales habituales a partir de datos públicos.

Aplicación: `web/index.html` (sin dependencias externas, SVG generado en el navegador).
Datos: `web/data/exome_data.json` y `web/data/genes_data.json` (generados por `scripts/build_data.py`).

## Qué muestra

| Pestaña | Contenido |
|---|---|
| Panorámica | % de CDS canónico incluido en la diana de cada diseño (BED) frente al tamaño de la diana; tabla ordenable con CDS %, CDS ±25/±100 pb, genes 100 % / 0 % |
| Rendimiento empírico | Captura a 10×/20× por región (diana, ±25, ±100, CCDS, CCDS±25) a 40M reads; profundidad media vs Fold-80; diseño vs captura real; tabla completa |
| Gen / cobertura | % de CDS de un gen cualquiera (19 586 genes) en cada uno de los diseños; lista de genes peor cubiertos por kit |
| Paneles clínicos | Cobertura de un panel de PanelApp (433 paneles) o de una lista de genes propia en los 17 diseños: % ponderado del CDS del panel, genes 100 %/parcial/0 %, y genes peor cubiertos de un diseño |
| Mi BED | Sube tu propio BED (o `.bed.gz`) y se calcula en el navegador su cobertura del CDS canónico frente a los 17 diseños, por cromosoma, genes peor cubiertos y detalle por exón |
| Cromosomas | Heatmap % de CDS cubierto por cromosoma y diseño |
| Método y fuentes | Definiciones, limitaciones y procedencia de los datos |

## Fuentes (datos reales, sin cifras inventadas)

1. **AstraZeneca-NGS/reference_data** — <https://github.com/AstraZeneca-NGS/reference_data>
   `hg38/bed/*.bed`: regiones diana de 17 diseños de captura y `CDS-canonical.bed`
   (CDS Consensus CDS, 32,74 Mb, 19 586 genes con símbolo) usados como denominador.
2. **NAR Genomics & Bioinformatics 2025, lqaf115** (PMC12408908) — <https://doi.org/10.1093/nargab/lqaf115>
   Tablas 1 y 2: cobertura de CCDS por el diseño de 11 kits y rendimiento empírico
   (10 muestras por kit, downsample a 40M reads): profundidad media, Fold-80 base
   penalty y % de bases a 10×/20× en diana, diana±25/±100 pb, CCDS y CCDS±25 pb.
3. **PanelApp Genomics England** — <https://panelapp.genomicsengland.co.uk/>
   Lista de paneles clínicos y sus genes (snapshot en `data/raw/panelapp/`).

## Método de cálculo

`scripts/build_data.py` lee los BED de `data/raw/bed/`, los fusiona, intersecta con
el CDS canónico (y con el CDS expandido ±25/±100 pb) y agrega por gen y cromosoma.
Las tablas del artículo se parsean del XML de texto completo de Europe PMC
(`data/raw/nar_full.xml`).

`scripts/build_extras.py` genera:

- `web/data/cds_intervals.json` — intervalos CDS fusionados por gen (para el cálculo
  en el navegador de los BED que suba el usuario; nada sale del navegador).
- `web/data/panels.json` — paneles de PanelApp con sus genes mapeados a los índices
  de `genes_data.json` (descarga con caché en `data/raw/panelapp/`; se reanuda si
  se corta). Para refrescar paneles: borrar `data/raw/panelapp/` y reejecutar.

Comprobación cruzada: el % de CDS calculado a partir de los BED reproduce la
Tabla 1 del artículo dentro de ~1-2 pp (p. ej. SureSelect V6: 91,67 % propio vs
91,78 % del artículo; V5: 88,23 vs 88,50; IDT xGen V1: 96,97 vs 98,71).

## Despliegue

- URL: https://exomecoverage.neuropedialab.org (NPM: proxy host id 29 → 192.168.0.100:8401,
  Authelia `authelia-neuro.conf` → portal `https://auth.neuropedialab.org`; el cert del vhost auth (id 1) cubre ambos dominios auth).
- Contenedor: `docker compose up -d --build` en este directorio (nginx:alpine sirviendo `web/`,
  puerto 8401).
- Repo: https://github.com/NeuropediaLAB/exome-coverage

## Regenerar y servir

```bash
python3 scripts/build_data.py                 # ~1,5 min, reescribe exome_data.json y genes_data.json
python3 scripts/build_extras.py               # intervalos CDS + paneles PanelApp (lento por rate-limit de la API; cachea)
python3 -m http.server 8890 --directory web   # http://<host>:8890
```

Docker:

```bash
docker build -t exome-coverage-web .
docker run -d --name exome-coverage -p 8890:80 exome-coverage-web
```

## Limitaciones

- Los BED publicados pueden no coincidir con la versión comercial vigente del kit.
- La cobertura de diseño no modela sesgos de GC, complejidad ni homología.
- Los datos empíricos son a 40M reads; a más reads la captura a 20× sube en todos.
- El consenso "core" es la intersección de los diseños de exoma completo (≥50 % del CDS).
- La cobertura de panel y de BED propio es de diseño (diana vs CDS), no empírica: no modela
  profundidad ni sesgos de captura.
- Esta web fusiona la antigua `exome-coverage-advisor` (Streamlit+FastAPI): se conserva la
  consulta por lista de genes/PanelApp, la subida de BED propio y el detalle por exón, ahora
  con los 17 diseños y sin depender de APIs en vivo.
- Proyecto anterior archivado en `~/produccion/exome-coverage-advisor` (repo
  `NeuropediaLAB/exome-coverage-advisor`, sin desarrollo a partir de ahora).
