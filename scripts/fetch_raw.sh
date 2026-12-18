#!/usr/bin/env bash
# Descarga los datos crudos públicos necesarios para scripts/build_data.py
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/raw/bed

if [ ! -d /tmp/azref ]; then
  git clone --depth 1 https://github.com/AstraZeneca-NGS/reference_data /tmp/azref
fi
cp /tmp/azref/hg38/bed/*.bed data/raw/bed/

# Texto completo (XML) del artículo NAR 2025 lqaf115 / PMC12408908
curl -sL "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12408908/fullTextXML" \
  -o data/raw/nar_full.xml

echo "Listo: $(ls data/raw/bed | wc -l) BED + nar_full.xml"
