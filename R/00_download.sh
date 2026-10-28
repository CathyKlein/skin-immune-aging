#!/usr/bin/env bash
# Downloads GTEx v11 files into data/raw. Safe to re-run.
set -euo pipefail
BASE="https://storage.googleapis.com/adult-gtex"
cd "$(dirname "$0")/../data/raw"

curl -L -O "$BASE/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"
curl -L -O "$BASE/bulk-gex/v11/rna-seq/counts-by-tissue/gene_reads_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz"
curl -L -O "$BASE/annotations/v11/metadata-files/GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt"
curl -L -O "$BASE/annotations/v11/metadata-files/GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt"
curl -L -O "$BASE/annotations/v11/metadata-files/GTEx_Analysis_v11_Annotations_SubjectPhenotypesDD.xlsx"
curl -L -O "$BASE/annotations/v11/metadata-files/GTEx_Analysis_v11_Annotations_SampleAttributesDD.xlsx"

echo "Done."
ls -lh

# Sun-exposed skin, added 2026-10-27 for the paired photoexposure comparison
curl -L -O "$BASE/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_skin_sun_exposed_lower_leg.gct.gz"
