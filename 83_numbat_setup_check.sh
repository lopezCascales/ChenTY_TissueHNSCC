#!/usr/bin/env bash
# =============================================================================
# 83_numbat_setup_check.sh -- comprueba (y opcionalmente descarga) lo que necesita
# el pileup/fase de Numbat del script 81:
#   herramientas: cellsnp-lite, eagle, samtools, bcftools, Rscript + paquete R numbat
#   referencias hg38 (en ./ref_numbat): VCF 1000G SNPs, panel de fase 1000G, mapa genetico
# Uso:
#   bash 83_numbat_setup_check.sh            # solo comprueba
#   bash 83_numbat_setup_check.sh -d         # ademas descarga las referencias que falten
#   bash 83_numbat_setup_check.sh -r DIR     # carpeta de referencias (por defecto ref_numbat)
# No instala programas: te dice cuales faltan y como (conda).
# =============================================================================
set -uo pipefail
export LC_ALL=C LC_NUMERIC=C

REF=ref_numbat
DOWNLOAD=0
while getopts "dr:" o; do
  case $o in d) DOWNLOAD=1;; r) REF=$OPTARG;; *) echo "uso: $0 [-d] [-r DIR]"; exit 1;; esac
done

# URLs publicas (las de la documentacion de Numbat / cellsnp-lite / Eagle)
URL_VCF="https://sourceforge.net/projects/cellsnp/files/SNPlist/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz"
URL_PANEL="http://pklab.med.harvard.edu/teng/data/1000G_hg38.zip"
URL_GMAP="https://storage.googleapis.com/broad-alkesgroup-public/Eagle/downloads/tables/genetic_map_hg38_withX.txt.gz"

bad=0
ok()   { printf "  [ OK ] %s\n" "$1"; }
miss() { printf "  [FALTA] %s\n" "$1"; bad=$((bad+1)); }

echo "== Herramientas =="
for t in cellsnp-lite eagle samtools bcftools Rscript; do
  if command -v "$t" >/dev/null 2>&1; then ok "$t -> $(command -v "$t")"; else miss "$t"; fi
done
if command -v Rscript >/dev/null 2>&1; then
  if Rscript -e 'quit(status = !requireNamespace("numbat", quietly = TRUE))' >/dev/null 2>&1; then
    ok "paquete R numbat ($(Rscript -e 'cat(as.character(packageVersion("numbat")))' 2>/dev/null))"
    ps=$(Rscript -e 'cat(system.file("bin","pileup_and_phase.R",package="numbat"))' 2>/dev/null)
    if [ -n "$ps" ] && [ -f "$ps" ]; then
      ok "pileup_and_phase.R -> $ps"
      if Rscript "$ps" --help 2>&1 | grep -q "cellTAG" && Rscript "$ps" --help 2>&1 | grep -q "UMItag"; then
        ok "acepta --cellTAG / --UMItag"
      else
        miss "tu pileup_and_phase.R no acepta --cellTAG/--UMItag (reinstala numbat desde GitHub)"
      fi
    else
      miss "pileup_and_phase.R no encontrado dentro del paquete numbat"
    fi
  else
    miss "paquete R numbat (devtools::install_github('kharchenkolab/numbat'))"
  fi
fi

echo; echo "== Referencias hg38 en $REF =="
mkdir -p "$REF"
if [ "$DOWNLOAD" -eq 1 ]; then
  command -v curl >/dev/null 2>&1 || { echo "curl no disponible"; exit 1; }
  [ -f "$REF/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz" ] || curl -L -o "$REF/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz" "$URL_VCF"
  [ -f "$REF/genetic_map_hg38_withX.txt.gz" ] || curl -L -o "$REF/genetic_map_hg38_withX.txt.gz" "$URL_GMAP"
  if [ ! -d "$REF/1000G_hg38" ]; then
    curl -L -o "$REF/1000G_hg38.zip" "$URL_PANEL" && unzip -q -o "$REF/1000G_hg38.zip" -d "$REF" && rm -f "$REF/1000G_hg38.zip"
  fi
fi

[ -s "$REF/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz" ] && ok "VCF SNPs 1000G ($(du -h "$REF/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz" | cut -f1))" || miss "VCF SNPs 1000G"
[ -s "$REF/genetic_map_hg38_withX.txt.gz" ] && ok "mapa genetico Eagle" || miss "mapa genetico Eagle"
if [ -d "$REF/1000G_hg38" ] && [ -n "$(ls "$REF/1000G_hg38" 2>/dev/null | head -n 1)" ]; then
  ok "panel de fase 1000G_hg38 ($(ls "$REF/1000G_hg38" | wc -l) ficheros)"
  ls "$REF/1000G_hg38" | head -n 3 | sed 's/^/        /'
else
  miss "panel de fase 1000G_hg38 (carpeta con los .vcf.gz/.bcf por cromosoma)"
fi

echo; echo "== Nombres de cromosoma (BAM vs VCF) =="
BAM=$(ls /media/lopez_cascales/DATA2/MAYTE/tissue_TYC/bamfiles/*.bam 2>/dev/null | head -n 1)
if [ -n "${BAM:-}" ] && command -v samtools >/dev/null 2>&1 && [ -s "$REF/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz" ]; then
  sq=$(samtools view -H "$BAM" | awk '/^@SQ/{print $2; exit}')
  v1=$(zcat -f "$REF/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz" | grep -v '^#' | head -n 1 | cut -f1)
  echo "  BAM: $sq | VCF: $v1"
  case "$sq" in SN:chr*) a=1;; *) a=0;; esac
  case "$v1" in chr*) b=1;; *) b=0;; esac
  [ "$a" = "$b" ] && ok "misma convencion (chr/sin chr)" || miss "convencion distinta: renombrar el VCF con bcftools annotate --rename-chrs"
else
  echo "  (se omite: falta BAM, samtools o el VCF)"
fi

echo
if [ "$bad" -eq 0 ]; then
  echo "TODO LISTO: puedes lanzar el script 81 con STEPS <- c(\"pileup\", \"numbat\", \"collect\")"
else
  echo "Faltan $bad cosas. Instalacion tipica (conda/mamba):"
  echo "  mamba create -n numbat -c bioconda -c conda-forge cellsnp-lite eagle samtools bcftools r-base"
  echo "  (R: devtools::install_github('kharchenkolab/numbat'))"
  echo "Para descargar las referencias:  bash $0 -d"
  exit 1
fi
