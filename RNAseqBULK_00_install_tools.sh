#!/usr/bin/env bash
##########################################################################
# Install everything the RNA-seq pipeline needs WITHOUT conda and WITHOUT root.
# All tools go into one folder in your home (default ~/rnaseq_tools):
#
#   STAR 2.7.11b      static Linux binary (GitHub release)
#   samtools 1.21     compiled from source (needs gcc + make)
#   FastQC 0.12.1     zip (needs Java; optional)
#   MultiQC, deepTools  Python virtual environment (pip)
#   R packages        DESeq2, ashr, limma, pheatmap, ggplot2, ggrepel
#                     into a personal R library (needs R already installed)
#
# Run once:
#   bash 00_install_tools.sh
# Then the pipeline loads the tools automatically from ~/rnaseq_tools/env.sh
# (or run `source ~/rnaseq_tools/env.sh` yourself in a terminal).
#
# Already-installed tools are detected and skipped. Safe to re-run.
##########################################################################
set -uo pipefail

PREFIX=${PREFIX:-$HOME/rnaseq_tools}
STAR_VER=2.7.11b
SAMTOOLS_VER=1.21
FASTQC_VER=0.12.1
JOBS=${JOBS:-8}

BIN=$PREFIX/bin
SRC=$PREFIX/src
RLIB=$PREFIX/Rlib
mkdir -p "$BIN" "$SRC" "$RLIB"
export PATH=$BIN:$PATH
export R_LIBS_USER=$RLIB

say () { printf '\n==== %s\n' "$*"; }
have () { command -v "$1" >/dev/null 2>&1; }
fetch () {   # url  output
    if have wget; then wget -q -O "$2" "$1"; else curl -fsSL -o "$2" "$1"; fi
}
have wget || have curl || { echo "ERROR: need wget or curl"; exit 1; }

#### ---- Prerequisites ------------------------------------------------------
say "Checking system prerequisites"
for t in gcc make python3 unzip; do
    have $t && echo "  ok   $t" || echo "  MISSING $t"
done
have java    && echo "  ok   java (FastQC)"     || echo "  missing java -> FastQC will be skipped"
have Rscript && echo "  ok   R ($(Rscript --version 2>&1 | grep -o '[0-9]\+\.[0-9]\+\.[0-9]\+' | head -1))" \
             || echo "  MISSING R -> ask IT for 'r-base' (sudo apt install r-base r-base-dev)"

#### ---- STAR ---------------------------------------------------------------
say "STAR"
if have STAR; then
    echo "  already available: $(command -v STAR) ($(STAR --version))"
else
    fetch "https://github.com/alexdobin/STAR/releases/download/${STAR_VER}/STAR_${STAR_VER}.zip" "$SRC/star.zip" \
        && unzip -q -o "$SRC/star.zip" -d "$SRC" \
        && cp "$SRC/STAR_${STAR_VER}/Linux_x86_64_static/STAR" "$BIN/STAR" \
        && chmod +x "$BIN/STAR" \
        && echo "  installed STAR $("$BIN/STAR" --version)" \
        || echo "  FAILED to install STAR"
fi

#### ---- samtools -----------------------------------------------------------
say "samtools"
if have samtools; then
    echo "  already available: $(command -v samtools) ($(samtools --version | head -1))"
else
    opts=(--prefix="$PREFIX" --without-curses --disable-libcurl)
    # compression libraries are optional; disable them if their headers are not installed
    echo '#include <bzlib.h>' | gcc -E - >/dev/null 2>&1 || opts+=(--disable-bz2)
    echo '#include <lzma.h>'  | gcc -E - >/dev/null 2>&1 || opts+=(--disable-lzma)
    if ! echo '#include <zlib.h>' | gcc -E - >/dev/null 2>&1; then
        echo "  FAILED: zlib headers missing (ask IT for zlib1g-dev)"
    else
        ( cd "$SRC" \
          && fetch "https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VER}/samtools-${SAMTOOLS_VER}.tar.bz2" samtools.tar.bz2 \
          && tar xjf samtools.tar.bz2 \
          && cd "samtools-${SAMTOOLS_VER}" \
          && ./configure "${opts[@]}" > ../samtools_configure.log 2>&1 \
          && make -j "$JOBS" > ../samtools_make.log 2>&1 \
          && make install > ../samtools_install.log 2>&1 ) \
          && echo "  installed $("$BIN/samtools" --version | head -1)" \
          || echo "  FAILED: see $SRC/samtools_*.log"
    fi
fi

#### ---- FastQC (optional) --------------------------------------------------
say "FastQC"
if have fastqc; then
    echo "  already available: $(command -v fastqc)"
elif ! have java; then
    echo "  skipped (no Java); the pipeline will skip FastQC"
else
    fetch "https://www.bioinformatics.babraham.ac.uk/projects/fastqc/fastqc_v${FASTQC_VER}.zip" "$SRC/fastqc.zip" \
        && unzip -q -o "$SRC/fastqc.zip" -d "$SRC" \
        && chmod +x "$SRC/FastQC/fastqc" \
        && ln -sf "$SRC/FastQC/fastqc" "$BIN/fastqc" \
        && echo "  installed FastQC $FASTQC_VER" \
        || echo "  FAILED (optional; the pipeline will skip FastQC)"
fi

#### ---- MultiQC + deepTools (Python venv) ----------------------------------
say "MultiQC + deepTools"
VENV=$PREFIX/venv
if [[ ! -x $VENV/bin/python ]]; then
    python3 -m venv "$VENV" 2>/dev/null || {
        echo "  python3 -m venv not available; trying virtualenv via pip --user"
        python3 -m pip install --user --quiet virtualenv && python3 -m virtualenv -q "$VENV"
    }
fi
if [[ -x $VENV/bin/python ]]; then
    "$VENV/bin/python" -m pip install --quiet --upgrade pip
    "$VENV/bin/python" -m pip install --quiet multiqc deeptools \
        && for t in multiqc bamCoverage; do ln -sf "$VENV/bin/$t" "$BIN/$t"; done \
        && echo "  installed multiqc $("$BIN/multiqc" --version 2>&1 | grep -o '[0-9][0-9.]*' | head -1), deepTools $("$BIN/bamCoverage" --version 2>&1 | grep -o '[0-9][0-9.]*' | head -1)" \
        || echo "  FAILED pip install (see messages above)"
else
    echo "  FAILED: could not create a Python virtual environment"
fi

#### ---- R packages ---------------------------------------------------------
say "R packages (personal library $RLIB)"
if have Rscript; then
    # 1) install (detect packages WITHOUT loading them, so old system versions are not locked in)
    Rscript - <<'EOF'
lib <- Sys.getenv("R_LIBS_USER"); .libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 4)
inst <- function(p) nzchar(system.file(package = p))
ver_ok <- function(p, min) inst(p) && utils::packageVersion(p, lib.loc = .libPaths()) >= min
cran <- c("BiocManager", "ashr", "pheatmap", "ggrepel")
cran <- cran[!vapply(cran, inst, logical(1))]
if (!ver_ok("ggplot2", "3.5.0")) cran <- c("ggplot2", cran)   # ggrepel needs ggplot2 >= 3.5
if (length(cran)) install.packages(cran, lib = lib)
bioc <- c("DESeq2", "limma"); bioc <- bioc[!vapply(bioc, inst, logical(1))]
if (length(bioc)) BiocManager::install(bioc, lib = lib, update = FALSE, ask = FALSE)
EOF
    # 2) verify in a fresh R process, printing the real error for anything that fails to load
    Rscript - <<'EOF'
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
for (p in c("DESeq2", "ashr", "limma", "pheatmap", "ggplot2", "ggrepel")) {
  r <- tryCatch({ loadNamespace(p); as.character(packageVersion(p)) },
                error = function(e) paste("MISSING ->", conditionMessage(e)))
  cat(sprintf("  %-9s %s\n", p, r))
}
EOF
else
    echo "  skipped: R is not installed"
fi

#### ---- env file + summary -------------------------------------------------
cat > "$PREFIX/env.sh" <<EOF
# Load the RNA-seq tools installed by 00_install_tools.sh
export PATH="$BIN:\$PATH"
export R_LIBS_USER="$RLIB"
EOF

say "Summary"
for t in STAR samtools fastqc multiqc bamCoverage Rscript; do
    if have $t; then printf '  %-12s OK      %s\n' "$t" "$(command -v $t)"
    else             printf '  %-12s MISSING\n' "$t"; fi
done
echo
echo "Required for the pipeline: STAR, samtools, Rscript (+ DESeq2, ashr)."
echo "Optional: fastqc, multiqc, bamCoverage (steps are skipped if missing)."
echo "Tools are loaded with: source $PREFIX/env.sh"
