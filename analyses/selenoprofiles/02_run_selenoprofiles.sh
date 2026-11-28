#!/usr/bin/env bash
# ============================================================
# PASO 2 — Selenoprofiles 4.4.9 sobre genoma O. degus
# Altimiras, Travisany, Pavez, García (2026)
# ============================================================
# Dependencias resueltas (macOS ARM64):
#   - blast-legacy 2.2.26 (blastall, formatdb)
#   - exonerate 2.4.0 (fastafetch, fastaindex wrapper)
#   - gawk 5.4.0
#   - -dont_genewise: wise2 no disponible en ARM64 via conda
# ============================================================
set -euo pipefail

source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate selenoproteoma

# IMPORTANTE: Selenoprofiles no acepta espacios en rutas.
# El genoma completo se accede vía symlink en ~/seleno_analysis/
BASE="$(cd "$(dirname "$0")/../../.." && pwd)"   # folder that holds SELENOPROTEOMA and DEGUS GENOME 2.0
GENOME_ORIG="$BASE/DEGUS GENOME 2.0/assembly_final.sorted.headerRenamed.chrAssigned.contamFiltered.fasta"
WORKDIR="$HOME/seleno_analysis"
GENOME="$WORKDIR/odegus_genome.fasta"          # symlink sin espacios
OUTDIR="$BASE/SELENOPROTEOMA/analyses/selenoprofiles"
TESTDIR="$WORKDIR/test_chr6"
FULLDIR="$WORKDIR/full"

echo "============================================================"
echo "SELENOPROFILES 4.4.9 — O. degus selenoproteome"
echo "============================================================"
echo "Genome: $GENOME_ORIG"
echo "WorkDir: $WORKDIR"
echo ""

# Crear symlink del genoma (sin espacios en la ruta)
mkdir -p "$WORKDIR"
if [ ! -L "$GENOME" ] && [ ! -f "$GENOME" ]; then
    ln -s "$GENOME_ORIG" "$GENOME"
    echo "Symlink creado: $GENOME → $GENOME_ORIG"
fi

# ── TEST: solo GPx en chr6 ────────────────────────────────────
if [ "${1:-}" = "test" ] || [ "${1:-}" = "all" ]; then
    echo "==> TEST: GPx family en chr6..."
    mkdir -p "$TESTDIR"

    selenoprofiles \
        -o "$TESTDIR/" \
        -t "$HOME/seleno_analysis/chr6.fasta" \
        -s "Octodon_degus" \
        -p GPx \
        -output_gff \
        -dont_genewise

    echo ""
    echo "==> Resultados test (GPx, chr6):"
    find "$TESTDIR" -name "*.gff" -o -name "*.p2g" 2>/dev/null | head -20
    echo "✅ TEST completado"
fi

# ── FULL: todos los perfiles, genoma completo ─────────────────
if [ "${1:-}" = "full" ] || [ "${1:-}" = "all" ]; then
    echo ""
    echo "==> FULL: todos los perfiles en genoma completo..."
    echo "    (Estimado: 4-10 horas en genoma 3.2 GB)"
    mkdir -p "$FULLDIR"

    # Crear índice del genoma completo si no existe
    if [ ! -f "$GENOME.nin" ]; then
        echo "  Formateando genoma con formatdb..."
        cd "$WORKDIR"
        rm -rf /tmp/formatting_database
        formatdb -i "$GENOME" -o T -p F
    fi

    nohup selenoprofiles \
        -o "$FULLDIR/" \
        -t "$GENOME" \
        -s "Octodon_degus" \
        -p GPx,TXNRD,DIO,SELENOP,SELENOF,SELENOH,SELENOI,SELENOK,SELENOM,SELENON,SELENOO,SELENOS,SELENOT,SELENOV,SELENOW,MSRB1,EFSec,SECISBP2 \
        -output_gff \
        -dont_genewise \
        2>&1 | tee "$FULLDIR/selenoprofiles_run.log" &

    echo "  PID: $!"
    echo "  Log: $FULLDIR/selenoprofiles_run.log"
    echo "  Monitorear con: tail -f $FULLDIR/selenoprofiles_run.log"
    echo "✅ FULL corriendo en background"
fi

if [ -z "${1:-}" ]; then
    echo "Uso: $0 test|full|all"
    echo "  test = solo GPx en chr6 (validación, ~5 min) ✅ VALIDADO"
    echo "  full = todos los perfiles, genoma completo (~4-10h, background)"
    echo "  all  = test primero, luego full"
fi
