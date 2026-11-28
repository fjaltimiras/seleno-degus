#!/usr/bin/env bash
# ============================================================
# PASO 0 — Instalar Miniforge3 + entorno conda selenoproteoma
# Selenoproteoma O. degus — Altimiras, Travisany, Pavez, García (2026)
# ============================================================
set -euo pipefail

echo "============================================================"
echo "PASO 0: Instalación del entorno bioinformático"
echo "============================================================"

MINIFORGE_DIR="$HOME/miniforge3"
ENV_NAME="selenoproteoma"

# ── 0a. Instalar Miniforge3 si no existe ─────────────────────
if [ ! -d "$MINIFORGE_DIR" ]; then
    echo ""
    echo "==> Descargando Miniforge3 (macOS ARM64)..."
    ARCH=$(uname -m)
    if [ "$ARCH" = "arm64" ]; then
        INSTALLER="Miniforge3-MacOSX-arm64.sh"
    else
        INSTALLER="Miniforge3-MacOSX-x86_64.sh"
    fi
    curl -L "https://github.com/conda-forge/miniforge/releases/latest/download/${INSTALLER}" \
         -o /tmp/miniforge.sh
    echo "==> Instalando Miniforge3 en $MINIFORGE_DIR..."
    bash /tmp/miniforge.sh -b -p "$MINIFORGE_DIR"
    rm /tmp/miniforge.sh
    echo "✅ Miniforge3 instalado en $MINIFORGE_DIR"
else
    echo "✅ Miniforge3 ya existe en $MINIFORGE_DIR"
fi

# Inicializar conda en la sesión actual
source "$MINIFORGE_DIR/etc/profile.d/conda.sh"
conda --version

# ── 0b. Crear entorno conda ──────────────────────────────────
if conda env list | grep -q "^$ENV_NAME "; then
    echo "✅ Entorno '$ENV_NAME' ya existe"
else
    echo ""
    echo "==> Creando entorno conda '$ENV_NAME' (Python 3.10)..."
    conda create -n "$ENV_NAME" python=3.10 -y
    echo "✅ Entorno '$ENV_NAME' creado"
fi

conda activate "$ENV_NAME"
echo "==> Entorno activo: $(conda info --envs | grep '*' | awk '{print $1}')"

# ── 0c. Instalar herramientas bioinformáticas ─────────────────
echo ""
echo "==> Instalando herramientas via bioconda/conda-forge..."
conda install -c bioconda -c conda-forge \
    infernal \
    viennarna \
    gffread \
    hmmer \
    blast \
    -y

echo ""
echo "==> Instalando selenoprofiles4 via pip..."
pip install selenoprofiles4

# Verificar instalaciones
echo ""
echo "==> Verificando instalaciones:"
echo -n "   selenoprofiles: "; selenoprofiles --version 2>&1 | head -1 || echo "ERROR"
echo -n "   cmsearch (Infernal): "; cmsearch -h 2>&1 | head -1 || echo "ERROR"
echo -n "   RNAfold (ViennaRNA): "; RNAfold --version 2>&1 | head -1 || echo "ERROR"
echo -n "   gffread: "; gffread --version 2>&1 | head -1 || echo "ERROR"

# ── 0d. Configurar Selenoprofiles (descarga perfiles HMM) ─────
echo ""
echo "==> Configurando Selenoprofiles (descarga perfiles HMM ~200 MB)..."
selenoprofiles setup
echo "✅ Selenoprofiles configurado"

echo ""
echo "============================================================"
echo "✅ PASO 0 COMPLETADO"
echo "   Para activar el entorno en futuras sesiones:"
echo "   source ~/miniforge3/etc/profile.d/conda.sh && conda activate selenoproteoma"
echo "============================================================"
