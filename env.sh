#!/usr/bin/env bash
# Pinned provenance for the SH3 coupling benchmark.
#
# Everything this pipeline depends on that is not in this repository is named
# here with a version, a URL and a checksum. Nothing downstream fetches anything
# that is not listed in this file.
#
# Sourced by run.sh, containers/build.sh and every stage script.

set -euo pipefail

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export ROOT
export DATA_DIR="${DATA_DIR:-$ROOT/data}"
export RESULTS_DIR="${RESULTS_DIR:-$ROOT/results}"
export RAW_DIR="$DATA_DIR/raw"
export REFERENCE_DIR="$ROOT/reference"
export SIF_DIR="${SIF_DIR:-$ROOT/containers}"

# Each image is either a single-file .sif or an unpacked sandbox directory.
# Apptainer runs both the same way, so everything downstream just uses the path.
#
# Why sandboxes exist at all: without squashfuse or a setuid starter, apptainer
# cannot mount a .sif and extracts the whole thing to a temporary directory on
# EVERY exec. For a 4.6 GB image that is minutes of I/O per call, and it fails
# outright if the scratch filesystem is smaller than the unpacked image.
# containers/build.sh detects that case and builds sandboxes instead.
_resolve_image() {
    local name="$1"
    if [[ -f "$SIF_DIR/$name.sif" ]]; then
        echo "$SIF_DIR/$name.sif"
    elif [[ -d "$SIF_DIR/$name" ]]; then
        echo "$SIF_DIR/$name"
    else
        echo "$SIF_DIR/$name.sif"   # the path the error message should name
    fi
}
export EVOGUIDE_SIF="$(_resolve_image evoguide)"
export TMOL_SIF="$(_resolve_image tmol)"
export THERMOMPNN_SIF="$(_resolve_image thermompnn)"

# Where apptainer unpacks things, at build time and at run time. /tmp is a
# modest tmpfs on many machines and these images are large.
export APPTAINER_TMPDIR="${APPTAINER_TMPDIR:-$SIF_DIR/_build/tmp}"

# Flags for a GPU container run. --nv is enough nearly everywhere.
#
# On WSL2 it is not: the CUDA driver library lives in /usr/lib/wsl/lib, which
# is not a path --nv knows about, so the container gets nvidia-smi but no
# libcuda and torch quietly reports no GPU -- which would send the physics arm
# onto the CPU and make it about 20x slower, without any error.
GPU_RUN=(--nv)
if [[ -e /usr/lib/wsl/lib/libcuda.so.1 ]]; then
    GPU_RUN+=(--bind /usr/lib/wsl --env "LD_LIBRARY_PATH=/usr/lib/wsl/lib")
fi

# ---------------------------------------------------------------------------
# Upstream software
# ---------------------------------------------------------------------------

# EvoGuide (GPL-3.0). containers/evoguide.def pip-installs this tarball
# directly; the pin lives in the def, as it does for tmol and ThermoMPNN-D.
export EVOGUIDE_VERSION="1.0.0"
export EVOGUIDE_REPO="nebiolabs/EvoGuide"
export EVOGUIDE_TAG="v${EVOGUIDE_VERSION}"
export EVOGUIDE_URL="https://github.com/${EVOGUIDE_REPO}/archive/refs/tags/${EVOGUIDE_TAG}.tar.gz"

# tmol (BSD-3-Clause), Leaver-Fay et al., arXiv:2611.21857.
# cu12 and not cu13: cu130 wheels will not load against a CUDA 12.x driver.
export TMOL_VERSION="1.1.0"
export TMOL_EXTRA="cu12"
export TORCH_VERSION="2.11.0"
export TORCH_CUDA_TAG="cu128"
export TORCH_INDEX_URL="https://download.pytorch.org/whl/${TORCH_CUDA_TAG}"
export TMOL_PYTHON="3.12"

# ThermoMPNN-D (MIT), Dieckhaus & Kuhlman, Protein Sci. 2025, doi:10.1002/pro.70003.
# Upstream has no tags and no releases, so the pin is a commit.
export THERMOMPNN_REPO="https://github.com/Kuhlman-Lab/ThermoMPNN-D.git"
export THERMOMPNN_COMMIT="df9a75aaddb674a7c4c193005031fc0536d325fb"
export THERMOMPNN_DIR="/opt/ThermoMPNN-D"

# ---------------------------------------------------------------------------
# Input data
# ---------------------------------------------------------------------------

# Tsuboyama et al. 2023, Nature 620:434. Zenodo record 7992926
# (DOI 10.5281/zenodo.7992926), CC-BY-4.0.
export ZENODO_RECORD="7992926"
export ZENODO_BASE="https://zenodo.org/records/${ZENODO_RECORD}/files"

export TSUBOYAMA_TABLES_FILE="Data_tables_for_figs.zip"
export TSUBOYAMA_TABLES_URL="${ZENODO_BASE}/${TSUBOYAMA_TABLES_FILE}?download=1"
export TSUBOYAMA_TABLES_SHA256="69f6d5a68ba961759879ab60b3f168b8fad1bce0b0b810ac490fe85001515890"

export TSUBOYAMA_AF_FILE="AlphaFold_model_PDBs.zip"
export TSUBOYAMA_AF_URL="${ZENODO_BASE}/${TSUBOYAMA_AF_FILE}?download=1"
export TSUBOYAMA_AF_SHA256="70c6da80c91493b603d4319a16b1f59be0f261dfd2079f0c8710ccb49829575d"

# Pfam PF00018 (SH3_1) full alignment, via the InterPro API. InterPro serves the
# current Pfam release only, so this URL is not itself a pin -- the checksum is,
# and reference/sh3_40k.fasta.gz is the real guarantee. Fetched only with
# --rebuild-msa.
export PFAM_ACCESSION="PF00018"
export PFAM_URL="https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/${PFAM_ACCESSION}/?annotation=alignment:full&download"
export PFAM_SHA256="bd5b198f15bd5a1773a66753fc1e825d918f122a27aceca26eabd859afee14fe"

# The derived alignment, vendored so GREMLIN is pinned against Pfam drift.
export MSA_GZ="$REFERENCE_DIR/sh3_40k.fasta.gz"
export MSA_FASTA_SHA256="25564269253446a309a82775fde1b220a1ce2025e382b258a793d8e560cb9836"

# ---------------------------------------------------------------------------
# Analysis parameters (these are the numbers FINDINGS section 3i/3j used)
# ---------------------------------------------------------------------------
export MSA_MAX_SEQS=40000
export MSA_MAX_GAP_FRAC=0.25
export MSA_SEED=0

export GREMLIN_EFF_CUTOFF=0.8
export GREMLIN_OPT_ITER=100
export GREMLIN_MIN_SEP=0

export THERMOMPNN_DISTANCE=13.0
export THERMOMPNN_THRESHOLD=100.0
export THERMOMPNN_BATCH_SIZE=2048

export TMOL_SEED=11

# The seven SH3 domains, and the Pfam full-alignment row each construct maps on
# to. Verified residue-for-residue in FINDINGS section 3i.
export QUICK_DOMAIN="2M0Y"
export ALL_DOMAINS="1YP5 1ZLM 2BTT 2KGT 2M0Y 1GL5 1Y0M"
