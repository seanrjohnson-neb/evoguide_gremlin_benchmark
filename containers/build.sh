#!/usr/bin/env bash
# Build the benchmark's Apptainer images.
#
#   containers/build.sh              build all three
#   containers/build.sh tmol         build one
#   containers/build.sh --sif        force single-file images
#   containers/build.sh --sandbox    force unpacked directories
#
# Options come before image names. Without one, the format is chosen from what
# this host's apptainer can actually mount (see below).
#
# Each image runs its own %test at the end of the build, so a build that
# succeeds is an image that has been shown to work on the CPU path.
#
# No GPU and no CUDA toolkit is needed to build: every CUDA component is a
# prebuilt wheel.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
source ./env.sh

command -v apptainer >/dev/null || {
    echo "apptainer not found on PATH" >&2
    exit 1
}

# Apptainer unpacks the build sandbox into APPTAINER_TMPDIR, which defaults to
# /tmp. These images install torch and its CUDA libraries -- around 8 GB
# unpacked -- and /tmp is a modest tmpfs on many machines, so point it at real
# disk next to the images unless the caller has already chosen somewhere.
mkdir -p "$APPTAINER_TMPDIR"
echo "build scratch: $APPTAINER_TMPDIR ($(df -h --output=avail "$APPTAINER_TMPDIR" | tail -1 | tr -d ' ') free)"

# .sif or sandbox directory?
#
# A .sif is the right thing to distribute: one file, checksummable, what every
# HPC site expects. But apptainer can only *mount* one if it has squashfuse or
# a setuid starter. With neither, it silently falls back to extracting the
# entire image to scratch on every single exec -- minutes of I/O per call for a
# multi-gigabyte image, and a hard failure if scratch is smaller than the
# unpacked contents. On such a host an unpacked sandbox directory is not a
# workaround, it is the only sensible format.
FORMAT="${FORMAT:-auto}"
while [[ ${1:-} == --* ]]; do
    case "$1" in
        --sif) FORMAT=sif; shift ;;
        --sandbox) FORMAT=sandbox; shift ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
done
if [[ "$FORMAT" == auto ]]; then
    if command -v squashfuse >/dev/null || command -v squashfuse_ll >/dev/null \
       || [[ -u /usr/libexec/apptainer/bin/starter-suid ]] \
       || [[ -u /usr/lib/apptainer/bin/starter-suid ]]; then
        FORMAT=sif
    else
        FORMAT=sandbox
        echo "note: no squashfuse and no setuid starter, so apptainer would"
        echo "      re-extract a .sif on every run. Building sandbox directories"
        echo "      instead. Force the other choice with --sif or --sandbox."
    fi
fi
echo "image format: $FORMAT"

# How to get a root-ish build. An unprivileged `apptainer build` normally goes
# through fakeroot, which needs newuidmap from the uidmap package. Where that
# is missing but user namespaces work -- a common state on WSL2 and on machines
# without the setuid helpers -- running the build inside `unshare -r` makes the
# builder uid 0 in a new namespace, which apptainer accepts directly.
APPTAINER_BUILD=(apptainer build)
if ! command -v newuidmap >/dev/null; then
    if unshare -r true 2>/dev/null; then
        echo "note: newuidmap is missing; building inside 'unshare -r'"
        APPTAINER_BUILD=(unshare -r -m apptainer build)
    else
        cat >&2 <<'MSG'
Cannot build: neither newuidmap (the uidmap package, for apptainer's fakeroot
path) nor unprivileged user namespaces are available. Install uidmap, or build
these images as root, or build them elsewhere and drop the .sif files into
containers/.
MSG
        exit 1
    fi
fi

image_path() {
    local name="$1"
    if [[ "$name" == evoguide ]]; then name="evoguide-$EVOGUIDE_COMMIT"; fi
    if [[ "$FORMAT" == sandbox ]]; then echo "$SIF_DIR/$name"; else echo "$SIF_DIR/$name.sif"; fi
}

build_one() {
    local name="$1" def="$SIF_DIR/$1.def"
    local image; image="$(image_path "$name")"
    if [[ -e "$image" ]]; then
        echo "=== $name: $image exists, skipping (delete it to rebuild)"
        return
    fi
    [[ -f "$def" ]] || { echo "no such definition: $def" >&2; exit 1; }

    echo "=== $name: building $image"
    # Built under a temporary name so an interrupted build never leaves
    # something the "exists, skipping" check above would believe.
    local extra=()
    [[ "$FORMAT" == sandbox ]] && extra=(--sandbox)
    if [[ "$name" == evoguide ]]; then
        extra+=(--build-arg "commit=$EVOGUIDE_COMMIT" --build-arg "sha256=$EVOGUIDE_SHA256")
    fi
    [[ ! -e "$image.partial" ]] || { echo "unfinished build: $image.partial" >&2; exit 1; }
    "${APPTAINER_BUILD[@]}" "${extra[@]}" "$image.partial" "$def"
    mv "$image.partial" "$image"
    echo "=== $name: ok"
}

targets=("$@")
if [[ ${#targets[@]} -eq 0 ]]; then
    targets=(evoguide tmol thermompnn)
fi

for t in "${targets[@]}"; do
    build_one "$t"
done

echo
echo "images:"
for t in "${targets[@]}"; do
    image="$(image_path "$t")"
    printf '  %-12s %-6s %s\n' "$t" "$(du -sh "$image" | cut -f1)" "$image"
done
