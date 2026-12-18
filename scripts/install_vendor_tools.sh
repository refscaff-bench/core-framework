#!/usr/bin/env bash
set -euo pipefail

# SHA256-verified installer for external non-Conda vendor tools:
#   - Multi-CSAR (ablab-nthu/Multi-CSAR pinned commit + multicsar_portable.patch)
#   - BGC-QUAST v1.1.0 (gurevichlab/bgc-quast bgc-quast-1.1.0 release tarball)
# Strips upstream example/test FASTA archives so no raw sequence blobs enter builds.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

PREFIX="${REFSCFF_TOOLS_DIR:-$REPO_ROOT/tools}"
PATCHES_DIR="$REPO_ROOT/tools/patches"
FORCE=0

MULTICSAR_COMMIT="8fd582c040c473effa7c0a14f1aa15cd01f42496"
MULTICSAR_URL="https://github.com/ablab-nthu/Multi-CSAR/archive/${MULTICSAR_COMMIT}.tar.gz"
MULTICSAR_SHA256="187e6cef58e843f3a94dcace0df5fe113213925a07948273e5554058b62d5d72"

BGC_QUAST_VERSION="1.1.0"
BGC_QUAST_TAG="bgc-quast-1.1.0"
BGC_QUAST_URL="https://github.com/gurevichlab/bgc-quast/releases/download/${BGC_QUAST_TAG}/bgc-quast-${BGC_QUAST_VERSION}.tar.gz"
BGC_QUAST_SHA256="cbfc0563aa445a0023eb326837a83b12daf2fd1839f086eea271225be1244dca"

usage() {
    cat <<EOF
Usage: $(basename "$0") [OPTIONS]

Options:
  --prefix DIR       Target installation directory (default: \$REFSCFF_TOOLS_DIR or <repo>/tools)
  --patches-dir DIR  Directory containing vendor patches (default: <repo>/tools/patches)
  --force            Reinstall even if target directories already exist
  -h, --help         Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --prefix)
            PREFIX="$2"
            shift 2
            ;;
        --patches-dir)
            PATCHES_DIR="$2"
            shift 2
            ;;
        --force)
            FORCE=1
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "ERROR: Unknown option: $1" >&2
            usage >&2
            exit 2
            ;;
    esac
done

PATCH_FILE="$PATCHES_DIR/multicsar_portable.patch"
if [[ ! -f "$PATCH_FILE" ]]; then
    echo "ERROR: Required patch file not found: $PATCH_FILE" >&2
    exit 1
fi

for cmd in curl sha256sum tar patch python3; do
    if ! command -v "$cmd" >/dev/null 2>&1; then
        echo "ERROR: Required build command missing from PATH: $cmd" >&2
        exit 1
    fi
done

mkdir -p "$PREFIX"
PREFIX="$(cd "$PREFIX" && pwd)"

WORK_TMP="$(mktemp -d "${TMPDIR:-/tmp}/refscaff_vendor.XXXXXX")"
trap 'rm -rf "$WORK_TMP"' EXIT

download_and_verify() {
    local url="$1"
    local expected_sha="$2"
    local dest="$3"
    echo "[vendor] Downloading $url"
    curl -fsSL "$url" -o "$dest"
    echo "${expected_sha}  ${dest}" | sha256sum -c -
}

# 1. Multi-CSAR
MULTICSAR_DEST="$PREFIX/Multi-CSAR"
if [[ "$FORCE" -eq 1 ]]; then
    rm -rf "$MULTICSAR_DEST"
fi
if [[ ! -d "$MULTICSAR_DEST" ]]; then
    MC_TGZ="$WORK_TMP/multicsar.tar.gz"
    download_and_verify "$MULTICSAR_URL" "$MULTICSAR_SHA256" "$MC_TGZ"
    mkdir -p "$WORK_TMP/mc_extract"
    tar -xzf "$MC_TGZ" -C "$WORK_TMP/mc_extract"
    MC_EXTRACTED="$WORK_TMP/mc_extract/Multi-CSAR-${MULTICSAR_COMMIT}"
    if [[ ! -d "$MC_EXTRACTED" ]]; then
        echo "ERROR: Expected directory $MC_EXTRACTED not found after extraction" >&2
        exit 1
    fi
    rm -rf "$MC_EXTRACTED/example" "$MC_EXTRACTED/setup.php"
    patch -d "$MC_EXTRACTED" -p1 --forward --batch --fuzz=0 < "$PATCH_FILE"
    chmod 0755 "$MC_EXTRACTED/multi-csar.php"
    for aux in "$MC_EXTRACTED/aux_bin/"*; do
        [[ -f "$aux" ]] && chmod 0755 "$aux"
    done
    mv "$MC_EXTRACTED" "$MULTICSAR_DEST"
    echo "[vendor] Installed Multi-CSAR -> $MULTICSAR_DEST"
else
    echo "[vendor] Multi-CSAR already present at $MULTICSAR_DEST (use --force to reinstall)"
fi

# 2. BGC-QUAST v1.1.0
BGC_DEST="$PREFIX/bgc-quast"
if [[ "$FORCE" -eq 1 ]]; then
    rm -rf "$BGC_DEST"
fi
if [[ ! -d "$BGC_DEST" ]]; then
    BQ_TGZ="$WORK_TMP/bgc-quast-${BGC_QUAST_VERSION}.tar.gz"
    download_and_verify "$BGC_QUAST_URL" "$BGC_QUAST_SHA256" "$BQ_TGZ"
    mkdir -p "$WORK_TMP/bq_extract"
    tar -xzf "$BQ_TGZ" -C "$WORK_TMP/bq_extract"
    BQ_EXTRACTED="$WORK_TMP/bq_extract/bgc-quast-${BGC_QUAST_VERSION}"
    if [[ ! -d "$BQ_EXTRACTED" ]]; then
        echo "ERROR: Expected directory $BQ_EXTRACTED not found after extraction" >&2
        exit 1
    fi
    rm -rf "$BQ_EXTRACTED/test_data" "$BQ_EXTRACTED/example_outputs" "$BQ_EXTRACTED/docs/img"
    ACTUAL_VER="$(tr -d '[:space:]' < "$BQ_EXTRACTED/VERSION.txt")"
    if [[ "$ACTUAL_VER" != "$BGC_QUAST_VERSION" ]]; then
        echo "ERROR: BGC-QUAST version mismatch: expected $BGC_QUAST_VERSION, got $ACTUAL_VER" >&2
        exit 1
    fi
    chmod 0755 "$BQ_EXTRACTED/bgc-quast.py"
    mv "$BQ_EXTRACTED" "$BGC_DEST"
    echo "[vendor] Installed BGC-QUAST v${BGC_QUAST_VERSION} -> $BGC_DEST"
else
    echo "[vendor] BGC-QUAST already present at $BGC_DEST (use --force to reinstall)"
fi

# 3. Record vendor provenance manifest
python3 - "$PREFIX/vendor_manifest.json" "$MULTICSAR_COMMIT" "$MULTICSAR_URL" "$MULTICSAR_SHA256" "$BGC_QUAST_VERSION" "$BGC_QUAST_URL" "$BGC_QUAST_SHA256" <<'PY'
import datetime, json, sys
out_path, mc_commit, mc_url, mc_sha, bq_ver, bq_url, bq_sha = sys.argv[1:]
manifest = {
    "installed_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "tools": {
        "Multi-CSAR": {
            "commit": mc_commit,
            "url": mc_url,
            "tarball_sha256": mc_sha,
            "patched_with": "multicsar_portable.patch",
        },
        "bgc-quast": {
            "version": bq_ver,
            "url": bq_url,
            "tarball_sha256": bq_sha,
        },
    },
}
with open(out_path, "w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)
    fh.write("\n")
PY
echo "[vendor] Wrote $PREFIX/vendor_manifest.json"
