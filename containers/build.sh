#!/bin/sh
# Build the Pan_TE image on a machine with internet access and convert it to a
# Singularity/Apptainer .sif, which then runs without network access (e.g. on an HPC
# cluster with no outbound connections).
#
# Usage: sh containers/build.sh [version]
#   default version: the VERSION in bin/Pan_TE
#
# Optional: put ClassifyTE_Models.zip in containers/ to skip the Google Drive download.
#
# Produces in containers/singularity/:
#   pan_te_<version>.sif
#   pan_te_<version>.sif.sha256
#   pan_te_<version>.pan_te.lock.txt          exact conda packages, main env
#   pan_te_<version>.ClassifyTE_env.lock.txt  exact conda packages, ClassifyTE env

set -eu

HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/.." && pwd)

VERSION=${1:-$(awk -F"'" '/^VERSION *=/ { print $2; exit }' "$REPO/bin/Pan_TE")}
TAG="pan_te:${VERSION}"
OUT="${HERE}/singularity"
mkdir -p "${OUT}"

if command -v apptainer >/dev/null 2>&1; then SING=apptainer
elif command -v singularity >/dev/null 2>&1; then SING=singularity
else echo "need apptainer or singularity to build the .sif" >&2; exit 1
fi

# Pinned source commits, read from this checkout's submodule records
L4=$(git -C "$REPO" ls-tree HEAD submodule/Look4LTRs | awk '{ print $3 }')
FG=$(git -C "$REPO" ls-tree HEAD submodule/FastGA | awk '{ print $3 }')
PT=$(git -C "$REPO" rev-parse --short HEAD)
[ -n "$L4" ] && [ -n "$FG" ] || { echo "could not read submodule commits from git" >&2; exit 1; }

echo "== docker build ${TAG}"
echo "   Pan_TE ${PT}, Look4LTRs ${L4}, FastGA ${FG}"
docker build \
  -f "${HERE}/Dockerfile" \
  --build-arg LOOK4LTRS_COMMIT="${L4}" \
  --build-arg FASTGA_COMMIT="${FG}" \
  --build-arg PAN_TE_COMMIT="${PT}" \
  -t "${TAG}" \
  "${REPO}"

echo "== lock files"
docker run --rm "${TAG}" cat /opt/Pan_TE/locks/pan_te.lock.txt         > "${OUT}/pan_te_${VERSION}.pan_te.lock.txt"
docker run --rm "${TAG}" cat /opt/Pan_TE/locks/ClassifyTE_env.lock.txt > "${OUT}/pan_te_${VERSION}.ClassifyTE_env.lock.txt"

echo "== docker save -> ${SING} build"
ARCHIVE="${OUT}/pan_te_${VERSION}.docker.tar"
docker save -o "${ARCHIVE}" "${TAG}"
"${SING}" build --force "${OUT}/pan_te_${VERSION}.sif" "docker-archive://${ARCHIVE}"
rm -f "${ARCHIVE}"

echo "== smoke test inside the .sif"
"${SING}" exec "${OUT}/pan_te_${VERSION}.sif" sh /opt/Pan_TE/containers/smoke_test.sh

( cd "${OUT}" && sha256sum "pan_te_${VERSION}.sif" > "pan_te_${VERSION}.sif.sha256" )

echo "== done"
ls -lh "${OUT}"
