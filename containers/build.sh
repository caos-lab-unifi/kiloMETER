#!/usr/bin/env bash
# Build the kiloMETER image with Docker and convert it to a Singularity SIF.
# Usage: containers/build.sh            (writes containers/kiloMETER_<ver>.sif)
set -euo pipefail

VERSION="0.1.0"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
tag="kilometer:${VERSION}"
sif="${here}/kiloMETER_${VERSION}.sif"

tmp="$(mktemp -d "${SINGULARITY_TMPDIR:-${TMPDIR:-/tmp}}/kilometer.XXXXXX")"
trap 'rm -rf "${tmp}"' EXIT

docker build -t "${tag}" "${here}/kiloMETER"
# docker-daemon:// fails with recent Docker image stores: go through an archive
docker save "${tag}" -o "${tmp}/image.tar"
singularity build --disable-cache --force "${sif}" "docker-archive://${tmp}/image.tar"
echo "Image ready: ${sif}"
