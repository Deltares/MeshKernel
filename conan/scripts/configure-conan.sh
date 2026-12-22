#!/usr/bin/env bash
set -euo pipefail

REMOTE_NAME="meshkernel-conan-dev"
REMOTE_URL="https://internal-artifacts.deltares.nl/repository/meshkernel-conan-dev/"

if ! conan remote list --format=json | grep -q "\"name\": \"$REMOTE_NAME\""; then
    conan remote add "$REMOTE_NAME" "$REMOTE_URL"
fi

conan remote auth --strict "$REMOTE_NAME"

conan remote list