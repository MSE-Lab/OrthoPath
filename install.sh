#!/usr/bin/env sh
set -eu

REPO="larryivan/OrthoPath"
INSTALL_DIR="${INSTALL_DIR:-$HOME/.local/bin}"

OS="$(uname -s)"
ARCH="$(uname -m)"

case "$OS" in
  Linux)  OS_PART="unknown-linux-gnu" ;;
  Darwin) OS_PART="apple-darwin" ;;
  *)
    echo "Unsupported OS: $OS. Download a prebuilt archive from https://github.com/$REPO/releases" >&2
    exit 1
    ;;
esac

case "$ARCH" in
  x86_64|amd64)  ARCH_PART="x86_64" ;;
  arm64|aarch64) ARCH_PART="aarch64" ;;
  *)
    echo "Unsupported architecture: $ARCH. Download a prebuilt archive from https://github.com/$REPO/releases" >&2
    exit 1
    ;;
esac

TARGET="${ARCH_PART}-${OS_PART}"

if [ -n "${VERSION:-}" ]; then
  TAG="$VERSION"
else
  TAG="$(curl -fsSL "https://api.github.com/repos/$REPO/releases/latest" \
    | sed -n 's/.*"tag_name":[[:space:]]*"\([^"]*\)".*/\1/p' | head -n 1)"
fi

if [ -z "$TAG" ]; then
  echo "Could not determine latest release tag. Set VERSION=v0.1.0 or download from https://github.com/$REPO/releases" >&2
  exit 1
fi

ARCHIVE="orthopath-${TAG}-${TARGET}.tar.gz"
URL="https://github.com/$REPO/releases/download/${TAG}/${ARCHIVE}"

TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

echo "Downloading ${ARCHIVE}..."
curl -fsSL "$URL" -o "$TMP_DIR/$ARCHIVE"
tar -xzf "$TMP_DIR/$ARCHIVE" -C "$TMP_DIR"

mkdir -p "$INSTALL_DIR"
install -m 755 "$TMP_DIR/orthopath-${TAG}-${TARGET}/orthopath" "$INSTALL_DIR/orthopath"

echo "Installed orthopath (${TAG}) to $INSTALL_DIR/orthopath"
case ":${PATH}:" in
  *":${INSTALL_DIR}:"*) ;;
  *) echo "Add $INSTALL_DIR to your PATH to run 'orthopath' directly." ;;
esac
