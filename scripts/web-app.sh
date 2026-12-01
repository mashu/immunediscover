#!/bin/sh
# The web app on this computer: build the program for the browser, then
# serve the page.
#
#   scripts/web-app.sh          build, then serve http://localhost:8000/
#   scripts/web-app.sh build    build only (writes web/bin/immunediscover.wasm)
#   scripts/web-app.sh test     build, then run the tests of the app (needs node 20 or newer)
#
# PORT=9000 scripts/web-app.sh serves on another port.
set -eu

cd "$(dirname "$0")/.."
target=wasm32-wasip1

if command -v rustup >/dev/null 2>&1 && ! rustup target list --installed | grep -qx "$target"; then
    echo "Adding the Rust target $target (needed once)"
    rustup target add "$target"
fi

cargo build --release --locked --target "$target" --bin immunediscover
mkdir -p web/bin
cp "target/$target/release/immunediscover.wasm" web/bin/immunediscover.wasm

case "${1:-serve}" in
build) ;;
test)
    node --test web/test/*.test.mjs
    ;;
serve)
    port="${PORT:-8000}"
    echo
    echo "The app is at http://localhost:$port/  (Ctrl-C stops it)"
    exec python3 -m http.server "$port" --directory web --bind 127.0.0.1
    ;;
*)
    echo "usage: scripts/web-app.sh [serve|build|test]" >&2
    exit 2
    ;;
esac
