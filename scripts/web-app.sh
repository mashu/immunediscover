#!/bin/sh
# The web app on this computer: build the program for the browser, then
# serve the page.
#
#   scripts/web-app.sh              build, then serve http://localhost:8000/
#   scripts/web-app.sh build        build only (writes web/bin/*.wasm)
#   scripts/web-app.sh test         build, then run the tests of the app (needs node 20 or newer)
#   scripts/web-app.sh copy FOLDER  build, then copy the files of the page to FOLDER
#                                   (the documentation site gets them as site/app)
#
# PORT=9000 scripts/web-app.sh serves on another port.
set -eu

# A folder to copy to is meant from where the script was called.
case "${2:-}" in
"" | /*) destination="${2:-}" ;;
*) destination="$PWD/$2" ;;
esac

cd "$(dirname "$0")/.."

# Whether the toolchain in use can build for a target; rustup adds a
# missing one.
have_target() {
    if [ -d "$(rustc --print sysroot)/lib/rustlib/$1" ]; then
        return 0
    fi
    if command -v rustup >/dev/null 2>&1; then
        echo "Adding the Rust target $1 (needed once)"
        rustup target add "$1" && return 0
    fi
    return 1
}

# The build every browser can run: one thread.
target=wasm32-wasip1
if ! have_target "$target"; then
    echo "The Rust target $target is not installed. With rustup: rustup target add $target" >&2
    exit 1
fi
cargo build --release --locked --target "$target" --bin immunediscover
mkdir -p web/bin
cp "target/$target/release/immunediscover.wasm" web/bin/immunediscover.wasm

# The build that uses all cores, for browsers that let the page share
# memory between workers. Its memory has one size (.cargo/config.toml).
threads=wasm32-wasip1-threads
if have_target "$threads"; then
    cargo build --release --locked --target "$threads" --bin immunediscover
    cp "target/$threads/release/immunediscover.wasm" web/bin/immunediscover-threads.wasm
else
    echo "Without the Rust target $threads the page will work on one thread only." >&2
    rm -f web/bin/immunediscover-threads.wasm
fi

case "${1:-serve}" in
build) ;;
test)
    node --test web/test/*.test.mjs
    ;;
copy)
    if [ -z "$destination" ]; then
        echo "usage: scripts/web-app.sh copy FOLDER" >&2
        exit 2
    fi
    # What a browser asks for; the tests stay behind.
    mkdir -p "$destination"
    cp web/index.html web/sw.js "$destination/"
    for part in css js fonts example db bin; do
        rm -rf "${destination:?}/$part"
        cp -R "web/$part" "$destination/$part"
    done
    echo "The page is in $destination"
    ;;
serve)
    port="${PORT:-8000}"
    echo
    echo "The app is at http://localhost:$port/  (Ctrl-C stops it)"
    exec python3 -m http.server "$port" --directory web --bind 127.0.0.1
    ;;
*)
    echo "usage: scripts/web-app.sh [serve|build|test|copy FOLDER]" >&2
    exit 2
    ;;
esac
