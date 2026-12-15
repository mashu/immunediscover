#!/bin/sh
# Installer of immunediscover for Linux and macOS.
#
#   From a downloaded release:   ./install.sh
#   Straight from the web:       curl -fsSL https://github.com/mashu/immunediscover/releases/latest/download/install.sh | sh
#
# Puts the program into a folder on your PATH. If another program called
# "immunediscover" is already installed (the Julia tool, for example), this
# one is installed as "immunediscover-rs" and the other is left alone. A
# file that is not this program is never replaced.

set -eu

REPO="mashu/immunediscover"
PROGRAM="immunediscover"
FALLBACK_NAME="immunediscover-rs"

name=""
bin_dir=""
version="latest"
from=""
force=0
modify_path=1
uninstall=0

usage() {
    cat <<USAGE
Usage: install.sh [options]

  --bin-dir DIR      Folder to install into (default: ~/.local/bin,
                     or /usr/local/bin when run as root)
  --name NAME        Install the program under this name
  --force            Install as "$PROGRAM" even if another program of that
                     name is already on the PATH
  --version TAG      Release to download, for example v0.5.0 (default: latest)
  --from URL         Download the release files from this address instead
                     of GitHub: a copy of one release, or a folder
  --no-modify-path   Do not add the folder to the PATH in your shell profile
  --uninstall        Remove the installed program
  -h, --help         Show this help
USAGE
}

say() { printf '%s\n' "$*"; }
fail() { printf 'install.sh: %s\n' "$*" >&2; exit 1; }
have() { command -v "$1" >/dev/null 2>&1; }

while [ $# -gt 0 ]; do
    case "$1" in
        --bin-dir) [ $# -ge 2 ] || fail "--bin-dir needs a folder"; bin_dir="$2"; shift 2 ;;
        --name) [ $# -ge 2 ] || fail "--name needs a name"; name="$2"; shift 2 ;;
        --version) [ $# -ge 2 ] || fail "--version needs a tag"; version="$2"; shift 2 ;;
        --from) [ $# -ge 2 ] || fail "--from needs an address or a folder"; from="$2"; shift 2 ;;
        --force) force=1; shift ;;
        --no-modify-path) modify_path=0; shift ;;
        --uninstall) uninstall=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *) usage >&2; fail "unknown option: $1" ;;
    esac
done

if [ -z "$bin_dir" ]; then
    if [ "$(id -u)" = "0" ]; then
        bin_dir="/usr/local/bin"
    else
        [ -n "${HOME:-}" ] || fail "HOME is not set; give --bin-dir"
        bin_dir="$HOME/.local/bin"
    fi
fi

# Is the file at this path this program? It holds the version it prints,
# "<version> (Rust)". The file is read, not run: another program of the
# name is never started.
is_ours() {
    [ -f "$1" ] && grep -a -q -E '[0-9]+\.[0-9]+\.[0-9]+ \(Rust\)' "$1" 2>/dev/null
}

# A file may be replaced only when it is not there or is this program.
may_replace() {
    [ ! -e "$1" ] || is_ours "$1"
}

if [ "$uninstall" = "1" ]; then
    removed=0
    for candidate in "${name:-$PROGRAM}" "$FALLBACK_NAME"; do
        path="$bin_dir/$candidate"
        if [ -f "$path" ] && is_ours "$path"; then
            rm -f "$path"
            say "Removed $path"
            removed=1
        fi
    done
    [ "$removed" = "1" ] || say "Nothing to remove in $bin_dir"
    exit 0
fi

# Which release file fits this computer?
platform() {
    os="$(uname -s)"
    machine="$(uname -m)"
    case "$os" in
        Linux)
            case "$machine" in
                x86_64|amd64) say "linux-x86_64" ;;
                aarch64|arm64) say "linux-aarch64" ;;
                *) fail "no release for Linux on $machine; build from source with cargo" ;;
            esac ;;
        Darwin) say "macos-universal" ;;
        *) fail "no release for $os; build from source with cargo" ;;
    esac
}

download() {
    # download URL FILE
    if have curl; then
        curl -fsSL "$1" -o "$2"
    elif have wget; then
        wget -q "$1" -O "$2"
    else
        fail "curl or wget is needed to download the release"
    fi
}

sha256_of() {
    if have sha256sum; then
        sha256sum "$1" | cut -d' ' -f1
    elif have shasum; then
        shasum -a 256 "$1" | cut -d' ' -f1
    elif have openssl; then
        openssl dgst -sha256 "$1" | awk '{print $NF}'
    fi
}

work=""
cleanup() { [ -z "$work" ] || rm -rf "$work"; }
trap cleanup EXIT

# The program to install: the one next to this script (a downloaded and
# unpacked release), or else the release for this computer from the web.
source_binary=""
case "$0" in
    */install.sh|install.sh)
        script_dir="$(cd "$(dirname "$0")" && pwd)"
        if [ -f "$script_dir/$PROGRAM" ]; then
            source_binary="$script_dir/$PROGRAM"
        fi ;;
esac

if [ -z "$source_binary" ]; then
    asset="$PROGRAM-$(platform).tar.gz"
    if [ -n "$from" ]; then
        [ "$version" = "latest" ] || fail "--from names the files of one release; leave out --version"
        case "$from" in
            /*) base="file://$from" ;;
            *) base="$from" ;;
        esac
        base="${base%/}"
        version="from $base"
    elif [ "$version" = "latest" ]; then
        base="https://github.com/$REPO/releases/latest/download"
    else
        base="https://github.com/$REPO/releases/download/$version"
    fi
    work="$(mktemp -d)"
    say "Downloading $asset ($version)"
    download "$base/$asset" "$work/$asset" || fail "could not download $base/$asset"
    # The checksums of the release show that the download is whole. Without
    # them the download is not installed.
    download "$base/SHA256SUMS" "$work/SHA256SUMS" \
        || fail "could not download $base/SHA256SUMS, the checksums that show the download is whole"
    expected="$(awk -v file="$asset" '$2 == file || $2 == "*" file { print $1 }' "$work/SHA256SUMS")"
    [ -n "$expected" ] || fail "SHA256SUMS of the release has no checksum for $asset"
    actual="$(sha256_of "$work/$asset")"
    [ -n "$actual" ] || fail "sha256sum, shasum or openssl is needed to check the download; install one of them"
    [ "$expected" = "$actual" ] || fail "the download is damaged: its checksum is not the one of the release. Try again"
    tar -xzf "$work/$asset" -C "$work"
    source_binary="$(find "$work" -type f -name "$PROGRAM" | head -n 1)"
    [ -n "$source_binary" ] || fail "the release file does not contain $PROGRAM"
fi

[ -x "$source_binary" ] || chmod +x "$source_binary"
# A file downloaded with a browser on macOS is quarantined, and macOS
# would refuse to start it: the mark is lifted.
if [ "$(uname -s)" = "Darwin" ] && have xattr; then
    xattr -d com.apple.quarantine "$source_binary" 2>/dev/null || true
fi
"$source_binary" --version >/dev/null 2>&1 || fail "the program does not run on this computer"

# Under which name? Another "immunediscover", in the folder the program is
# installed into or elsewhere on the PATH, is not replaced and not shadowed.
if [ -n "$name" ]; then
    may_replace "$bin_dir/$name" \
        || fail "$bin_dir/$name is another program, and it is not replaced. Choose another name with --name, or another folder with --bin-dir"
else
    name="$PROGRAM"
    other=""
    if ! may_replace "$bin_dir/$PROGRAM"; then
        other="$bin_dir/$PROGRAM"
    else
        existing="$(command -v "$PROGRAM" 2>/dev/null || true)"
        if [ -n "$existing" ] && [ "$existing" != "$bin_dir/$PROGRAM" ] && ! is_ours "$existing"; then
            other="$existing"
        fi
    fi
    if [ -n "$other" ] && [ "$force" = "1" ]; then
        [ "$other" != "$bin_dir/$PROGRAM" ] \
            || fail "$other is another program called $PROGRAM, and it is not replaced, also not with --force. Remove it yourself, or install into another folder with --bin-dir"
        say "Note: another $PROGRAM is installed at $other."
        say "      Which of the two runs depends on the order of your PATH."
    elif [ -n "$other" ]; then
        name="$FALLBACK_NAME"
        say "Another program called $PROGRAM is already installed:"
        say "    $other"
        say "It is left as it is. This one is installed as $name."
        say "(Use --name to choose another name, or --force to install it as $PROGRAM where the other lies in another folder.)"
        may_replace "$bin_dir/$name" \
            || fail "$bin_dir/$name is another program as well, and it is not replaced. Choose a name with --name"
    fi
fi

mkdir -p "$bin_dir" 2>/dev/null || fail "cannot create $bin_dir; give --bin-dir or run with sudo"
[ -w "$bin_dir" ] || fail "cannot write to $bin_dir; give --bin-dir or run with sudo"
# Copy next to the destination and move into place, so that a running
# program is never half overwritten.
cp "$source_binary" "$bin_dir/.$name.new"
chmod 755 "$bin_dir/.$name.new"
mv -f "$bin_dir/.$name.new" "$bin_dir/$name"

installed="$("$bin_dir/$name" --version)"
say "Installed $installed as $bin_dir/$name"

# Is the folder on the PATH?
case ":$PATH:" in
    *":$bin_dir:"*) on_path=1 ;;
    *) on_path=0 ;;
esac
if [ "$on_path" = "0" ]; then
    line="export PATH=\"$bin_dir:\$PATH\""
    shell_name="$(basename "${SHELL:-sh}")"
    profile=""
    # Only the shells that read such a line from the file named here: fish
    # and csh set the PATH in another way, and get the line to add.
    if [ "$modify_path" = "1" ] && [ -n "${HOME:-}" ]; then
        case "$shell_name" in
            zsh) profile="$HOME/.zshrc" ;;
            bash)
                if [ "$(uname -s)" = "Darwin" ]; then
                    profile="$HOME/.bash_profile"
                else
                    profile="$HOME/.bashrc"
                fi ;;
            sh|dash|ksh|mksh|ash|yash) profile="$HOME/.profile" ;;
        esac
    fi
    if [ -n "$profile" ]; then
        if ! grep -qsF "$line" "$profile"; then
            printf '\n# Added by the immunediscover installer\n%s\n' "$line" >> "$profile"
        fi
        say "$bin_dir was added to your PATH in $profile."
        say "Open a new terminal, then run: $name --help"
    else
        say "$bin_dir is not on your PATH. Add it in the file your shell reads at start:"
        case "$shell_name" in
            fish) say "    fish_add_path $bin_dir" ;;
            csh|tcsh) say "    set path = ($bin_dir \$path)" ;;
            *) say "    $line" ;;
        esac
    fi
else
    say "Run: $name --help"
fi

# One command can use another program. Say now whether it is there, on
# Linux and macOS alike, instead of leaving it to the first failed run.
say ""
say "Other programs:"
if have curl; then
    say "  curl found: 'search genome' can read a genome from the internet (grch37, grch38, t2t)."
else
    say "  curl not found. 'search genome' then needs the genome as a file."
fi
say "  All other commands need nothing else."

say ""
say "To complete commands with the Tab key, add one line to the file your shell reads at start:"
say "  bash (~/.bashrc):  eval \"\$($name completions bash)\""
say "  zsh  (~/.zshrc):   eval \"\$($name completions zsh)\""
