# Installing

Ready-made programs are published for Linux (Intel/AMD and ARM) and for
macOS (Apple silicon and Intel). Nothing needs to be compiled.

## With the installer

Paste this into a terminal:

```
curl -fsSL https://github.com/mashu/immunediscover/releases/latest/download/install.sh | sh
```

The installer downloads the program for your computer, checks it
against the checksums of the release (`SHA256SUMS`), puts it into
`~/.local/bin` and makes sure that folder is on your `PATH`. When it has
finished, open a new terminal and run:

```
immunediscover --help
```

### If you already have a program called immunediscover

The installer does not replace or hide it. If another `immunediscover`
(the Julia tool, for example) is in the folder the program is installed
into, or anywhere on your `PATH`, this program is installed as
**`immunediscover-rs`**, and the installer tells you so. Use that name
wherever this guide writes `immunediscover`:

```
immunediscover-rs discover alleles demux.tsv.gz IGHV.fasta novel.tsv -g V
```

The program itself uses the name it was started with wherever it says
what to type: in the examples of its help, in the hint under an error
and in the command line of its log.

To tell the two apart at any time: this program reports its version as
`immunediscover <version> (Rust), build <fingerprint>`; the build is a
fingerprint of the sources the program was built from.

The installer never replaces a file that is not this program, whatever
the options. It tells the two apart without starting the other program:
this program holds its version, `<version> (Rust)`, the start of what it
prints for `immunediscover --version`.

### Options

Options go after `sh -s --`:

```
curl -fsSL https://github.com/mashu/immunediscover/releases/latest/download/install.sh | sh -s -- --bin-dir /opt/tools
```

| Option | What it does |
|---|---|
| `--bin-dir DIR` | Install into this folder instead of `~/.local/bin` (`/usr/local/bin` when run as root). |
| `--name NAME` | Install the program under a name of your choice. A file of that name that is another program is not replaced. |
| `--force` | Install as `immunediscover` even if another program of that name is on your `PATH` in another folder. Which of the two then runs depends on the order of your `PATH`. A program of that name in the folder itself is not replaced: the installer stops and says so. |
| `--version TAG` | Install a particular release, for example `v0.5.0`, instead of the latest. |
| `--from URL` | Download the files of the release from this address instead of from GitHub: a copy of one release, or a folder of this computer (`--from /data/immunediscover-v0.13.0`). The folder holds the file for your computer and `SHA256SUMS`, as a release does. |
| `--no-modify-path` | Do not add the folder to the `PATH` in your shell profile; the installer prints the line to add instead. |
| `--uninstall` | Remove the installed program. |

## From a downloaded file

Each [release](https://github.com/mashu/immunediscover/releases) has one
file per kind of computer:

| File | For |
|---|---|
| `immunediscover-linux-x86_64.tar.gz` | Linux on Intel or AMD processors (most servers and PCs) |
| `immunediscover-linux-aarch64.tar.gz` | Linux on ARM processors |
| `immunediscover-macos-universal.tar.gz` | macOS 11 or newer, Apple silicon and Intel |

Unpack it and run the installer inside, which installs the program that
came with it:

```
tar -xzf immunediscover-linux-x86_64.tar.gz
cd immunediscover-linux-x86_64
./install.sh
```

The program is a single file. You can also copy `immunediscover` from the
unpacked folder to wherever you keep your tools, without the installer.

The Linux programs do not depend on the libraries of the system, so they
run on old and new distributions alike. `SHA256SUMS` in each release
lists the checksums of the files.

### What the installer checks and changes

- A download is installed only when its checksum is the one `SHA256SUMS`
  lists. When that list cannot be downloaded, has no line for the file,
  or differs, or when none of `sha256sum`, `shasum` and `openssl` is
  there to compute the checksum, nothing is installed. The list lies in
  the same release as the files: it shows that a download is whole, not
  who made the release.
- On macOS a downloaded file is marked as quarantined, and macOS would
  not start it. The installer lifts that mark from the program it
  installs.
- The folder is added to your `PATH` only in a file your shell reads such
  a line from: `~/.bashrc` (`~/.bash_profile` on macOS) for bash,
  `~/.zshrc` for zsh, `~/.profile` for sh, dash and ksh. For other
  shells, such as fish and csh, and with `--no-modify-path`, it prints
  the line to add, in the words of your shell
  (`fish_add_path ~/.local/bin` for fish).

## What else is needed

Nothing, for the whole analysis from the files of the sequencer to the
new alleles. Reads and alleles are compared by the
[aligner that is part of immunediscover](nearest.md).

Two options use other programs, which the installer does not install.

| For | You need | One way to get it (Linux and macOS) |
|---|---|---|
| `search genome` with a genome named `grch38`, `t2t` or `grch37`, or an address | `curl`, to fetch the genome, or stretches of it, from the internet. The installer says at the end whether it found it. | part of macOS and of nearly every Linux |
| `discover alleles --assign-with blast`: the legacy way of assigning reads, only to repeat an analysis that was made with BLAST | BLAST+ 2.15 to 2.17: `blastn` and `makeblastdb` on the `PATH` | `conda install -c conda-forge -c bioconda blast=2.16` |

BLAST+ must be one of the versions named: `--assign-with blast` refuses to run
with an older or newer one, because its results depend on the version.
A BLAST+ from another source (Homebrew, the NCBI download, a Linux
package) works as long as its version is in that range.

## Completing commands with the Tab key

The shell can complete the commands and options of immunediscover:
`immunediscover se` and Tab gives `search`, `immunediscover search` and
Tab twice lists `exact nearest heptamer genome`, and after `--` the
options of the command are listed. To switch this on, add one line to
the file your shell reads when it starts, then open a new terminal.

| Shell | File | Line |
|---|---|---|
| bash | `~/.bashrc` | `eval "$(immunediscover completions bash)"` |
| zsh (the default on macOS) | `~/.zshrc` | `eval "$(immunediscover completions zsh)"` |

If the program is installed as `immunediscover-rs`, write that name in
the line. The completion always matches the installed version, because
the program writes it from its own commands.

## Updating and removing

Run the installer again to update to the latest release. To remove the
program:

```
curl -fsSL https://github.com/mashu/immunediscover/releases/latest/download/install.sh | sh -s -- --uninstall
```

## Building from source

With a Rust toolchain, 1.85 or newer (the CI builds and tests the program with exactly 1.85.0):

```
cargo build --release
```

The program is then `target/release/immunediscover`.

A program built in this way has no page for
[`immunediscover serve`](web-app.md#the-web-app-on-your-own-computer);
the released programs have it. To build it in, the program for the
browser is built first, which needs the Rust target `wasm32-wasip1`:

```
scripts/web-app.sh build
cargo build --release --features serve
```
