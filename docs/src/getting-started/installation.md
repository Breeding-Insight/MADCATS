# Installation

MADCATS is a pure-Python tool with no required third-party dependencies. You can install it from
PyPI (recommended), download a standalone binary, or run it directly from a repository clone. Only
the two optional, experimental commands require an extra dependency: the genome paralog filter
(`filter-paralogs`, [below](#optional-genome-aligner)) and the genotype caller (`call`,
[below](#optional-numpy-for-genotype-calling)).

## From PyPI (Recommended)

Requires Python 3.9 or newer.

```bash
pip install madcats
```

This puts a `madcats` command on your `PATH`:

```bash
madcats --version
madcats --help
```

To keep MADCATS isolated from other Python packages, install it with
[pipx](https://pipx.pypa.io/) instead:

```bash
pipx install madcats
```

Upgrade later with `pip install --upgrade madcats` (or `pipx upgrade madcats`).

### Optional: Genome Aligner

[`madcats filter-paralogs`](../commands/filter-paralogs.md) (experimental) aligns haplotypes to a
reference genome using `mappy`, minimap2's Python binding. Install it with the `genome` extra:

```bash
pip install 'madcats[genome]'
```

If no pre-built wheel is available for your platform, `mappy` compiles minimap2 from source, which
requires a C compiler and zlib headers. All other commands run without `mappy`, and only
`filter-paralogs` imports it. The standalone binaries do not include `mappy`.

On macOS, both the system Python and the python.org installers ship as universal binaries targeting
Apple Silicon and Intel simultaneously, which `mappy` cannot compile for in one pass. If
installation fails during compilation, build `mappy` specifically for your machine's architecture:

```bash
ARCHFLAGS="-arch $(uname -m)" pip install 'madcats[genome]'
```

Single-architecture Python distributions, such as conda, do not require this workaround.

### Optional: NumPy for Genotype Calling

[`madcats call`](../commands/call.md) (experimental) requires NumPy for genotype likelihood
calculations and model fitting. Install the optional dependency with:

```bash
pip install 'madcats[call]'
```

NumPy is included in the standalone binaries.

## Pre-built Binaries

Standalone executables bundle their own Python interpreter, so they run on machines without Python.
Download the latest release for your platform from
[GitHub Releases](https://github.com/Breeding-Insight/MADCATS/releases):

| Platform | Download |
|----------|----------|
| Linux (x86_64) | `madcats-linux-x86_64.tar.gz` |
| macOS (Intel) | `madcats-macos-x86_64.tar.gz` |
| macOS (Apple Silicon) | `madcats-macos-aarch64.tar.gz` |

### Linux

```bash
# Download the latest release
curl -LO https://github.com/Breeding-Insight/MADCATS/releases/latest/download/madcats-linux-x86_64.tar.gz

# Extract the archive
tar -xzf madcats-linux-x86_64.tar.gz

# Verify the installation
./madcats --help

# (Optional) Move to a directory in your PATH
mkdir -p ~/bin
mv madcats ~/bin/

# Add to PATH if not already present (add to ~/.bashrc or ~/.zshrc)
export PATH="$HOME/bin:$PATH"
```

### macOS

```bash
# For Apple Silicon (M1/M2/M3/M4)
curl -LO https://github.com/Breeding-Insight/MADCATS/releases/latest/download/madcats-macos-aarch64.tar.gz
tar -xzf madcats-macos-aarch64.tar.gz

# For Intel Macs
curl -LO https://github.com/Breeding-Insight/MADCATS/releases/latest/download/madcats-macos-x86_64.tar.gz
tar -xzf madcats-macos-x86_64.tar.gz

# Verify the installation
./madcats --help
```

> **For macOS users.** The binaries are not notarized. If macOS reports that the developer
> cannot be verified, remove the quarantine flag:
>
> ```bash
> xattr -d com.apple.quarantine madcats
> ```

The binary takes a couple of seconds to start (it unpacks its bundled interpreter on each run),
but processing speed is the same as the pip-installed command.

### Windows

There is no Windows binary yet. Install with `pip install madcats` under Python 3.9+.

## From Source

```bash
git clone https://github.com/Breeding-Insight/MADCATS.git
cd MADCATS

# Install the madcats command from the checkout
pip install .

# ...or run the script directly, with no installation at all
python3 madcats.py --help
```

Every example in this documentation uses `madcats <command>`. When running from a checkout without
installing, substitute `python3 madcats.py <command>`.

## Verifying the Installation

```bash
madcats --version
```

```
madcats 0.15.0
```

To run the test suite from a source checkout:

```bash
python3 -m unittest discover -s tests -v
```

## Next Steps

- [Quick Start](quickstart.md) to generate your first MADC
- [Try the Example](example.md) to run a small simulated project in seconds
- [Choosing a Workflow](workflows.md) to find which commands your data needs
