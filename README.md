# BIOINF Mapper

A small DNA sequence mapping project built with CMake and C++17. The repository is split into a few small libraries (`bioparser`, `utils`, `alignment`, `minimizers`) and one executable, `mapper`.

This project is based on the repository [lbcb-edu/BSc-project-20-21](https://github.com/lbcb-edu/BSc-project-20-21). The implementation here follows the general instructions for finishing the project from that original source.

## Requirements

### Linux

- `cmake` 3.14 or newer
- A C++17 compiler such as `g++` or `clang++`
- `make` or `ninja`
- `zlib` development headers, for example `zlib1g-dev`

### Windows

- A C++17-capable toolchain
- A CMake generator that matches your toolchain, such as Ninja or MinGW Makefiles
- `zlib` available for that toolchain

## Build from scratch

### Linux

```bash
# Position in root of the repository

cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel --config Release
```

### Windows

```powershell
# Position in root of the repository

cmake -S . -B build
cmake --build build --config Release
```

## Running the program

After a successful build, the executable will be in the `build` tree.

The command-line syntax is:

```bash
mapper [options] <reference.fasta> <fragments.fasta|fastq>
```

The two positional arguments are required and must come last:

- `reference.fasta` is the reference genome in FASTA format
- `fragments.fasta|fastq` is the query file in FASTA or FASTQ format

Available options:

- `-h`, `--help` prints the help text and exits
- `--version` prints the program version and exits
- `-a <type>` selects the alignment mode: `global`, `local`, or `semi_global` (default: `global`)
- `-m <score>` sets the match score (default: `1`)
- `-n <score>` sets the mismatch score (default: `-1`)
- `-g <score>` sets the gap score (default: `-1`)
- `-k <len>` sets the minimizer k-mer length (default: `15`, max: `16`)
- `-w <len>` sets the minimizer window length (default: `5`)
- `-f <frac>` sets the minimizer frequency cutoff (default: `0.001`)
- `-c` adds a `cg:Z:<CIGAR>` tag to the PAF output

Output is written to stdout as PAF lines. A timestamped copy is also saved under `output/<timestamp>_<fragments_stem>.paf` (timestamp format: `YYYYMMDDThhmmss`).

## Smoke Tests

The repository also includes small sample files in `test/data/` for quick smoke tests.

### Linux

```bash
./build/mapper/mapper test/data/test_ref.fasta test/data/test_frag.fasta
```

For a larger test sampled from real data:

```bash
./build/mapper/mapper test/data/sample_ref.fasta test/data/sample_frag.fasta
```

### Windows

```powershell
build\mapper\Release\mapper.exe test\data\test_ref.fasta test\data\test_frag.fasta
```

For a larger test sampled from real data:

```powershell
build\mapper\Release\mapper.exe test\data\sample_ref.fasta test\data\sample_frag.fasta
```

## Data

The reference genome and fragment files used in our seminar for evaluation are not included here because they are too large. Download them from the [Google Drive data folder](https://drive.google.com/drive/folders/1NU98TqP0HuWE8n7SYccaXX_FQnGnUos-?dmr=1&ec=wgc-drive-hero-goto) and place the files in a top-level `data/` directory.

### Example run with actual data

```bash
./build/mapper/mapper -a semi_global -k 15 -w 5 data/reference/GCF_000005845.2_ASM584v2_genomic.fna data/MAP006-1_2D_pass.fasta
```

Performance note: Running the program with reference and
- `MAP006-1_2D_pass.fasta` takes about 30 minutes,
- `MAP006-1_2D_pass.fastq` takes about 20 minutes


## Output

When you run `mapper` the primary output is PAF alignments printed to stdout (one line per mapped fragment). A copy of the PAF output is also written to `output/<timestamp>_<fragments_stem>.paf`, and a summary file is written to `output/<timestamp>_<fragments_stem>-results.txt`. The folder is created automatically if it does not exist.

PAF columns follow the standard format; in this project columns 10-11 report matching bases and block length, and column 12 contains the DP alignment score. If you pass `-c` the program adds a `cg:Z:<CIGAR>` optional field with the alignment CIGAR.

## Notes

- On Linux, if you see linker errors about `-lpsapi`, clean the build directory and configure again. That library is only used on Windows.
- If CMake cannot find `zlib`, install the development package on your system or let CMake fetch it during configuration.