# denovogear-bb

A 2013 research fork of [DeNovoGear](https://github.com/ultimatesource/denovogear)
(version 0.5.2) that adds a **beta-binomial (BB) model for tumor/normal paired samples**.

DeNovoGear calls de novo mutations from next-generation sequencing data. It scores
genotype likelihoods from a samtools BCF file against a mutation-aware prior, for
parent–child trios (autosomes and the X chromosome) and for tumor/normal pairs
(somatic mutations). This fork keeps those modes unchanged. It adds a `bb_paired`
mode that models the reference/alternate read counts at each site with
beta-binomial distributions instead of the binomial read model implied by the
BCF genotype likelihoods. The beta-binomial accounts for over-dispersion (for
example tumor heterogeneity or allelic bias).

In exome data, capture and amplification biases add variance to allele read counts
(over-dispersion), which a binomial model underestimates. The beta-binomial model
was meant to improve sensitivity and specificity for paired-sample calls.

> **Looking for the usable version?** This work was cleaned up and released as
> [**DNG_BetaBinomial_Paired**](https://github.com/gatoravi/DNG_BetaBinomial_Paired),
> which has install instructions, usage and an output description. This
> repository is kept as a record of the 2012–2013 development history, made buildable
> and covered by regression tests.

## Modes

| Command | What it does | Source |
|---|---|---|
| `dnm auto` | De novo SNV/indel calling in trios on autosomes, plus tumor/normal pairs | upstream |
| `dnm XS` / `dnm XD` | De novo calling on chrX for a male (XS) / female (XD) child | upstream |
| `phaser` | Uses read pairs to find the parent of origin of a de novo mutation | upstream |
| `bb_paired` | Beta-binomial tumor/normal caller | **this fork** (`BBPaired.cc`, `AlphaBeta.cc`, `DNGCaller.cc`, `rinside.BBFit.cc`) |

### How `bb_paired` works

1. Runs `samtools mpileup -f ref.fa` on the normal and tumor BAMs, writing
   `normal_mp_op.txt` and `tumor_mp_op.txt` with per-site base counts:
   `chr pos depth ref pileup A C G T`. This needs `bam_mpileup()` from a locally
   modified samtools 0.1.18, which is **not in this repo** (see Build).
2. `AlphaBeta` sorts sites by alt-allele fraction into RR (≤ 0.14), RA and AA
   (≥ 0.86). For each class it fits a beta-binomial (α, β) by calling
   `bbFit(k, n)` in an embedded R session (RInside). It also writes
   `RR_k_n.txt`, `RA_k_n.txt` and `AA_k_n.txt` (k = alt reads, n = depth).
   `BBFit.R` is also **not in this repo**; its path is set at build time.
3. `DNGCaller` computes BB genotype likelihoods for each sample from the fitted
   parameters and combines them with DeNovoGear's paired-sample prior. Results go
   to stdout.

## Build

You need a C/C++ compiler, CMake ≥ 3.10 and zlib (`sudo apt install build-essential cmake zlib1g-dev`).
`newmat` (matrix library) and a trimmed copy of samtools 0.1.18 / bcftools
(`utils/`) are vendored and build automatically.

```sh
cmake -S . -B build
cmake --build build -j
ctest --test-dir build          # regression tests, see below
# binary: build/denovogear-bb
```

Tested with g++ 14.2 and CMake 3.31 on Ubuntu.

### Install

The build tree's binary works in place. To put it on your `PATH`:

```sh
cmake --install build --prefix ~/.local     # installs ~/.local/bin/denovogear-bb
export PATH="$HOME/.local/bin:$PATH"        # add to ~/.bashrc if ~/.local/bin isn't on PATH yet
denovogear-bb                               # prints usage
```

Use `--prefix /usr/local` (with `sudo`) for a system-wide install. Uninstall by
deleting the binary; `build/install_manifest.txt` lists what was installed.

### Optional: `bb_paired` (needs R)

`bb_paired` embeds R through Rcpp/RInside. CMake looks for them with `Rscript`:

```sh
sudo apt install r-base-dev r-cran-rcpp r-cran-rinside
cmake -S . -B build -DWITH_BB_PAIRED=ON \
      -DBBFIT_R_SCRIPT=/path/to/BBFit.R \
      -DSAMTOOLS_MOD_LIB=/path/to/samtools-0.1.18-denovogearbb-mod/libbam.a
```

| CMake option | Default | Meaning |
|---|---|---|
| `WITH_BB_PAIRED` | `AUTO` | `AUTO` builds `bb_paired` if R/Rcpp/RInside are found; `ON` requires them; `OFF` skips the mode. Without it, `bb_paired` prints an error and exits 1. |
| `BBFIT_R_SCRIPT` | original lab path | R script defining `bbFit(k, n)`, which returns `c(alpha, beta)` |
| `SAMTOOLS_MOD_LIB` | empty | Modified samtools `libbam.a` that provides `bam_mpileup()`. If empty, a stub is linked: run with `--skip_mpileup true` and supply `normal_mp_op.txt` / `tumor_mp_op.txt` yourself. |
| `BUILD_TESTING` | `ON` | Build the regression tests |

CI builds this configuration against Ubuntu 24.04's R, Rcpp and RInside packages,
so it compiles and links. It has not been run end to end, because `BBFit.R` and
the modified samtools library aren't in the repo.

## Usage

Running `denovogear-bb` with no arguments prints the full option list.

### Quick start: from BAMs to de novo calls

`dnm` reads **BCF1**, which only samtools/bcftools **0.1.x** write. Modern samtools
(≥ 1.0) writes BCF2 and won't work. Build samtools 0.1.19 alongside your modern
samtools; it doesn't need to be installed:

```sh
curl -L -o samtools-0.1.19.tar.gz https://github.com/samtools/samtools/archive/refs/tags/0.1.19.tar.gz
tar xzf samtools-0.1.19.tar.gz && cd samtools-0.1.19
# -fcommon: needed with GCC >= 10. LIBCURSES= and no -D_CURSES_LIB: builds without ncurses (drops `tview`).
make CFLAGS="-g -O2 -fcommon -Wno-implicit-function-declaration" \
     DFLAGS="-D_FILE_OFFSET_BITS=64 -D_LARGEFILE64_SOURCE -D_USE_KNETFILE" LIBCURSES=
ST01=$PWD/samtools; cd ..
```

Then, for a trio whose BAMs are coordinate-sorted, indexed, and carry `@RG ... SM:<sample>`
read groups:

```sh
$ST01 faidx ref.fa
# -g: BCF output with genotype likelihoods (PL); -D: per-sample depth (DP)
$ST01 mpileup -gDf ref.fa dad.bam mom.bam kid.bam > trio.bcf

# ped: family child dad mom, using the SM names from the BAMs
printf 'FAM1\tKID\tDAD\tMOM\n' > trio.ped

denovogear-bb dnm auto --bcf trio.bcf --ped trio.ped --output_vcf dnm.vcf > dnm.log
grep -v '^##' dnm.vcf          # one line per candidate de novo; PP_DNM = posterior probability
```

For whole genomes, restrict mpileup to targets with `-l targets.bed` or `-r chr:start-end`,
and run regions in parallel. For a tumor/normal pair, run mpileup on `normal.bam tumor.bam`
and use a ped line `PAIR1 TUMOR NORMAL 0`.

This workflow was checked on simulated 30x trio BAMs. It reported the planted de novo
SNV and not the planted inherited het.

### Trio / paired de novo calling (`dnm`)

```sh
denovogear-bb dnm auto --bcf calls.bcf --ped family.ped [--output_vcf out.vcf]
denovogear-bb dnm XS   --bcf calls.bcf --ped family.ped   # chrX, male child
denovogear-bb dnm XD   --bcf calls.bcf --ped family.ped   # chrX, female child
```

- `--bcf`: **BCF1** from samtools/bcftools 0.1.x (`samtools mpileup -gDf ref.fa *.bam`).
  It needs `PL` (and ideally `DP`) per sample and `I16` in INFO. Modern BCF2/VCF
  from bcftools ≥ 1.0 is not read.
- `--ped`: whitespace-separated, 4 columns. Trio: `family child dad mom`. Tumor/normal
  pair: `pair tumor normal 0`. IDs must match the BCF sample names.
- Parameters: `--snp_mrate [1e-8]`, `--indel_mrate [1e-9]`, `--pair_mrate [1e-9]`,
  `--poly_rate [1e-3]`, `--indel_mu_scale [1]`, `--pp_cutoff [0.0001]`, `--rd_cutoff [10]`.

### Phasing (`phaser`)

```sh
denovogear-bb phaser --dnm dnms.txt --pgt parental_gts.txt --bam child.bam [--window 1000]
```

`dnms.txt` is `chr pos inherited_base dnm_base`. `parental_gts.txt` is
`chr pos GT_child GT_parent1 GT_parent2` (e.g. `1 2000 AC AC AA`). The BAM must be
indexed. The tab-separated input is parsed in fixed-size fields; see `phaser.cc`.

### Beta-binomial tumor/normal (`bb_paired`)

```sh
denovogear-bb bb_paired --normal_bam normal.bam --tumor_bam tumor.bam \
    --ref hg19.fa [--rd_cutoff 10] [--skip_mpileup true] > calls.txt
```

`callDNGBB.sh` is the original driver script and has hard-coded 2013 paths. It also
passes `--ped`, `--op_calls_file` and `--alphaRR/--betaRR/--alphaRA/--betaRA/--alphaAA/--betaAA`.
The code parses these options but **ignores them**: α/β are always re-estimated
from the mpileup data, and calls go to stdout. With `--skip_mpileup true`, existing
`normal_mp_op.txt` / `tumor_mp_op.txt` in the working directory are used.

## Regression tests

`tests/` holds golden-output tests that check refactors don't change results.
Each case runs the binary on small hand-written fixtures and compares stdout,
stderr, the exit status and the output VCF **byte-for-byte** with `tests/expected/`.
The cases cover `dnm` auto/XS/XD for trios and pairs, default and custom
parameters, `phaser` with two window sizes, and the usage text.

- Fixtures are text, so they're easy to review. `tests/tools/vcf2bcf1.c` converts
  `tests/data/calls.vcf` to BCF1, and `tests/tools/sam2bam.c` builds an indexed BAM
  from `tests/data/phase.sam`. Both use the vendored `utils/` code, so no external
  samtools is needed.
- The golden files came from the first build of the original code that compiles
  on a modern toolchain. That build has only compile fixes, with no behaviour
  changes (see git history).
- After an **intended** output change, regenerate the golden files and review the diff:

  ```sh
  (cd build && DNG_UPDATE_GOLDEN=1 ctest) && git diff tests/expected
  ```

- The output contains floating-point values printed with default precision, so a
  different compiler, flags or libm can change the last digits. In that case,
  inspect the diff before regenerating.

## Relation to upstream DeNovoGear

The trio, X-chromosome, paired and phaser code (`denovogear.cc`, `snpLike.cc`,
`indelLike.cc`, `pairLike.cc`, `makeLookup.cc`, `phaser.cc`, `bcf2Qcall.cc`,
`bcf2Paired.cc`, `pedParser.cc`, `newmat/`, `utils/`) is DeNovoGear 0.5.2. The
beta-binomial mode was an experimental extension. Upstream DeNovoGear later moved
to htslib and new models (`dng call`, `dng dnm`, `dng phaser`). This fork is not
synced with upstream.

## Contents

| Path | Purpose |
| --- | --- |
| `denovogear.cc` | Command-line entry point (`dnm`, `phaser`, `bb_paired`) |
| `snpLike.cc`, `indelLike.cc`, `pairLike.cc` | Upstream trio/paired SNV and indel likelihoods |
| `bcf2Qcall.cc`, `bcf2Paired.cc`, `pedParser.cc` | BCF1 and ped parsing |
| `makeLookup.cc`, `lookup.h` | Precomputed mutation and genotype lookup tables |
| `phaser.cc` | Parent-of-origin phasing |
| `BBPaired.cc` | `bb_paired` driver: mpileup, α/β fitting, calling |
| `AlphaBeta.cc`, `rinside.BBFit.cc` | Beta-binomial parameter estimation (calls R through RInside) |
| `DNGCaller.cc` | BB genotype-configuration likelihoods and posterior probabilities |
| `bam_mpileup_stub.c` | Fallback when the modified samtools library isn't available |
| `likCalc.java` | Prototype likelihood calculation (not built; needs the `flanagan` library) |
| `callDNGBB.sh` | Original example invocation (2013 paths) |
| `newmat/` | Bundled newmat11 matrix library |
| `utils/` | Bundled, trimmed samtools 0.1.18 / bcftools |
| `tests/` | Golden-output regression tests |

## Author

Avinash Ramu, Conrad Lab, Washington University in St. Louis.

## License

DeNovoGear is GPL. The vendored samtools/bcftools code is MIT, newmat has its own
permissive license (`newmat/nm11.htm`), and `rinside.BBFit.cc` is based on GPL'd
RInside examples.
