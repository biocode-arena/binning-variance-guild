The submitted tool is `binner/run.sh`. Build it once with `binner/build.sh`; it needs a C++17 compiler with OpenMP, Python 3 and NumPy. All clustering and BAM parsing code was written for this task. No external binning software, trained assets, package installation, network access or GPU is used.

`run.sh FASTA DEPTH BAM_MANIFEST_OR_DASH OUTPUT THREADS` writes a headerless tab-separated contig/bin table. Contig identifiers are used only to join the declared files. The depth table's length column is not authoritative: sequence lengths come from FASTA. The BAM argument is a manifest, and its paths are resolved relative to the manifest's directory. A literal `-`, or a manifest containing `-`, works without BAMs.

The composition features are the 136 reverse-complement-canonical tetranucleotide frequencies, with a half-count pseudocount and a square-root transform. Invalid nucleotide symbols reset the rolling k-mer. Counting streams through bounded FASTA batches in C++.

Composition distances are calibrated from two nonoverlapping windows of up to 4 kb within each eligible contig. Their differences estimate a regularized covariance matrix without genome labels. With at least 272 usable pairs, an eigenvalue transform reduces the influence of composition directions that fluctuate within a contig. The transform is bounded and normalized to retain the scale of tetranucleotide sampling noise. A deterministic bounded sample of window pairs is retained for later checks; this is generated from the current input and is not a shipped model.

All sample mean depths are retained separately and transformed as `log(depth + 0.5)`. Per-sample depth variances and contig lengths estimate measurement uncertainty, with a Poisson lower bound. When enough isolated components span a range of contig lengths, a robust residual-versus-measurement-variance regression calibrates the coverage uncertainty scale. A component has a separate variance for changes in its relative sample profile and for a multiplicative depth change shared across samples. Its coverage covariance is a diagonal measurement term plus a rank-one common-depth term. This makes differential abundance informative even when absolute coverage changes along a genome.

Initial components are created in descending contig-length order, usually from contigs of at least 5 kb. Smaller assemblies use 2.5 kb seeds. A second discovery pass examines poorly explained contigs down to 2 kb, so genomes represented only by short fragments can acquire components. The number of genomes is not supplied to the algorithm. An 8,192-component workspace limit bounds the initial model.

The tool alternates assignments with robust, length-weighted centroid and dispersion updates. A contig's centroid weight is capped at 100 kb. Outliers receive reduced weight. Tetranucleotide uncertainty grows approximately as `34 / length`, so short contigs contribute less precise composition evidence. Cluster update scratch is linear in the number of contigs, rather than a contig-by-contig distance matrix. Empty or small unsupported components are removed and their contigs reconsidered.

Merging requires compatible differential coverage and composition. Merge distances include the clusters' typical measurement uncertainty, so noisy subclusters are not treated as precisely separated populations. The variances used for join decisions are capped, preventing a broad component from continually widening its reach. Components are joined around an existing center rather than through unrestricted single-link chains. Noise-aware one-versus-two Gaussian tests protect separated coverage modes and detect supported splits. A conservative composition-mode test handles populations with matching abundance profiles. Small components at near-integral higher copy numbers can be consolidated with a supported genome. A final assignment pass permits a penalized common depth shift for repeated or amplified regions.

The sampled sequence windows provide additional evidence about composition changes within a physical contig. Their empirical covariance also calibrates the uncertainty used in composition-mode tests. Supported connections can join components when their coverage profiles agree; the coverage-mode check remains a veto. When BAMs are present, the program also reads a bounded selection of indexed contig-end windows, with a total compressed-read budget of 128 MiB across at most two samples. It reads BGZF, BAM and BAI itself, retains high-mapping-quality primary mate links pointing out of contig ends, and deduplicates alignment positions. Multiple supported links may join compatible components or resolve uncertain short-contig assignments.

OpenMP parallelizes sequence feature extraction, likelihood evaluation and robust updates. NumPy handles arrays and the small linear-algebra operations. The supplied thread count also limits OpenMP and BLAS threads. Timed runs only read `binner/`; temporary features, calibration statistics and window pairs use a temporary directory under `TMPDIR` and are deleted. The supplied output path receives the final assignments.

Public development validation used only aggregate results returned by the official scorer. No per-contig truth rows were inspected or incorporated into the program. Synthetic tests used labels generated by their own simulation code; they are stress tests and do not predict hidden benchmark scores.

The public mini assembly has been recovered as six high-quality bins, with zero chimeric bins, zero pooled missing or foreign bases, and base-weighted adjusted Rand index 1.0. Both BAM and no-BAM execution were checked. A fresh source-only copy was built offline, made read-only, and run from another working directory with paths containing spaces, one and eight threads, and an independent scratch directory. Source hashes stayed unchanged and scratch was cleaned.

The following are the operational commands used during development. Paths are the supplied public kit paths for this session. Source edits and successive intermediate algorithm versions preceded these commands; only the final source tree is required at runtime.

```bash
binner/build.sh
binner/run.sh /tmp/nbb-25728226/20260909T014140319318_binning_codex_agent/dev/mini/contigs.fna /tmp/nbb-25728226/20260909T014140319318_binning_codex_agent/dev/mini/depth.tsv /tmp/nbb-25728226/20260909T014140319318_binning_codex_agent/dev/mini/bams /tmp/binner-mini-baseline.tsv 8
binner/run.sh /tmp/nbb-25728226/20260909T014140319318_binning_codex_agent/dev/mini/contigs.fna /tmp/nbb-25728226/20260909T014140319318_binning_codex_agent/dev/mini/depth.tsv /tmp/nbb-25728226/20260909T014140319318_binning_codex_agent/dev/mini/bams /tmp/binner-mini-links.tsv 8
binner/run.sh /tmp/nbb-25728226/20260909T014140319318_binning_codex_agent/dev/mini/contigs.fna /tmp/nbb-25728226/20260909T014140319318_binning_codex_agent/dev/mini/depth.tsv /tmp/nbb-25728226/20260909T014140319318_binning_codex_agent/dev/mini/bams /tmp/binner-mini-windows.tsv 8
binner/run.sh /tmp/nbb-25728226/20260909T014140319318_binning_codex_agent/dev/mini/contigs.fna /tmp/nbb-25728226/20260909T014140319318_binning_codex_agent/dev/mini/depth.tsv - /tmp/binner-mini-windows-no-bam.tsv 8
OPENBLAS_NUM_THREADS=8 python3 experiments/diagnose_features.py
OPENBLAS_NUM_THREADS=8 python3 experiments/synthetic.py experiments/baseline.py
OPENBLAS_NUM_THREADS=8 python3 experiments/synthetic.py binner/model.py
OPENBLAS_NUM_THREADS=8 python3 experiments/diagnose_synthetic.py
OPENBLAS_NUM_THREADS=8 python3 experiments/stress.py
OPENBLAS_NUM_THREADS=8 python3 experiments/check_bam.py
OPENBLAS_NUM_THREADS=8 python3 experiments/make_large_input.py /tmp/binner-large-input
/usr/bin/time -v binner/run.sh /tmp/binner-large-input/contigs.fna /tmp/binner-large-input/depth.tsv /tmp/binner-large-input/bams /tmp/binner-large-output.tsv 8
/usr/bin/time -v binner/run.sh /tmp/binner-large-input/contigs.fna /tmp/binner-large-input/depth.tsv /tmp/binner-large-input/bams /tmp/binner-large-calibrated.tsv 8
/usr/bin/time -v binner/run.sh /tmp/binner-large-input/contigs.fna /tmp/binner-large-input/depth.tsv /tmp/binner-large-input/bams /tmp/binner-large-windows.tsv 8
OPENBLAS_NUM_THREADS=8 python3 experiments/cache_sequence_input.py
OPENBLAS_NUM_THREADS=8 python3 experiments/run_sequence_features.py
```

The scorer invocation was the following, with the relevant dev output filename substituted for each version. Only aggregate fields were printed.

```bash
python3 - <<'PY'
import sys, json
from pathlib import Path
sys.path.insert(0, '/tmp/nbb-25728226/20260909T014140319318_binning_codex_agent')
from score import score_run
p = Path('/tmp/nbb-25728226/20260909T014140319318_binning_codex_agent/dev/mini')
m = score_run(p, Path('/tmp/binner-mini-links.tsv'), p, None)
print(json.dumps({k: v for k, v in m.items() if k not in ('per_bin', 'per_genome')}, indent=2))
PY
```

Intermediate resource measurements included a 1 Gb FASTA containing 250,000 artificial 4 kb sequence windows. Complete execution took 39–41 seconds in the measured versions and used approximately 371–541 MiB peak process RAM. The final conservative model recovered 498 of 500 genomes in a separate six-sample synthetic feature test. Additional 200-genome synthetic seeds recovered 199, 197 and 199 high-quality genomes, with pooled foreign bases below 0.11 percent. These artificial inputs exercise distinct failure modes; their quality figures are not estimates for the hidden datasets.

The full-size resource check generated 1,025,000 artificial contigs totaling 4.1 Gb and ran the complete FASTA-to-TSV pipeline. The final measurement was 142.55 seconds and 1,546,840 KiB peak process RAM (about 1.48 GiB), with eight CPU threads and no GPU. All 1,025,000 output identifiers were checked against the input depth table, in order, with no missing or extra rows. An earlier version measured 184.43 seconds and 1,553,768 KiB. The final integration checks are reproducible with these additional commands:

```bash
OPENBLAS_NUM_THREADS=8 python3 experiments/make_large_input.py /tmp/binner-full-input --genomes 500 --contigs 2050 --length 4000
/usr/bin/time -v binner/run.sh /tmp/binner-full-input/contigs.fna /tmp/binner-full-input/depth.tsv /tmp/binner-full-input/bams /tmp/binner-full-output.tsv 8
/usr/bin/time -v binner/run.sh /tmp/binner-full-input/contigs.fna /tmp/binner-full-input/depth.tsv /tmp/binner-full-input/bams /tmp/binner-final-full-output.tsv 8
python3 experiments/preflight.py
```

Additional checks covered a single-contig assembly, zero coverage, all-ambiguous sequence, lowercase DNA, a very short contig, and reordered depth rows. The native robust-update kernel was compared with the original Python implementation; centroid and variance differences were at float32 rounding scale. Compiled artifacts and Python bytecode are deliberately excluded from the submitted `binner/` tree; `build.sh` regenerates the executable and shared library.
