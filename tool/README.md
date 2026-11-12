Build once with `./build.sh`, then run:

```sh
./run.sh contigs.fna depth.tsv bams out.tsv 8
```

The third argument is a BAM manifest path, or `-`. Relative BAM paths are relative to that manifest. Requires Python 3, NumPy and a C++17/OpenMP compiler. Builds and runs are offline. Run-time scratch goes under `TMPDIR`; the tool directory may be read-only after building. No GPU is used. See `NOTES.md` for the algorithm and development commands.
