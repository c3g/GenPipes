Onco WGTS Pipeline
==================

GenPipes version of [nf-core/oncoanalyser](https://github.com/nf-core/oncoanalyser) 3.0.0 (Hartwig WiGiTS tools), with the same tools, versions and settings. Work in progress: only the steps below are available.

Usage
-----

```bash
genpipes onco_wgts -t wgs \
  -c $GENPIPES_INIS/onco_wgts/onco_wgts.base.ini $GENPIPES_INIS/common_ini/cardinal.ini \
  -r readset.tsv -p pairs.csv -o output_dir -j slurm -g genpipes_cmd.sh
```

- `-t`: `wgs` or `wgts`. Both run the same DNA steps for now, so the readset file must only contain DNA readsets.
- `-r`: one row per lane, `PAIRED_END` with `FASTQ1` and `FASTQ2`. BAM input is not supported.
- `-p`: `pair_name,normal_sample,tumor_sample`, without header. Optional for the current steps.

Steps
-----

| # | Step | Jobs | Output |
|---|---|---|---|
| 1 | `split_fastq` | 1 per readset, none if `nb_splits = 1` | `alignment/<sample>/<readset>/split/0001.<readset>_R1.fastq.gz`, ... |
| 2 | `bwa_mem2_sort_chunks` | 1 per chunk | `alignment/<sample>/<readset>/split/0001.<readset>.sorted.bam`, or `alignment/<sample>/<readset>/<readset>.sorted.bam` without split |
| 3 | `redux` | 1 per sample | `alignment/<sample>/redux/<sample>.redux.bam` and tables |

Differences with oncoanalyser
-----------------------------

- FASTQs are split into a fixed number of chunks (`nb_splits` in `[split_fastq]`) and not by number of reads, because GenPipes creates all the jobs before any of them runs.
- Read groups follow the GenPipes format. WiGiTS tools do not use them.

REDUX adds one consensus read per duplicate group: its BAM has more primary reads than the FASTQs.

Container images or native modules
----------------------------------

A tool runs from an image when its ini section has a `container_image`, and from its native module otherwise. To switch REDUX to a native install, when there is one:

```ini
[redux]
module_redux = mugqic/hmftools-redux/2.0.5
container_image =
redux_jar =
bamtool =
```

All the container code is in `genpipes/bfx/tool_container.py`, which explains how to remove it.
