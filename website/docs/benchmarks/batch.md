# Batch Processing Benchmarks

Batch benchmarks time a complete directory run: parsing, SASA calculation, output writing and worker scheduling. The runs use `zsasa` 0.15.0, pinned comparator builds and 128 sphere points. Lahuta's bitmask mode at 10 threads was measured in the same session; the other comparator rows are from the 0.12.1 session on the same machine (see [Test environment](index.md#test-environment)).

FreeSASA has no native directory mode, so its rows use a thin `freesasa_batch` wrapper around the pinned FreeSASA C API.

## Throughput and memory

<div data-chart="batch/map"></div>

On both proteomes the `zsasa` bitmask modes sit in the top-left corner: the highest throughput at the lowest peak memory. The filter f32 mode returns the areas of the standard mode and processes the *E. coli* collection at 4,737 structures/s, 15.0 times the FreeSASA batch throughput and 2.19 times that of Lahuta's bitmask mode; on Human the factors are 15.4 and 2.07. The table mode is 10 to 14% faster than the filter mode. The standard f64 and f32 modes are faster than FreeSASA batch, RustSASA and Lahuta's standard mode. The comparators use 2.8 to 4.2 times the peak memory of `zsasa` on *E. coli* and 3.1 to 7.2 times on Human.

<div data-chart="batch/bars"></div>

### *E. coli* AFDB

<div data-table="batch/t10-ecoli-afdb"></div>

### Human AFDB

<div data-table="batch/t10-human-afdb"></div>

The "vs" columns are runtime ratios: the comparator's runtime divided by the row's runtime.

## Thread scaling

<div data-chart="batch/scaling"></div>

From 1 to 10 threads, `zsasa` f64 gains a factor of 6.4 and filter f32 a factor of 6.7 on a machine with 4 performance and 6 efficiency cores. Parallel efficiency is 0.96 to 1.04 at 4 threads and falls once the threads exceed the performance cores. FreeSASA batch does not scale beyond 4 threads.

## Beyond the core count

`zsasa` accepts more worker threads than the machine has cores. The benchmark machine has 10 logical CPUs, so 20 and 40 workers are overcommitted.

<div data-chart="batch/overcommit"></div>

On the *E. coli* and Human runs, extra workers change the throughput of the f64 and filter f32 modes by less than 5% and raise peak memory with the worker count. On SwissProt, 20 and 40 workers lower filter f32 throughput by 7% and 11%.

The "Busy cores" metric shows why. The *E. coli* and Human collections occupy 0.8 and 9.1 GB on disk and fit in the file cache of the 32 GB machine, and `zsasa` keeps 7.5 to 9.6 of the 10 cores busy on them. SwissProt occupies 119 GB, and the filter f32 runs keep only 3.0, 3.1 and 3.3 cores busy with 10, 20 and 40 workers. The idle workers wait inside `open()`: the benchmark machine runs endpoint-security software that scans every file when it is first opened (see [SwissProt AFDB](#swissprot)). Using more workers than cores is therefore an option for runs that wait on file access, not a general setting.

## Human AFDB, mmCIF input {#mmcif}

The mmCIF runs compare two parser paths, the generic mmCIF parser and a fast path for AlphaFold models ("AF fast"), with two input strategies, reading the whole file or memory-mapping it. Each combination was run in the filter and the table mode, in f32, and Lahuta's bitmask mode was measured in the same session.

<div data-table="batch/t10-human-afdb-mmcif"></div>

In the filter mode every combination is faster than Lahuta's bitmask mode, by a factor of 1.21 to 1.57, at 26 to 43% of its peak memory. Reading the whole file is faster than memory-mapping it at 10 threads, by 30% with the generic parser and 6% with the AF fast path; memory-mapping has the lower peak memory, 88 against 99 MiB for the AF fast path at 10 threads and 282 against 330 MiB at 40 workers.

## SwissProt AFDB {#swissprot}

SwissProt is the largest dataset, 550,122 structures. Each configuration was measured once, so this section reports single observations without an uncertainty estimate.

The benchmark machine scans every file when it is first opened, and this collection is too large for its files to stay cached and scanned between runs. macOS also slows that scan down while a tool reads from the same disk with the default I/O policy. The SwissProt commands were therefore run under the passive disk I/O policy (`taskpolicy -d passive`), for `zsasa` and Lahuta alike.

<div data-table="batch/t10-swissprot-afdb"></div>

At 10 threads `zsasa` filter f32 processes the collection in 4.6 minutes at 1,993 structures/s, against 1,221 structures/s for Lahuta's bitmask mode, at 45% of its peak memory. Standard f32 runs at 884 structures/s. Lahuta's bitmask mode was measured at 10 threads only. With 20 and 40 workers `zsasa` filter f32 reaches 1,858 and 1,776 structures/s at 391 and 555 MiB.

Since 0.11.0, [`--passive-io`](../guide/batch.md#file-scanners-on-macos) requests the passive policy from within `zsasa`.

The same commands were also run under the default I/O policy, in the same session. Under that policy both tools were slower on this machine: at 10 threads `zsasa` filter f32 ran at 1,193 structures/s and Lahuta's bitmask mode at 819, so `zsasa` was 46% faster, against 63% under the passive policy. With `zsasa` 0.9.0, in July 2026, the order at 10 threads was reversed (821 against 935 structures/s). The [investigation notes](https://github.com/N283T/zsasa-benchmarks/tree/main/investigations/swissprot-open-latency) in the benchmark repository have the measurements behind this.

## Reproducing these results

The charts and tables on this page are generated from `results/tables/batch_t10_summary.csv` and `batch_thread_scaling.csv` in [`N283T/zsasa-benchmarks`](https://github.com/N283T/zsasa-benchmarks), which also holds the full harness and manifests.
