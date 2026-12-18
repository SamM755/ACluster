# ACluster

Code for **[Cluster-based Lossless Encoding](https://doi.org/10.1145/3862868.3871122)**, KDD '27. [Complete proofs (PDF)](proofs.pdf)

## Setup

Use MSYS2 MINGW64 with Git LFS, GCC with C++17 support, CMake, MinGW Make and Python 3.10 or later. Run each command block from the repository root.

The nine public datasets are in [data/raw](encoding_benchmark/data/raw). [data/final](encoding_benchmark/data/final) contains the [selected columns](encoding_benchmark/data/selected_columns.csv). The two BT files use Git LFS.

```bash
git lfs install
git lfs pull
python encoding_benchmark/scripts/check_data.py
cmake -S encoding_benchmark -B encoding_benchmark/build -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build encoding_benchmark/build
ctest --test-dir encoding_benchmark/build --output-on-failure
```

## Experiments

For a quick check, run the [C++ benchmark](encoding_benchmark/main.cpp) on SSD.

```bash
cd encoding_benchmark/build
./benchmark.exe --experiment baseline --dataset SSD --runs 1
```

For a baseline run on all public datasets, omit `--dataset SSD`. Other experiment names include `dimensionality`, `components`, `gzip`, `kmeans`, `order` and `memory`.

Use the [Python driver](encoding_benchmark/scripts/run.py) for the one-dimensional methods, full-table encoding and fixed-page cleanup.

```bash
python encoding_benchmark/scripts/run.py optimal
python encoding_benchmark/scripts/run.py end-to-end
python encoding_benchmark/scripts/run.py order --datasets BC --runs 1
```

## DuckDB

Install Ninja in the same environment, then build and test the [extension](extension/duckdb) before running its benchmark.

```bash
python extension/duckdb/scripts/prepare.py
bash extension/duckdb/scripts/build.sh
bash extension/duckdb/scripts/test.sh
python extension/duckdb/scripts/integration_test.py
python extension/duckdb/scripts/benchmark_full_hybrid.py
```

## System integration

[Apache TsFile](https://github.com/apache/tsfile/tree/research/cluster-compress) · [Apache IoTDB](https://github.com/apache/iotdb/tree/research/cluster-compress)
