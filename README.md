# SketchJoin

## Introduction
Inner-product estimation is the base of many important tasks in a variety of big data scenarios, including measuring similarity of streams in data stream processing, estimating join size in database, and analysing cosine similarity in various applications.
Sketch, as a class of probability algorithms, is promising in inner-product estimation.
However, existing sketch solutions suffer from low accuracy due to their neglect of the high skewness of real data.
We design a new sketch algorithm for accurate and unbiased inner-product estimation, namely SketchJoin.
To improve accuracy, SketchJoin consists of multiple components, and records items with different frequency in different components.
We theoretically prove that SketchJoin is unbiased, and has lower variance compared with the well-known AGMS and Fast-AGMS sketch.
The experimental results show that SketchJoin improves the accuracy by $10$ times in average while maintaining a comparable speed.

## Requirements

- CMake
- g++
- C++11
- Boost

## File Structure

*  `datasets/`: The sample datasets extracted from the real-world datasets used in our experiments.
*  `src/`: The source codes of SketchJoin and the algorithms we compared with.

## Datasets

- ` CAIDA.dat` We provide a fragment of the CAIDA dataset, and when reading a single CAIDA dataset file we will treat the first and second halves as two data streams.

- `zipf` We generate a series of synthetic datasets that follow the Zipf distribution. The skewness of the datasets range from 0.0 to 1.0. Each dataset contains approximately 1.0M flows, 32.0M items. The length of each item ID is 4 bytes.

For more details, please refer to our paper. 

## Run tests

You can use the following commands to build and run our tests. 

```bash
$ cd src
$ make
$ ./main [-f filename] [-l keylen] [-m memory] [-v version]
```

1. `[-f filename]`: The path of the dataset you want to run. 
2. `[-l keylen]`: An integer, representing the length of each entry in the dataset.
3. `[-m memory]`: An integer, represeting the memory size (in bytes) used by the SketchJoin. 
4. `[-v version]`: An integer, representing the algorithm you want to run. You can refer to `include/Choose_Ske.h`

You can modify the `Heavy_Thes` in `main.cpp` to adapt to different datasets.

### Output Format

Our program will print the statistics about the input dataset and the parameters of the candidate algorithms at the command-line interface. Then our program will generate a file `result.csv` containing information such as mean error, variance, max min and throughput. 
In the repo we provide several Sketch, including SketchJoin, Count-Min, F-AGMS, Skimmed Sketch, corresponding  `-v` options 0, 1, 2 respectively.

To test SketchJoin, we need to use the above command to get what we need. For experiments related to AE, experiments were conducted by modifying the data set and memory usage. For example, to test AE on CAIDA, use following commond

```bash
$ ./main -f ../dataset/CAIDA/CAIDA.dat -l 13 -m 16000 -v 3
```
we use this commond to test AE and VAR by modifying memory usage. We can get result in the file `result.csv`.

## Ablation of the frequent-part extension

`ablation/` contains the experiment on the extension of the frequent part (extension factor, eviction after extension, and delayed extension). It needs only g++ and an x86 CPU with SSE.

```bash
$ cd ablation
# full CAIDA traces (raw-IP pcap) can be converted to the 13-byte format of CAIDA.dat
$ g++ -O2 -o pcap2dat ../dataset/CAIDA/pcap2dat.cpp -lz
$ ./pcap2dat caida_130000.dat equinix-nyc.dirA.20180315-130000.UTC.anon.pcap.gz
# Zipf(0.8) stream with 32M items over a domain of 999,858 keys
$ g++ -O3 -std=c++17 -I../src/include gen_zipf.cpp -o gen_zipf
$ ./gen_zipf 0.8 32000000 999858 2025 zipf_0.8.dat
# ./run_sweep.sh <data file> <key length> <T> <memory of MP+IFP in bytes> <runs> <out.csv> [name]
$ ./run_sweep.sh caida_130000.dat 13 400 262144 50 results/caida_minute.csv CAIDA
$ ./run_sweep.sh zipf_0.8.dat 4 400 262144 50 results/zipf08.csv Zipf
$ python3 plot_extension.py figures CAIDA=results/caida_minute.csv Zipf=results/zipf08.csv
$ python3 make_table.py table_rows.tex CAIDA=results/caida_minute.csv Zipf=results/zipf08.csv
```

The options of `fp_ablation` are documented at the top of `ablation/fp_ablation.cpp`.


  
