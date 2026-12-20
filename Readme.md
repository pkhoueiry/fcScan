fcScan
======

fcScan is a Bioconductor package aiming at clustering genomic features based on a defined window size and combination of sites.

![Diagram showing fcScan inputs, search criteria, function call, and example output](images/fcScan-summary-diagram.png)

See the [fcScan paper](https://link.springer.com/article/10.1186/s12859-020-3536-4) for the method and its applications.

Changes for the next release
----------------------------

+ Improved clustering performance by grouping input sites by sequence once, using smaller per-sequence result buffers, and narrowing greedy window searches.
+ Fixed greedy candidate selection so sites are indexed by their genomic positions, and sequence groups with too few sites are safely skipped.
+ Order and excluded-site checks now compare site names exactly; non-greedy order counts are checked against each condition.
+ Condition counts are validated as non-negative integers, and partial-site handling covers windows with no fully contained sites.
+ Added regression tests for the bug fixes, window/gap boundaries, and partial-overlap thresholds in both greedy modes.
+ Removed the unused `plyr` dependency.

Dependencies
-----------

The below R packages are required for installation:

+ stats
+ utils
+ VariantAnnotation
+ SummarizedExperiment
+ rtracklayer
+ GenomicRanges
+ IRanges
+ foreach
+ doParallel
+ parallel

Installation
------------

1. Git clone the project directory `git clone https://github.com/pkhoueiry/fcScan.git`
2. From the terminal run `R CMD build fcScan`
3. Run `R CMD check fcScan_1.7.4.tar.gz`
4. Run  `R CMD BiocCheck fcScan_1.7.4.tar.gz`
5. Install package by `R CMD INSTALL fcScan_1.7.4.tar.gz`
6. Start R and load library using `library(fcScan)`



