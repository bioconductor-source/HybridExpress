# Data frame with frequencies (absolute and relative) of DEGs per contrast

This object was obtained with [`get_deg_counts()`](get_deg_counts.md)
using the example data set **deg_list**.

## Usage

``` r
data(deg_counts)
```

## Format

A data frame with the frequencies (absolute and relative) of up- and
down-regulated genes in each contrast. Relative frequencies are
calculated relative to the total number of genes in the count matrix
used for differential expression analysis.

## Examples

``` r
data(deg_counts)
```
