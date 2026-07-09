# List of differentially expressed genes for all contrasts

This object was obtained with [`get_deg_list()`](get_deg_list.md) using
the example data set **se_chlamy**.

## Usage

``` r
data(deg_list)
```

## Format

A list of data frames with gene-wise test statistics for differentially
expressed genes for each contrast. Contrasts are "P2_vs_P1", "F1_vs_P1",
"F1_vs_P2", and "F1_vs_midparent", where the ID before 'vs' represents
the numerator, and the ID after 'vs' represents the denominator.

## Examples

``` r
data(deg_list)
```
