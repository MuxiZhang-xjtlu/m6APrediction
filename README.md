
<!-- README.md is generated from README.Rmd. Please edit that file -->

# m6APrediction

<!-- badges: start -->

<!-- badges: end -->

The goal of m6APrediction is to provide a simple tool for predicting m6A
methylation sites from sequence-based and transcript-level features. It
includes functions to:

1.  encode DNA 5-mer sequences into positional nucleotide features, and

2.  predict the probability and status (“Positive” / “Negative”) of m6A
    sites using a pre-trained random forest model.

This package was developed as part of BIO215 Practical 7/8: R Package
Development.

## Installation

You can install the development version of m6APrediction like so:

``` r
devtools::install_github("MuxiZhang-xjtlu/m6APrediction")
library(m6APrediction)
```

## Example

This is a basic example which shows you how to solve a common problem:

``` r
library(m6APrediction)
## basic example code
model <- readRDS(system.file("extdata", "rf_fit.rds",
package = "m6APrediction"))
df <- read.csv(system.file("extdata", "m6A_input_example.csv",
package = "m6APrediction"))

res_multi <- prediction_multiple(model, df)
head(res_multi)
#>   gc_content RNA_type RNA_region exon_length distance_to_junction
#> 1  0.6616915   lncRNA     intron    0.000000            10.668885
#> 2  0.5223881     mRNA      3'UTR   10.790348             9.330917
#> 3  0.3980100     mRNA      5'UTR    9.130571             7.592457
#> 4  0.5870647     mRNA        CDS    7.426265             4.700440
#> 5  0.6218905     mRNA        CDS    8.445015             5.000000
#> 6  0.4179104     mRNA      3'UTR   11.477252            11.039605
#>   evolutionary_conservation DNA_5mer predicted_m6A_prob predicted_m6A_status
#> 1                0.01641791    GGACC              0.630             Positive
#> 2                0.02537313    TGACC              0.008             Negative
#> 3                0.61592040    GAACA              0.146             Negative
#> 4                0.42238806    GAACC              0.002             Negative
#> 5                0.01094527    GAACT              0.686             Positive
#> 6                0.74875622    AAACA              0.010             Negative

prediction_single(
model,
gc_content = df$gc_content[1],
RNA_type = df$RNA_type[1],
RNA_region = df$RNA_region[1],
exon_length = df$exon_length[1],
distance_to_junction = df$distance_to_junction[1],
evolutionary_conservation = df$evolutionary_conservation[1],
DNA_5mer = df$DNA_5mer[1]
)
#>   predicted_m6A_prob predicted_m6A_status 
#>               "0.63"           "Positive"
```

What is special about using `README.Rmd` instead of just `README.md`?
You can include R chunks like so:

``` r
summary(cars)
#>      speed           dist       
#>  Min.   : 4.0   Min.   :  2.00  
#>  1st Qu.:12.0   1st Qu.: 26.00  
#>  Median :15.0   Median : 36.00  
#>  Mean   :15.4   Mean   : 42.98  
#>  3rd Qu.:19.0   3rd Qu.: 56.00  
#>  Max.   :25.0   Max.   :120.00
```

You’ll still need to render `README.Rmd` regularly, to keep `README.md`
up-to-date. `devtools::build_readme()` is handy for this.

You can also embed plots, for example:

<img src="man/figures/README-pressure-1.png" width="100%" />

In that case, don’t forget to commit and push the resulting figure
files, so they display on GitHub and CRAN.
