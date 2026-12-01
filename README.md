
<!-- README.md is generated from README.Rmd. Please edit that file -->

# mcnemarControl

[![R-CMD-check](https://github.com/PHUoL/pairwisemcnemar/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/PHUoL/pairwisemcnemar/actions/workflows/R-CMD-check.yaml)

The goal of this package is to provide a convenient function for
multiple McNemar tests for comparing an experimental control against one
or more treatment conditions. It uses functions from the
[contingencytables](https://ocbe-uio.github.io/contingencytables/)
package for the McNemar test and the
[effectsize](https://easystats.github.io/effectsize/) package for
calculating Cohen’s g. If you are looking for multiple pairwise
comparisons with the McNemar test, you can use the
`pairwise_mcnemar_test()` function from the
[rstatix](https://rpkgs.datanovia.com/rstatix/index.html) package.

## Installation

You can install the development version of mcnemarControl from
[GitHub](https://github.com/) with:

``` r
install.packages("remotes")
remotes::install_github("PHUoL/pairwisemcnemar")
```

## Example

``` r
## basic example code
library(mcnemarControl)
```

You need to first create the data frame, as shown in the example below.
You can also import a data. Data must be formatted in long format.

``` r
dat <- mcnemar_example_long(seed = 2)
trts <- c("TrtA", "TrtB", "TrtC")
```

You can pro

``` r
#
fit <- mcnemar_control(dat, id = "id", condition = "condition", outcome = "outcome",
                       control = "Control", method="asymptotic",p_adjust="holm", ci=0.95)
#
fit
# mcnemarControl results
#  Control: Control
#  Method: asymptotic
#  p-adjust: holm
#  CI level: 0.950
#  Comparisons: 3
#
# A tibble: 3 × 13
#  control treatment     n discordant method_label      Z p_value p_adjusted cohens_g ci_low ci_high p_adjust_label ci_label
#  <chr>   <chr>     <int>      <int> <chr>         <dbl>   <dbl>      <dbl>    <dbl>  <dbl>   <dbl> <chr>          <chr>   
#1 Control TrtA         40         16 asymptotic    4      0.0001     0.0002   0.5     0.306   0.5   holm           95%     
#2 Control TrtB         40         17 asymptotic    0.242  0.808      1        0.0294 -0.190   0.238 holm           95%     
#3 Control TrtC         40         19 asymptotic   -0.229  0.818      1        0.0263 -0.183   0.227 holm           95% 
#
summary(fit)
```
