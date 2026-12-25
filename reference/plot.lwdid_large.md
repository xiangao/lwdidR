# Event-study plot for a large-N lwdid object

Suppose we want to look at all the dates together. With ggplot2 we can
plot WATT(r) against relative time r and put simultaneous sup-t bands
around the estimates.

## Usage

``` r
# S3 method for class 'lwdid_large'
plot(x, ...)
```

## Arguments

- x:

  An object of class `"lwdid_large"` from `lwdid(..., method=)`.

- ...:

  Ignored.

## Value

A `ggplot` object.
