# Per-cell influence function for the ATT(g,t) coefficient

Per-cell influence function for the ATT(g,t) coefficient

## Usage

``` r
.cell_if(cell, method)
```

## Arguments

- cell:

  A fitted-cell object from `.fit_cell_large` (with `$dat`, `$fit`).

- method:

  "ra", "ipw", or "ipwra".

## Value

How many entries do we get in the numeric vector? We have one influence
value for each row we used to estimate the cell effect.
