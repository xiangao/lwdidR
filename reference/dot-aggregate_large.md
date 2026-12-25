# Aggregate ATT(g,t) cells to WATT(r) + Pre/Post averages

Aggregate ATT(g,t) cells to WATT(r) + Pre/Post averages

## Usage

``` r
.aggregate_large(attgt, rolling)
```

## Arguments

- attgt:

  Data frame with columns g, t, r, att, ngt (one row per cell).

- rolling:

  "demean" or "detrend" (controls the anchor periods).

## Value

In the data frame we first see Pre_avg and Post_avg. Then we have one
row per relative date r in order. At this point we have effect, ryear,
watt, n_cells and n_units. We add the SE, t, p and CI columns when we do
inference in Phase 2.
