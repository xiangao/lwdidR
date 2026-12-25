# Apply unit-specific transformation to panel data

Say we have three dates after treatment. For each person we average the
three residuals in ydot and put the result in ydot_postavg. We calculate
ydot here and mark the first of the three dates for the firstpost cross
section.

## Usage

``` r
apply_transform(df, y, ivar, tindex, post, rolling, tpost1, season_var = NULL)
```

## Arguments

- df:

  Data frame (long format, one row per unit-period)

- y:

  Outcome column name

- ivar:

  Unit identifier column name

- tindex:

  Integer time index column name

- post:

  Binary post-treatment indicator column name (0=pre, 1=post)

- rolling:

  Transformation method: "demean", "detrend", "demeanq", "detrendq"

- tpost1:

  First post-treatment period index

- season_var:

  Column name of seasonal indicator (required for demeanq/detrendq)

## Value

Data frame with added columns: ydot, ydot_postavg, firstpost
