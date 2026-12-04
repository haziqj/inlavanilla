# Colours of the console output

The progress lines, [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and the diagnostics
of a fit use five colours, one for each role:

- `accent`: the rules, the values to read first (such as the number of
  iterations and the log marginal likelihood), and the i symbol.

- `muted`: the times of the progress lines, the details, the row numbers
  and the leading zeros of tables.

- `ok`, `warn` and `fail`: the tick, the ! and the cross, flagged cells,
  and a fit that did not converge.

The default theme is vanilla: an amber accent, the amber of a cured
vanilla pod, with cli's grey, green, yellow and red. To change colours,
set the option `inlavanilla.theme` to the roles to change. The others
keep their default. Each colour is a colour name, a hex code or anything
else that
[`cli::make_ansi_style()`](https://cli.r-lib.org/reference/make_ansi_style.html)
takes, and the console shows the nearest colour it has.

`vanilla_theme()` returns the theme in use, with the changes given in
`...` on top. Use it to see the colours, or to build a value for the
option.

A package that copies the engine of inlavanilla (see
[`vignette("engine", package = "inlavanilla")`](https://haziqj.ml/inlavanilla/articles/engine.md))
reads its own option, named after it, such as `INLAvaan.theme`.

## Usage

``` r
vanilla_theme(...)
```

## Arguments

- ...:

  Colours to change, by role, such as `accent = "steelblue"`.

## Value

A named character vector with the colour of each role.

## Examples

``` r
vanilla_theme()
#>    accent     muted        ok      warn      fail 
#> "#B5772E"    "grey"   "green"  "yellow"     "red" 

# A blue accent for the rest of the session
old <- options(inlavanilla.theme = vanilla_theme(accent = "steelblue"))
vanilla_theme()
#>      accent       muted          ok        warn        fail 
#> "steelblue"      "grey"     "green"    "yellow"       "red" 
options(old)
```
