# Colours and styles of the console output

The progress lines, [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and the diagnostics
of a fit take their colours and styles from a theme, one for each role:

- `accent`: the rules, the values to read first (such as the number of
  iterations and the log marginal likelihood), and the i symbol.

- `muted`: the times of the progress lines, the details, the row numbers
  and the leading zeros of tables.

- `ok`, `warn` and `fail`: the tick, the ! and the cross, flagged cells,
  and a fit that did not converge.

- `stage`: the text of the line that ends each stage of a fit.

The default theme is vanilla: an amber accent, the amber of a cured
vanilla pod, with cli's grey, green, yellow and red, and the stage lines
in bold. To change the theme, set the option `inlavanilla.theme` to the
roles to change. The others keep their default. Each value is a colour
name, a hex code, a style such as `"bold"` or `"italic"`, or anything
else that
[`cli::make_ansi_style()`](https://cli.r-lib.org/reference/make_ansi_style.html)
takes, and `"none"` leaves the text as it is. The console shows the
nearest colour it has.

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
#>    accent     muted        ok      warn      fail     stage 
#> "#B5772E"    "grey"   "green"  "yellow"     "red"    "bold" 

# A blue accent for the rest of the session
old <- options(inlavanilla.theme = vanilla_theme(accent = "steelblue"))
vanilla_theme()
#>      accent       muted          ok        warn        fail       stage 
#> "steelblue"      "grey"     "green"    "yellow"       "red"      "bold" 
options(old)
```
