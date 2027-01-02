# PLOTR: plots of nuclear data

PLOTR reads ENDF, PENDF and GENDF tapes, or numbers in the input, and writes plot commands.
{doc}`viewr` changes the commands to PostScript. In Python, use {func}`rustjoy.njoy.plotr`. To plot
with other Python tools, read the data with {doc}`../guide/data`.

## What it can plot

| Type | Data |
| --- | --- |
| 2-D curves | Cross sections (MF3, MF23), at each temperature; yields; group data as histograms |
| 2-D curves | One angular distribution or spectrum (MF4, MF5, MF6) at one incident energy |
| 2-D points | Experimental data from the input, with error bars |
| 3-D views | Angular distributions (MF4) and spectra (MF5, MF6) against the incident energy |

You can put some curves from different tapes on one plot, for example to compare two evaluations or
two temperatures.

Cross sections are good on logarithmic axes: a $1/v$ cross section is a line with the slope −1/2. For
a spectrum, a linear axis shows better where most of the neutrons are.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 0 | `nplt nplt0` | Output, and an earlier plot tape to continue |
| 1 | `lori(1) istyle(2) size(.30) ipcol(0)` | Landscape or portrait, letter type, letter size, page color |
| 2 | `iplot iwcol factx facty xll yll ww wh wr` | 1 new page, −1 new window on the page, 2 and more: more curves; 99 end |
| 3, 3a | `'title 1'`, `'title 2'` | Titles |
| 4 | `itype(4) jtype igrid(2) ileg xtag ytag` | Axes: 1 linear-linear, 2 linear-log, 3 log-linear, 4 log-log; grid; legend |
| 5 to 7a | axis limits and labels | `/` for automatic |
| 8 | `iverf nin mat mf mt temper nth ntp nkh` | Data to plot: ENDF version (0: points from the input), tape, section, temperature, index numbers |
| 9 | `icon isym idash iccol ithick ishade` | Line, symbol, dash, color, width, shade |
| 10, 10a | legend or tag | |
| 11 | 3-D view | Position of the eye and size of the box |
| 12, 13 | points | If `iverf`=0 |

A negative `itype` makes a 3-D plot.

```{literalinclude} ../../examples/b10-plotr/input
:language: text
:lines: 17-65
```

In text, `<` and `>` change between capital and small letters, and `#` starts other commands. So
`'<b>-10'` prints "B-10".

## Limits

* A 3-D plot of a group-to-group matrix has only the frame. NJOY2016 does the same.
* The number of points on a plot has a limit, so PLOTR makes a large curve thinner.
