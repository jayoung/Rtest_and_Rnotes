ggplot_tips_and_tricks
================
Janet Young

2026-12-04

# Goal

A place to collect various ggplot tips and tricks

xxxx maybe I should move the stuff in the `notes/ggplot_notes/` folder
here

``` r
## the above is a good chunk header for chunks that load libraries
knitr::opts_chunk$set(echo = TRUE)
library(tidyverse)
library(patchwork)
library(here)
library(janitor)
library(kableExtra)

library(ggExtra)  ## for ggMarginal
library(shadowtext)
library(ggtext)
library(ggbreak) 

library(palmerpenguins)

library(gginnards) ## to peer inside ggplot objects and manipulate them

### for my_ggMarginal:
source(here("useful_functions/other_functions.R"))
```

# Public ggplot2 resources

[ggplot2 gallery](https://www.r-graph-gallery.com/ggplot2-package.html)

[ggplot2 extensions
gallery](https://exts.ggplot2.tidyverse.org/gallery/) - shows various
packages that extend ggplot. Examples (but there are many many more):

- `patchwork` and `cowplot` to combine plots
- `gganimate`
- `ggstatsplot` (and `ggsignif`) to add results of statistical tests,
- `gggenomes` and `gggenes`

A ggplot
[tutorial](https://rgup.gitlab.io/research_cycle/02_ggplot.html)

[Demos](https://www.datanovia.com/en/lessons/combine-multiple-ggplots-into-a-figure/#google_vignette)
of how to combine \>1 plot into a figure. Packages:

- `gridExtra::grid.arrange()`
- `cowplot::plot_grid()`
- `patchwork::plot_layout()`
- `ggpubr::ggarrange()`

# ggplot2 version notes

ggplot2 version 4.0.0 is a big change, and may break some things in
other packages. See notes from the Bioconductor team
[here](https://blog.bioconductor.org/posts/2025-07-07-ggplot2-update/).

I am using it now - might break some old code, but so far, so good.

Here’s how I can install a particular archive version of a package once
I identify the URL on CRAN:

``` r
# ### revert back to ggplot 3.5.2 - this is from 2025-04-09 
# ## version 4.0.0 is
# packageurl <- "http://cran.r-project.org/src/contrib/Archive/ggplot2/ggplot2_3.5.2.tar.gz"
# install.packages(packageurl, repos=NULL, type="source")

### revert back to GGally 2.2.1 (2024-02-14). Newer versions need ggplot2 version 4.4.0
# # GGally_2.2.0.tar.gz
# packageurl <- "http://cran.r-project.org/src/contrib/Archive/GGally/GGally_2.2.1.tar.gz"
# install.packages(packageurl, repos=NULL, type="source")
```

# ggplot tips and tricks

## Example datasets for this script

Get a couple of example datasets - show the first few rows of each

### iris_tbl

(clean up the built-in iris dataset a bit)

``` r
iris_tbl <- iris |> 
    as_tibble() |> 
    clean_names()
```

`iris_tbl` has 150 rows and 5 columns

``` r
iris_tbl |> 
    slice_head(n=3) |> 
    kable(caption="iris_tbl") |> 
    kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">

<caption>

iris_tbl
</caption>

<thead>

<tr>

<th style="text-align:right;">

sepal_length
</th>

<th style="text-align:right;">

sepal_width
</th>

<th style="text-align:right;">

petal_length
</th>

<th style="text-align:right;">

petal_width
</th>

<th style="text-align:left;">

species
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:right;">

5.1
</td>

<td style="text-align:right;">

3.5
</td>

<td style="text-align:right;">

1.4
</td>

<td style="text-align:right;">

0.2
</td>

<td style="text-align:left;">

setosa
</td>

</tr>

<tr>

<td style="text-align:right;">

4.9
</td>

<td style="text-align:right;">

3.0
</td>

<td style="text-align:right;">

1.4
</td>

<td style="text-align:right;">

0.2
</td>

<td style="text-align:left;">

setosa
</td>

</tr>

<tr>

<td style="text-align:right;">

4.7
</td>

<td style="text-align:right;">

3.2
</td>

<td style="text-align:right;">

1.3
</td>

<td style="text-align:right;">

0.2
</td>

<td style="text-align:left;">

setosa
</td>

</tr>

</tbody>

</table>

### penguins

`penguins` has 344 rows and 8 columns

``` r
penguins |> 
    slice_head(n=3) |> 
    kable(caption="penguins") |> 
    kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">

<caption>

penguins
</caption>

<thead>

<tr>

<th style="text-align:left;">

species
</th>

<th style="text-align:left;">

island
</th>

<th style="text-align:right;">

bill_length_mm
</th>

<th style="text-align:right;">

bill_depth_mm
</th>

<th style="text-align:right;">

flipper_length_mm
</th>

<th style="text-align:right;">

body_mass_g
</th>

<th style="text-align:left;">

sex
</th>

<th style="text-align:right;">

year
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

Adelie
</td>

<td style="text-align:left;">

Torgersen
</td>

<td style="text-align:right;">

39.1
</td>

<td style="text-align:right;">

18.7
</td>

<td style="text-align:right;">

181
</td>

<td style="text-align:right;">

3750
</td>

<td style="text-align:left;">

male
</td>

<td style="text-align:right;">

2007
</td>

</tr>

<tr>

<td style="text-align:left;">

Adelie
</td>

<td style="text-align:left;">

Torgersen
</td>

<td style="text-align:right;">

39.5
</td>

<td style="text-align:right;">

17.4
</td>

<td style="text-align:right;">

186
</td>

<td style="text-align:right;">

3800
</td>

<td style="text-align:left;">

female
</td>

<td style="text-align:right;">

2007
</td>

</tr>

<tr>

<td style="text-align:left;">

Adelie
</td>

<td style="text-align:left;">

Torgersen
</td>

<td style="text-align:right;">

40.3
</td>

<td style="text-align:right;">

18.0
</td>

<td style="text-align:right;">

195
</td>

<td style="text-align:right;">

3250
</td>

<td style="text-align:left;">

female
</td>

<td style="text-align:right;">

2007
</td>

</tr>

</tbody>

</table>

## Using color names in a column literally

Use `scale_color_identity()` if colors are specified by name in a
column. Note that by default `guide="none"` for `scale_color_identity()`
(could add `guide=guide_legend()` but that would just show the color
names, which makes no sense)

``` r
p1 <- iris_tbl |> 
    ggplot(aes(x=sepal_length, y=petal_length, color=species)) +
    geom_point() + 
    theme_classic() +
    labs(title="Color points by species")

p2 <- iris_tbl |> 
    mutate(species_color=case_when(
        species=="versicolor" ~ "orange",
        TRUE ~ "darkgray"
    )) |> 
    ggplot(aes(x=sepal_length, y=petal_length, color=species_color)) +
    geom_point() + 
    theme_classic() +
    scale_color_identity() +
    labs(title="Color to highlight versicolor")

p1 + p2
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

## Using a subset of the data within a layer

Syntax is unintuitive.

Here I overlay the species==setosa points in orange:

``` r
p1 <- iris_tbl |> 
    ggplot(aes(x=sepal_length, y=petal_length)) +
    ## all data points:
    geom_point(color="gray") + 
    geom_point(data= ~ subset(.x, species=="setosa"),
               color="orange") +
    theme_classic() +
    labs(title="Color points by species")

p1 
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-6-1.png)<!-- -->

## Add labels to a plot that are closer to the data

The `directlabels` package looks nice - can put labels directly on the
plot instead of in the legend, like this:

``` r
iris_tbl |> 
    ggplot(aes(x=sepal_length, y=petal_length, 
               label=species,
               color=species)) +
    geom_point() + 
    directlabels::geom_dl(method = "smart.grid") +
    theme_classic() +
    labs(title="Color points by species") +
    theme(legend.position = "none")
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-7-1.png)<!-- -->

## Adding individual data points to grouped/filled boxplots and getting them aligned

The trick is that we need to ‘dodge’ the points, using
`geom_point(position=position_jitterdodge())` (or we could have used
`position_dodge` if we don’t want the jitter)

``` r
iris_plus_groups <- iris_tbl |> 
    as_tibble() |> 
    mutate(group = sample(1:2, size=nrow(iris_tbl), replace=TRUE)) |> 
    mutate(group=paste0("group_", group)) 

iris_plus_groups |> 
    ggplot(aes(x=species, y=sepal_length, color=group)) +
    geom_boxplot() +
    geom_point(position=position_jitterdodge(jitter.width = 0.12)) +
    theme_classic()
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-8-1.png)<!-- -->

If there’s an empty group, widths and spacing get weird (see left plot
below), so we do
`geom_boxplot(position = position_dodge(preserve = "single"))` (see
right plot below).

``` r
p1 <- iris_plus_groups |> 
    filter( ! (species=="versicolor" & group=="group_2")  ) |> 
    ggplot(aes(x=species, y=sepal_length, color=group)) +
    geom_boxplot() +
    theme_classic()
p2 <- iris_plus_groups |> 
    filter( ! (species=="versicolor" & group=="group_2")  ) |> 
    ggplot(aes(x=species, y=sepal_length, color=group)) +
    geom_boxplot(position = position_dodge(preserve = "single")) +
    theme_classic()
(p1 + p2) +
    plot_layout(guides="collect")
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

The `position_dodge2` function gives ALMOST the same outputas
`position_dodge`, but the alignment of the ‘versicolor’ box is
different:

``` r
iris_plus_groups |> 
    filter( ! (species=="versicolor" & group=="group_2")  ) |> 
    ggplot(aes(x=species, y=sepal_length, color=group)) +
    geom_boxplot(position = position_dodge2(preserve = "single")) +
    theme_classic()
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

To ALSO add geom_point and keep them lined up is tricky! This might be
fixed in newer versions of ggplot2 - there are a few related bug
reports. In the meantime this is a workaround (given
[here](https://github.com/tidyverse/ggplot2/issues/2712)) - we have to
use `position_dodge2` for the boxplots and `position_jitterdodge` for
the points:

``` r
iris_plus_groups |> 
    filter( ! (species=="versicolor" & group=="group_2")  ) |> 
    ggplot(aes(x=species, y=sepal_length, color=group)) + 
    geom_boxplot(position = position_dodge2(0.75, preserve = 'single')) +
    geom_point(position = position_jitterdodge(dodge.width=0.75, jitter.width=0.15))+
    theme_classic()
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-11-1.png)<!-- -->

## Violin plots

### Things I usually do on violin plots

Add median dots:

    + stat_summary(fun = "median", geom = "point",
    position=position_dodge(width=0.9),
    show.legend = FALSE)  

Rotate x axis labels:

`+ theme(axis.text.x = element_text(angle = 90, hjust = 0.5, vjust = 0.5))`

``` r
penguins |>
    filter(!is.na(flipper_length_mm)) |> 
    ggplot(aes(x=species, y=flipper_length_mm, fill=species)) +
    geom_violin(scale = "width") + 
    stat_summary(fun = "median", geom = "point",
                 ## position_dodge(width=0.9) will help median dots line up especially if each x axis value contains subgroups
                 position=position_dodge(width=0.9),
                 show.legend = FALSE)  +
    theme_classic() +
    labs(x="") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    guides(fill="none")
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-12-1.png)<!-- -->

Note: I sometimes have trouble getting the statistical summary (median
dot) to line up correctly if I’ve got subgroupings for the violins. The
trick to put `position=position_dodge(width=0.9)` in the stat_summary
call.

## Annotating plots - `annotate()` versus `geom_text()`

`annotate()` is better than `geom_text()` for some uses.

Demo based on
[rfortherestofus](https://rfortherestofus.com/2023/10/annotate-vs-geoms)

- use geom_text if the data itself should drive text labels
- use annotate if you’re manually adding labels

Example where annotate is better

``` r
scatterplot <- palmerpenguins::penguins |> 
    select(bill_length_mm, flipper_length_mm, species) |> 
    drop_na()|> 
    ggplot(aes(bill_length_mm, flipper_length_mm, col = species)) +
    geom_point(size = 2.5) +
    labs(
        x = 'Bill length (in mm)',
        y = 'Flipper length (in mm)',
        col = 'species',
        title = 'Measurements of different Penguin species'
    ) +
    theme_minimal(base_size = 16) +
    theme(legend.position = 'top')
```

Here we use `geom_text()` and it looks bad, because it is still drawing
stuff (color) from the data passed in, and that’s not what we want

``` r
scatterplot +
    geom_text(
        x = 35,
        y = 217.5,
        label = 'Important penguins',
        fontface = 'bold', # makes text bold
        size = 4.5 # font size
    )
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-14-1.png)<!-- -->

Here we use `annotate()` instead and it ignores the data

``` r
scatterplot +
    annotate(
        'text',
        x = 35,
        y = 217.5,
        label = 'Important penguins',
        fontface = 'bold', 
        size = 4.5
    )
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-15-1.png)<!-- -->
Even better, we can use `I()` to get coordinates relative to the plot
space rather than relative to the data, for example if we always want to
put an annotation in the top-left corner, regardless of the range of the
data:

(this was a tip from [Evangeline ‘Gina’
Reynolds](https://www.linkedin.com/feed/update/urn:li:share:7427856249284919296/)
via R for the Rest of Us)

``` r
scatterplot +
    annotate(
        'text',
        x = I(0), hjust=0,
        y = I(1), vjust=1,
        label = 'Important penguins',
        fontface = 'bold', 
        size = 4.5
    )
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-16-1.png)<!-- -->

## Explore `shadowtext` package

Demo from
[rfortherestofus](https://rfortherestofus.com/2024/05/shadowtext-ggplot)

Mostly I don’t like the way shadowtext looks, but it could be really
useful if we’re putting words over the top of some other dense data,
e.g. words on top of a map benefit from a white shadow

``` r
### revert back to shadowtext 0.1.4 (2024-07-18). Newer versions need ggplot2 version 4.4.0
# packageurl <- "https://cran.r-project.org/src/contrib/Archive/shadowtext/shadowtext_0.1.4.tar.gz"
# install.packages(packageurl, repos=NULL, type="source")
```

``` r
### to install missing fonts:
# library(showtext) # For fonts
# font_add_google("Source Sans Pro") ## downloads and installs a font, except I don't think it necessarily makes the font available always?  maybe I need to restart the computer before I can use it?
# grep("Source", system_fonts()$name, value=TRUE)
# grep("Times", system_fonts()$name, value=TRUE)
# grep("Arial", system_fonts()$name, value=TRUE)
```

``` r
## define labelling info
species_labels_tib <- tibble(
    species = c('Adelie', 'Gentoo', 'Chinstrap'),
    x = c(35, 43, 53),
    y = c(210, 229, 178)
)
```

We can use geom_shadowtext() pretty much the same as we’d use
geom_label, using bg.color to tell it the color of the shadow.

``` r
## the plot
penguins |> 
    drop_na() |>
    ggplot(
        aes(bill_length_mm, flipper_length_mm, fill = species)
    ) +
    geom_point(shape = 21, size = 2) +
    geom_shadowtext(
        data = species_labels_tib,
        aes(x, y, col = species, label = species),
        size = 6,
        fontface = 'bold',
        family = 'ArialMT',
        bg.color = 'grey10',
    )  +
    theme_minimal(base_size = 16, base_family = 'ArialMT') +
    theme(legend.position = 'none')
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-20-1.png)<!-- -->

## Wrapping text over \>1 line in ggplot

`str_wrap()` - you have to figure out width manually, which can be
tedious

``` r
penguins |> 
    count(island) |>
    ggplot(aes(x=island, y=n)) +
    geom_col() +
    labs(title="a short title",
         subtitle=str_wrap("a really long title. kasjdhf ;isjdghf khg kajsxdhf khg alsidgf kjhg ljhags dfj hgkjahsdgfkjhg a  ljhsdgf ljhglsdjhfg", width=50))
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-21-1.png)<!-- -->

Instead use `ggtext` package - the element_textbox_simple will
automatically wrap text to fit whatever space is available.

``` r
penguins |> 
    count(island) |>
    ggplot(aes(x=island, y=n)) +
    geom_col() +
    labs(title="a short title",
         subtitle="a really long title. kasjdhf ;isjdghf khg kajsdhf khg alsidgf kjhg ljhags dfj hgkjahsdgfkjhg a  ljhsdgf ljhglsdjhfg") +
    theme(plot.subtitle = element_textbox_simple())
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-22-1.png)<!-- -->

Maybe we need to wrap facet labels - we can use the label_wrap_gen
function

``` r
theme_set(theme_bw(16))
df <- data.frame(measurement = rnorm(20,mean=30), 
                 group = c(rep('A really long group variable name that needs to be wrapped',10),
                           rep('group1',10)), 
                 sex = c(rep(c('M','F'),10)))

df |>
    ggplot(aes(sex, measurement, color = sex)) +
    geom_boxplot() +
    facet_wrap(~group, labeller = label_wrap_gen(width=24))+
    theme(legend.position="none")
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-23-1.png)<!-- -->

Wrapping text in axis labels - probably used str_wrap on the data
itself:

``` r
df <- data.frame(x= c(5,10,20),
                 y= c("long category name 1 blahds f ihbxvouhga b isdgfao g oasdf",
                     "long category name 2 askdjfhgv ub fuiuhba  ygfisdhfv dhg",
                     "long category name 3 adjbv  hfuy  auysdfgvr"))

df |>
    mutate(y_wrap=str_wrap(y, width=25)) |>
    ggplot(aes(x=x, y=y_wrap)) +
    geom_point() +
    theme_classic() +
    labs(y="", 
         title="use str_wrap for y axis labels")
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-24-1.png)<!-- -->

## Use a secondary y-axis

This code uses a secondary y axis trick from the [R graph
gallery](https://r-graph-gallery.com/line-chart-dual-Y-axis-ggplot2.html)

``` r
# Build dummy data
data_secondY <- data.frame(
    day = as.Date("2019-01-01") + 0:99,
    temperature = runif(100) + seq(1,100)^2.5 / 10000,
    price = runif(100) + seq(100,1)^1.5 / 10
)

# Value used to transform the data
coeff <- 10

data_secondY |> 
    ggplot(aes(x=day)) +
    geom_line( aes(y=temperature)) + 
    geom_line( aes(y=price / coeff), color="red") + # Divide by 10 to get the same range than the temperature
    scale_y_continuous(
        # name = "temperature",  # could also relabel first axis
        # Add a second axis and specify its features
        sec.axis = sec_axis(~.*coeff, name="price")
    ) +
    theme_classic() +
    theme( axis.line.y.right = element_line(color = "red"),
           axis.ticks.y.right = element_line(color = "red"),
           axis.text.y.right = element_text(color = "red"),
           axis.title.y.right = element_text(color = "red")  )
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-25-1.png)<!-- -->

## Discontinuous axes using `ggbreak` package

`ggbreak` package
[vignette](https://cran.r-project.org/web/packages/ggbreak/vignettes/ggbreak.html)

there is a blank plot below, as well as the intended plots, but it
doesn’t appear when you knit to html or github_document

``` r
set.seed(2019-01-19)
d <- data.frame(x = 1:20,
                y = c(rnorm(5) + 4, rnorm(5) + 20, rnorm(5) + 5, rnorm(5) + 22)
)

p1 <- ggplot(d, aes(y, x)) + 
    geom_col(orientation="y") +
    theme_minimal() +
    labs(title="ordinary x-axis")
p2 <- p1 + 
    scale_x_break(c(7, 17)) + # from ggbreak
    labs(title="broken x-axis")


p1 + p2
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-26-1.png)<!-- -->

## Add marginal density plots

We use [`ggExtra::ggMarginal`](https://github.com/daattali/ggExtra) to
add marginal density plots.

We do it a slightly weird way because it’s a ggExtraPlot object not a
regular ggplot object - see [this
note](https://github.com/daattali/ggExtra?tab=readme-ov-file#using-ggmarginal-in-r-notebooks-or-rmarkdown)

``` r
## first make a basic plot
p1 <- penguins |> 
    drop_na() |>
    ggplot(
        aes(bill_length_mm, flipper_length_mm, color = species)
    ) +
    geom_point(size = 1) +
    theme_classic() + 
    ## legend needs to be at bottom (or left) so it doesn't push the density plot away from the main plot
    theme(legend.position="bottom") 

## then use ggMarginal
p1a <- ggMarginal(p1, type="density", groupColour = TRUE)
```

``` r
p1a
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-28-1.png)<!-- -->

If we want to use patchwork to combine \>1 ggMarginal plot, we need to
use the `wrap_elements()` function:

``` r
patchwork::wrap_elements(p1a) + patchwork::wrap_elements(p1a)
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-29-1.png)<!-- -->

[A known issue with
ggMarginal](https://github.com/daattali/ggExtra/issues/128) - it doesn’t
respect coord_cartesian settings on the main plot:

``` r
p1b <- p1 +
    coord_cartesian(xlim=c(0,60)) 
p1b <- ggMarginal(p1b, type="density", groupColour = TRUE)
```

``` r
p1b
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-31-1.png)<!-- -->

A workaround is to use `xlim` rather than coord_cartesian. The downside
of that is that it actually REMOVES data outside the specified range, so
the density plots are not accurate.

``` r
p1b <- p1 +
    xlim(c(0,60))
p1b <- ggMarginal(p1b, type="density", groupColour = TRUE)
```

``` r
p1b
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-33-1.png)<!-- -->

We can also do it in basic ggplot (including changing the axis limits).
I made a function to do that - it’s called `my_ggMarginal()` and is in
`useful_functions/other_functions.R`

Show that function:

``` r
print(my_ggMarginal)
```

    ## function (df, x_var = NULL, y_var = NULL, color_var = NULL, my_xlim = NULL, 
    ##     my_ylim = NULL, my_color_scheme = NULL, my_title = NULL, 
    ##     my_subtitle = NULL, combine_plots = TRUE, ...) 
    ## {
    ##     if (is.null(x_var) | is.null(y_var)) {
    ##         stop("\n\nYou must supply x_var and y_var\n\n")
    ##     }
    ##     if (!x_var %in% colnames(df)) {
    ##         stop("\n\nYour x variable name ", x_var, " is not in the data frame you supplied\n\n")
    ##     }
    ##     if (!y_var %in% colnames(df)) {
    ##         stop("\n\nYour y variable name ", y_var, " is not in the data frame you supplied\n\n")
    ##     }
    ##     if (!color_var %in% colnames(df)) {
    ##         stop("\n\nYour colors variable name ", color_var, " is not in the data frame you supplied\n\n")
    ##     }
    ##     if (is.null(color_var)) {
    ##         p1 <- ggplot(df, aes(x = .data[[x_var]], y = .data[[y_var]]))
    ##         dens_x <- ggplot(df, aes(x = .data[[x_var]]))
    ##         dens_y <- ggplot(df, aes(y = .data[[y_var]]))
    ##     }
    ##     else {
    ##         p1 <- ggplot(df, aes(x = .data[[x_var]], y = .data[[y_var]], 
    ##             color = .data[[color_var]]))
    ##         dens_x <- ggplot(df, aes(x = .data[[x_var]], color = .data[[color_var]], 
    ##             fill = .data[[color_var]]))
    ##         dens_y <- ggplot(df, aes(y = .data[[y_var]], color = .data[[color_var]], 
    ##             fill = .data[[color_var]]))
    ##     }
    ##     p1 <- p1 + geom_point(...) + theme_classic()
    ##     dens_x <- dens_x + geom_density(show.legend = FALSE, alpha = 0.3) + 
    ##         theme_void()
    ##     dens_y <- dens_y + geom_density(show.legend = FALSE, alpha = 0.3) + 
    ##         theme_void()
    ##     if (!is.null(my_xlim) & !is.null(my_ylim)) {
    ##         p1 <- p1 + coord_cartesian(xlim = my_xlim, ylim = my_ylim)
    ##     }
    ##     if (!is.null(my_xlim)) {
    ##         if (is.null(my_ylim)) {
    ##             p1 <- p1 + coord_cartesian(xlim = my_xlim)
    ##         }
    ##         dens_x <- dens_x + coord_cartesian(xlim = my_xlim)
    ##     }
    ##     if (!is.null(my_ylim)) {
    ##         if (is.null(my_xlim)) {
    ##             p1 <- p1 + coord_cartesian(ylim = my_ylim)
    ##         }
    ##         dens_y <- dens_y + coord_cartesian(ylim = my_ylim)
    ##     }
    ##     if (!is.null(my_color_scheme)) {
    ##         p1 <- p1 + scale_color_manual(values = my_color_scheme)
    ##         dens_x <- dens_x + scale_color_manual(values = my_color_scheme)
    ##         dens_y <- dens_y + scale_color_manual(values = my_color_scheme)
    ##     }
    ##     if (!is.null(my_title)) {
    ##         dens_x <- dens_x + labs(title = my_title)
    ##     }
    ##     if (!is.null(my_subtitle)) {
    ##         dens_x <- dens_x + labs(subtitle = my_subtitle)
    ##     }
    ##     if (!combine_plots) {
    ##         return(list(main_plot = p1, dens_x = dens_x, dens_y = dens_y))
    ##     }
    ##     all_plots <- (dens_x + plot_spacer() + p1 + dens_y) + plot_layout(ncol = 2, 
    ##         nrow = 2, widths = c(6, 1), heights = c(1, 6), guides = "collect")
    ##     return(all_plots)
    ## }

``` r
my_penguin_colors <- c(Adelie="orange",
                       Gentoo="purple",
                       Chinstrap="forestgreen")
penguins |>  
    drop_na() |> 
    my_ggMarginal(x_var="bill_length_mm",
                  y_var="flipper_length_mm", color_var="species",
                  my_xlim=c(0,60), my_ylim=c(160,240),
                  my_color_scheme=my_penguin_colors,
                  my_title="penguins",
                  my_subtitle = "by species")
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-35-1.png)<!-- -->

If we want to show \>1 of those plots together (from `my_ggMarginal`),
we need a special function. First we add the `combine_plots = FALSE`
option when we run `my_ggMarginal()`.

Then we combine plots into a list, and feed that to
`combine_myGGmarginal_plots`:

``` r
p1 <- penguins |>  
    drop_na() |> 
    my_ggMarginal(x_var="bill_length_mm",
                  y_var="flipper_length_mm", 
                  color_var="species",
                  my_xlim=c(0,60), my_ylim=c(160,240),
                  my_color_scheme=my_penguin_colors,
                  my_title="penguins",
                  my_subtitle = "by species", 
                  combine_plots = FALSE)

combine_myGGmarginal_plots(list(p1,p1))
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-36-1.png)<!-- -->

`geom_rug()` is an alternative way to show the marginal distributions:

``` r
p1 +
    geom_rug(alpha=.2,
             length = unit(0.1, "inches")) 
```

    ## NULL

``` r
## default length is unit(0.03, "npc"), i.e. 0.03* the plot dimensions (so the x and y axis rugs might be different lengths, unless we control that)
```

## Getting calculated information (stat) from plot objects

Learning from [this blog
post](https://blog.msbstats.info/posts/2025-09-16-exploring-ggplot2/),
“Exploring {ggplot2}’s Geoms and Stats”.

Many geoms do some calculations before plotting. Sometimes we want to
access the results of those calculations.

Example:

First we make a histogram.

``` r
p1 <- ggplot(mpg, aes(hwy)) +
    geom_histogram(bins = 10, color = "black") +
    theme_classic()
p1
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-38-1.png)<!-- -->

Maybe we want to look at the counts, or the x-axis bin boundaries - we
can use `layer_data()`

``` r
# i is which layer to look at
layer_data(p1, i = 1) |> 
    kable(digits=2) |> 
    kable_styling(full_width = FALSE)
```

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">

<thead>

<tr>

<th style="text-align:right;">

count
</th>

<th style="text-align:right;">

x
</th>

<th style="text-align:right;">

xmin
</th>

<th style="text-align:right;">

xmax
</th>

<th style="text-align:right;">

density
</th>

<th style="text-align:right;">

ncount
</th>

<th style="text-align:right;">

ndensity
</th>

<th style="text-align:left;">

flipped_aes
</th>

<th style="text-align:left;">

PANEL
</th>

<th style="text-align:right;">

group
</th>

<th style="text-align:right;">

y
</th>

<th style="text-align:right;">

ymin
</th>

<th style="text-align:right;">

ymax
</th>

<th style="text-align:left;">

colour
</th>

<th style="text-align:left;">

fill
</th>

<th style="text-align:right;">

linewidth
</th>

<th style="text-align:right;">

linetype
</th>

<th style="text-align:left;">

alpha
</th>

<th style="text-align:right;">

width
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:right;">

5
</td>

<td style="text-align:right;">

12.00
</td>

<td style="text-align:right;">

10.22
</td>

<td style="text-align:right;">

13.78
</td>

<td style="text-align:right;">

0.01
</td>

<td style="text-align:right;">

0.07
</td>

<td style="text-align:right;">

0.07
</td>

<td style="text-align:left;">

FALSE
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:right;">

-1
</td>

<td style="text-align:right;">

5
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

5
</td>

<td style="text-align:left;">

black
</td>

<td style="text-align:left;">

\#595959FF
</td>

<td style="text-align:right;">

0.5
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:left;">

NA
</td>

<td style="text-align:right;">

0.9
</td>

</tr>

<tr>

<td style="text-align:right;">

50
</td>

<td style="text-align:right;">

15.56
</td>

<td style="text-align:right;">

13.78
</td>

<td style="text-align:right;">

17.33
</td>

<td style="text-align:right;">

0.06
</td>

<td style="text-align:right;">

0.74
</td>

<td style="text-align:right;">

0.74
</td>

<td style="text-align:left;">

FALSE
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:right;">

-1
</td>

<td style="text-align:right;">

50
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

50
</td>

<td style="text-align:left;">

black
</td>

<td style="text-align:left;">

\#595959FF
</td>

<td style="text-align:right;">

0.5
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:left;">

NA
</td>

<td style="text-align:right;">

0.9
</td>

</tr>

<tr>

<td style="text-align:right;">

34
</td>

<td style="text-align:right;">

19.11
</td>

<td style="text-align:right;">

17.33
</td>

<td style="text-align:right;">

20.89
</td>

<td style="text-align:right;">

0.04
</td>

<td style="text-align:right;">

0.50
</td>

<td style="text-align:right;">

0.50
</td>

<td style="text-align:left;">

FALSE
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:right;">

-1
</td>

<td style="text-align:right;">

34
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

34
</td>

<td style="text-align:left;">

black
</td>

<td style="text-align:left;">

\#595959FF
</td>

<td style="text-align:right;">

0.5
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:left;">

NA
</td>

<td style="text-align:right;">

0.9
</td>

</tr>

<tr>

<td style="text-align:right;">

29
</td>

<td style="text-align:right;">

22.67
</td>

<td style="text-align:right;">

20.89
</td>

<td style="text-align:right;">

24.44
</td>

<td style="text-align:right;">

0.03
</td>

<td style="text-align:right;">

0.43
</td>

<td style="text-align:right;">

0.43
</td>

<td style="text-align:left;">

FALSE
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:right;">

-1
</td>

<td style="text-align:right;">

29
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

29
</td>

<td style="text-align:left;">

black
</td>

<td style="text-align:left;">

\#595959FF
</td>

<td style="text-align:right;">

0.5
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:left;">

NA
</td>

<td style="text-align:right;">

0.9
</td>

</tr>

<tr>

<td style="text-align:right;">

68
</td>

<td style="text-align:right;">

26.22
</td>

<td style="text-align:right;">

24.44
</td>

<td style="text-align:right;">

28.00
</td>

<td style="text-align:right;">

0.08
</td>

<td style="text-align:right;">

1.00
</td>

<td style="text-align:right;">

1.00
</td>

<td style="text-align:left;">

FALSE
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:right;">

-1
</td>

<td style="text-align:right;">

68
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

68
</td>

<td style="text-align:left;">

black
</td>

<td style="text-align:left;">

\#595959FF
</td>

<td style="text-align:right;">

0.5
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:left;">

NA
</td>

<td style="text-align:right;">

0.9
</td>

</tr>

<tr>

<td style="text-align:right;">

33
</td>

<td style="text-align:right;">

29.78
</td>

<td style="text-align:right;">

28.00
</td>

<td style="text-align:right;">

31.56
</td>

<td style="text-align:right;">

0.04
</td>

<td style="text-align:right;">

0.49
</td>

<td style="text-align:right;">

0.49
</td>

<td style="text-align:left;">

FALSE
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:right;">

-1
</td>

<td style="text-align:right;">

33
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

33
</td>

<td style="text-align:left;">

black
</td>

<td style="text-align:left;">

\#595959FF
</td>

<td style="text-align:right;">

0.5
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:left;">

NA
</td>

<td style="text-align:right;">

0.9
</td>

</tr>

<tr>

<td style="text-align:right;">

9
</td>

<td style="text-align:right;">

33.33
</td>

<td style="text-align:right;">

31.56
</td>

<td style="text-align:right;">

35.11
</td>

<td style="text-align:right;">

0.01
</td>

<td style="text-align:right;">

0.13
</td>

<td style="text-align:right;">

0.13
</td>

<td style="text-align:left;">

FALSE
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:right;">

-1
</td>

<td style="text-align:right;">

9
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

9
</td>

<td style="text-align:left;">

black
</td>

<td style="text-align:left;">

\#595959FF
</td>

<td style="text-align:right;">

0.5
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:left;">

NA
</td>

<td style="text-align:right;">

0.9
</td>

</tr>

<tr>

<td style="text-align:right;">

3
</td>

<td style="text-align:right;">

36.89
</td>

<td style="text-align:right;">

35.11
</td>

<td style="text-align:right;">

38.67
</td>

<td style="text-align:right;">

0.00
</td>

<td style="text-align:right;">

0.04
</td>

<td style="text-align:right;">

0.04
</td>

<td style="text-align:left;">

FALSE
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:right;">

-1
</td>

<td style="text-align:right;">

3
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

3
</td>

<td style="text-align:left;">

black
</td>

<td style="text-align:left;">

\#595959FF
</td>

<td style="text-align:right;">

0.5
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:left;">

NA
</td>

<td style="text-align:right;">

0.9
</td>

</tr>

<tr>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

40.44
</td>

<td style="text-align:right;">

38.67
</td>

<td style="text-align:right;">

42.22
</td>

<td style="text-align:right;">

0.00
</td>

<td style="text-align:right;">

0.01
</td>

<td style="text-align:right;">

0.01
</td>

<td style="text-align:left;">

FALSE
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:right;">

-1
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:left;">

black
</td>

<td style="text-align:left;">

\#595959FF
</td>

<td style="text-align:right;">

0.5
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:left;">

NA
</td>

<td style="text-align:right;">

0.9
</td>

</tr>

<tr>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

44.00
</td>

<td style="text-align:right;">

42.22
</td>

<td style="text-align:right;">

45.78
</td>

<td style="text-align:right;">

0.00
</td>

<td style="text-align:right;">

0.03
</td>

<td style="text-align:right;">

0.03
</td>

<td style="text-align:left;">

FALSE
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:right;">

-1
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:left;">

black
</td>

<td style="text-align:left;">

\#595959FF
</td>

<td style="text-align:right;">

0.5
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:left;">

NA
</td>

<td style="text-align:right;">

0.9
</td>

</tr>

</tbody>

</table>

Make a slightly more complex plot example

``` r
p2 <- ggplot(mpg, aes(x=hwy, y=cty)) +
    geom_point(size=0.25) +
    geom_smooth(color="darkred", lty=2, method="loess", formula=y~x) +
    theme_classic()
p2
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-40-1.png)<!-- -->

`summary()` on a ggplot object:

- above the dashed line it shows the data used
- below the dashed line it shows each layer (separated by a space)

``` r
summary(p2)
```

    ## data: manufacturer, model, displ, year, cyl, trans, drv, cty, hwy, fl,
    ##   class [234x11]
    ## mapping:  x = ~hwy, y = ~cty
    ## faceting:  <empty> 
    ## -----------------------------------
    ## geom_point: na.rm = FALSE
    ## stat_identity: na.rm = FALSE
    ## position_identity 
    ## 
    ## geom_smooth: na.rm = FALSE, orientation = NA, se = TRUE
    ## stat_smooth: na.rm = FALSE, orientation = NA, se = TRUE, method = loess, formula = y ~ x
    ## position_identity

This helps us see what each layer is:

``` r
summary(p2$layers)
```

    ##             Length Class         Mode       
    ## geom_point  17     LayerInstance environment
    ## geom_smooth 17     LayerInstance environment

The [`gginnnards`
package](https://cran.rstudio.com/web/packages/gginnards/vignettes/user-guide-2.html)
might be useful. Here’s [another help
page](https://docs.r4photobiology.info/gginnards/) for gginnards.

This [ggplot2
resource](https://ggplot2-book.org/internals#sec-ggplotbuild) might also
help.

gginnnards allows us to delete all layers matching a certain geom, or by
their index

``` r
p2a <- delete_layers(p2, "GeomPoint") +
    labs(subtitle="delete GeomPoint layer")
p2b <- delete_layers(p2, idx=2)+
    labs(subtitle="delete layer 2")

p2a + p2b
```

![](ggplot_tips_and_tricks_files/figure-gfm/unnamed-chunk-43-1.png)<!-- -->

# Random test code that should go elsewhere

``` r
df <- data.frame(id = 1:3, x = c("x", "x y z", NA))
df
```

    ##   id     x
    ## 1  1     x
    ## 2  2 x y z
    ## 3  3  <NA>

``` r
df |> tidyr::separate_longer_delim(x, delim = " ")
```

    ##   id    x
    ## 1  1    x
    ## 2  2    x
    ## 3  2    y
    ## 4  2    z
    ## 5  3 <NA>

# Finished

``` r
sessionInfo()
```

    ## R version 4.6.1 (2026-06-24)
    ## Platform: aarch64-apple-darwin23
    ## Running under: macOS Golden Gate 27.2.1
    ## 
    ## Matrix products: default
    ## BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: America/Los_Angeles
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ##  [1] gginnards_0.2.0-2    palmerpenguins_0.1.1 ggbreak_0.1.7       
    ##  [4] ggtext_0.2.0         shadowtext_0.1.6     ggExtra_0.11.0      
    ##  [7] kableExtra_1.4.1     janitor_2.2.1        here_1.0.2          
    ## [10] patchwork_1.3.2      lubridate_1.9.5      forcats_1.0.1       
    ## [13] stringr_1.6.0        dplyr_1.2.1          purrr_1.2.2         
    ## [16] readr_2.2.0          tidyr_1.3.2          tibble_3.3.1        
    ## [19] ggplot2_4.0.3        tidyverse_2.0.0     
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] ggiraph_0.9.6           tidyselect_1.2.1        viridisLite_0.4.3      
    ##  [4] farver_2.1.2            S7_0.2.2                fastmap_1.2.0          
    ##  [7] fontquiver_0.2.1        promises_1.5.0          digest_0.6.39          
    ## [10] timechange_0.4.0        mime_0.13               lifecycle_1.0.5        
    ## [13] magrittr_2.0.5          compiler_4.6.1          rlang_1.3.0            
    ## [16] tools_4.6.1             yaml_2.3.12             data.table_1.18.6.1    
    ## [19] knitr_1.51              labeling_0.4.3          htmlwidgets_1.6.4      
    ## [22] xml2_1.6.0              RColorBrewer_1.1-3      aplot_0.3.1            
    ## [25] miniUI_0.1.2            withr_3.0.3             grid_4.6.1             
    ## [28] gdtools_0.5.1           xtable_1.8-8            scales_1.4.0           
    ## [31] MASS_7.3-66             cli_3.6.6               rmarkdown_2.32         
    ## [34] ragg_1.5.2              generics_0.1.4          otel_0.2.0             
    ## [37] rstudioapi_0.19.0       tzdb_0.5.0              directlabels_2026.8.27 
    ## [40] commonmark_2.0.0        splines_4.6.1           ggplotify_0.1.3        
    ## [43] vctrs_0.7.3             yulab.utils_0.2.5       Matrix_1.7-6           
    ## [46] fontBitstreamVera_0.1.1 litedown_0.11           gridGraphics_0.5-1     
    ## [49] hms_1.1.4               systemfonts_1.3.2       glue_1.8.1             
    ## [52] stringi_1.8.9           gtable_0.3.6            later_1.4.8            
    ## [55] pillar_1.11.1           rappdirs_0.3.4          htmltools_0.5.9        
    ## [58] R6_2.6.1                textshaping_1.0.5       rprojroot_2.1.1        
    ## [61] lattice_0.23-1          evaluate_1.0.5          shiny_1.14.0           
    ## [64] markdown_2.0            gridtext_0.1.6          snakecase_0.11.1       
    ## [67] httpuv_1.6.17           fontLiberation_0.1.0    ggfun_0.2.1            
    ## [70] Rcpp_1.1.2              nlme_3.1-171            svglite_2.2.2          
    ## [73] mgcv_1.9-4              xfun_0.60               fs_2.1.0               
    ## [76] pkgconfig_2.0.3
