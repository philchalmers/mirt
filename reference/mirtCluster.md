# Run mirt computations in parallel

Sets up a cluster of processor cores on your computer that functions in
this package will then use automatically to speed up slower
computations. Call this once per session, before running the analysis,
and use `mirtCluster(remove = TRUE)` when you are finished.

## Usage

``` r
mirtCluster(spec, omp_threads, remove = FALSE, use_mirai = TRUE, ...)
```

## Arguments

- spec:

  input that is passed to
  [`parallel::makeCluster()`](https://rdrr.io/r/parallel/makeCluster.html),
  typically the number of cores to use. If no input is given the maximum
  number of available local cores minus 1 will be used. Setting this to
  NULL will skip a new definition (allows `omp_threads` to be used
  independently)

- omp_threads:

  number of OpenMP threads to use for the parts of the estimation that
  are written in C++. Not used when argument input is missing

- remove:

  logical; remove previously defined `mirtCluster()`?

- use_mirai:

  logical; use the `mirai` cluster definition instead of `parallel`?

- ...:

  additional arguments to pass to
  [`parallel::makeCluster`](https://rdrr.io/r/parallel/makeCluster.html)

## Details

The cluster is created with either
[`mirai::make_cluster()`](https://mirai.r-lib.org/reference/make_cluster.html)
(the default) or
[`parallel::makeCluster()`](https://rdrr.io/r/parallel/makeCluster.html).
It is not recommended to define a `mirtCluster` when you are already
running code in parallel in some other way (e.g., within a simulation
study).

## References

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

if (FALSE) { # \dontrun{
if(interactive()){
  # use all available cores
  mirtCluster()
  mirtCluster(remove = TRUE)

  # make 4 cores available for parallel computing
  mirtCluster(4)
  mirtCluster(remove = TRUE)

  # create 3 core architecture in R, and 4 thread architecture with OpenMP
  mirtCluster(spec = 3, omp_threads = 4)

  # leave previous multicore objects, but change omp_threads
  mirtCluster(spec = NULL, omp_threads = 2)
}

} # }
```
