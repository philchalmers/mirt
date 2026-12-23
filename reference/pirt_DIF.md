# Simulated datasets for projective IRT DIF analyses

Three simulated datasets for demonstrating how to test for DIF with
projective IRT models (see
[`pirt`](https://philchalmers.github.io/mirt/reference/pirt.md)), stored
as a list. Each dataset contains a `group` variable followed by the item
responses.

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

# \donttest{
data(pirt_DIF)

# dataset 1
dat1 <- pirt_DIF$dat1
group <- dat1$group
dat <- dat1[,-1]
itemstats(dat, group=group)
#> $G1
#> $G1$overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  2500      8.059    4.171     0.833 0.833     1.702  0.238 0.074
#> 
#> $G1$itemstats
#>            N K  mean    sd cor_if_rm   smc alpha_if_rm
#> Item_1  2500 2 0.679 0.467     0.325 0.142       0.831
#> Item_2  2500 2 0.546 0.498     0.413 0.236       0.826
#> Item_3  2500 2 0.486 0.500     0.512 0.312       0.820
#> Item_4  2500 2 0.364 0.481     0.505 0.297       0.821
#> Item_5  2500 2 0.658 0.475     0.451 0.243       0.824
#> Item_6  2500 2 0.542 0.498     0.500 0.288       0.821
#> Item_7  2500 2 0.468 0.499     0.502 0.317       0.821
#> Item_8  2500 2 0.336 0.472     0.319 0.154       0.831
#> Item_9  2500 2 0.652 0.476     0.490 0.293       0.822
#> Item_10 2500 2 0.544 0.498     0.532 0.326       0.819
#> Item_11 2500 2 0.443 0.497     0.384 0.191       0.828
#> Item_12 2500 2 0.348 0.476     0.393 0.225       0.827
#> Item_13 2500 2 0.633 0.482     0.483 0.288       0.822
#> Item_14 2500 2 0.536 0.499     0.361 0.199       0.829
#> Item_15 2500 2 0.462 0.499     0.458 0.266       0.823
#> Item_16 2500 2 0.362 0.481     0.466 0.246       0.823
#> 
#> 
#> $G2
#> $G2$overall
#>     N mean.total sd.total std.alpha alpha SEM.alpha mean.r  sd.r
#>  2500      8.585    2.652     0.741 0.738     1.358  0.193 0.078
#> 
#> $G2$itemstats
#>            N  K   mean        sd cor_if_rm       smc alpha_if_rm
#> Item_1  2500  2 0.7804 0.4140585 0.3016434 0.1250182   0.7286916
#> Item_2  2500  2 0.6260 0.4839604 0.3842370 0.2239168   0.7188685
#> Item_3  2500  2 0.6336 0.4819169 0.4543474 0.2548020   0.7088737
#> Item_4  2500  2 0.5584 0.4966771 0.4619870 0.2511617   0.7076015
#> Item_5  2500  2 0.8516 0.3555672 0.3544368 0.1791623   0.7230202
#> Item_6  2500  2 0.7952 0.4036361 0.3973285 0.2014615   0.7174728
#> Item_7  2500  2 0.7200 0.4490887 0.4271009 0.2354327   0.7130499
#> Item_8  2500  2 0.5028 0.5000922 0.2982789 0.1292979   0.7314197
#> Item_9  2500  2 0.8968 0.3042808 0.3295057 0.1600283   0.7264163
#> Item_10 2500  2 0.8472 0.3598666 0.4265195 0.2290868   0.7154396
#> Item_11 2500  2 0.7092 0.4542223 0.2865160 0.1355150   0.7314113
#> Item_12 2500  2 0.6636 0.4725721 0.3622812 0.1954640   0.7217827
#> Item_13    0 NA     NA        NA        NA        NA          NA
#> Item_14    0 NA     NA        NA        NA        NA          NA
#> Item_15    0 NA     NA        NA        NA        NA          NA
#> Item_16    0 NA     NA        NA        NA        NA          NA
#> 
#> 

# }
```
