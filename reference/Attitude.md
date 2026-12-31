# Attitude: attitudes toward capital punishment

Responses to an eight-item survey on attitudes toward capital
punishment, obtained from Andrich (1988). The data are stored as a table
of response patterns and their frequencies.

## Details

The items in this survey were:

1.  Capital punishment is one of the most hideous practices of our time.

2.  The state cannot teach the sacredness of human life by destroying
    it.

3.  Capital punishment is not an effective deterrent to crime.

4.  I don't believe in capital punishment but I am not sure it isn't
    necessary.

5.  I think capital punishment is necessary but I wish it were not.

6.  Until we find a more civilized way to prevent crime we must have
    capital punishment.

7.  Capital punishment is justified because it does act as a deterrent
    to crime.

8.  Capital punishment gives the criminal what he deserves.

## References

Andrich, D. (1988). The Application of an Unfolding Model of the PIRT
Type to the Measurement of Attitude. *Applied Psychological Measurement,
12*, 33-51.

## Author

Phil Chalmers <rphilip.chalmers@gmail.com>

## Examples

``` r

head(Attitude)
#>   hideous state_teaching deterrent believe_not.necessary necessary_wish.not
#> 1       0              1         1                     0                  0
#> 2       1              1         1                     0                  0
#> 3       0              1         1                     1                  0
#> 4       1              1         1                     1                  0
#> 5       0              1         1                     1                  1
#> 6       0              1         1                     1                  0
#>   must.have justified deserved freq
#> 1         0         0        0    4
#> 2         0         0        0   10
#> 3         0         0        0    3
#> 4         0         0        0    8
#> 5         0         0        0    1
#> 6         0         1        0    1
df <- expand.table(Attitude)
itemstats(df)
#> $overall
#>   N mean.total sd.total std.alpha  alpha SEM.alpha mean.r  sd.r
#>  54      3.852    1.053    -0.926 -0.849     1.433 -0.064 0.524
#> 
#> $itemstats
#>                        N K  mean    sd cor_if_rm   smc alpha_if_rm
#> hideous               54 2 0.444 0.502    -0.388 0.260      -0.340
#> state_teaching        54 2 0.648 0.482    -0.616 0.725      -0.046
#> deterrent             54 2 0.667 0.476    -0.587 0.754      -0.088
#> believe_not.necessary 54 2 0.463 0.503     0.053 0.077      -1.260
#> necessary_wish.not    54 2 0.481 0.504     0.249 0.749      -1.836
#> must.have             54 2 0.444 0.502     0.141 0.783      -1.499
#> justified             54 2 0.352 0.482    -0.061 0.666      -0.959
#> deserved              54 2 0.352 0.482    -0.061 0.769      -0.959
#> 

# \donttest{

# estimate SSLM with estimated " latitude of acceptance" (rho)
mod.rho <- mirt(df, 1, itemtype = 'sslm')
coef(mod.rho)
#> $hideous
#>     a1      d log_rho1
#> par  1 -0.918    0.091
#> 
#> $state_teaching
#>     a1      d log_rho1
#> par  1 -3.266    1.331
#> 
#> $deterrent
#>     a1      d log_rho1
#> par  1 -2.439    1.098
#> 
#> $believe_not.necessary
#>     a1     d log_rho1
#> par  1 0.002   -0.236
#> 
#> $necessary_wish.not
#>     a1     d log_rho1
#> par  1 2.126    0.708
#> 
#> $must.have
#>     a1     d log_rho1
#> par  1 2.739    0.917
#> 
#> $justified
#>     a1     d log_rho1
#> par  1 2.279    0.598
#> 
#> $deserved
#>     a1      d log_rho1
#> par  1 12.414    2.474
#> 
#> $GroupPars
#>     MEAN_1 COV_11
#> par      0      1
#> 
coef(mod.rho, simplify=TRUE)  # slope-intercept-log_rho
#> $items
#>                       a1      d log_rho1
#> hideous                1 -0.918    0.091
#> state_teaching         1 -3.266    1.331
#> deterrent              1 -2.439    1.098
#> believe_not.necessary  1  0.002   -0.236
#> necessary_wish.not     1  2.126    0.708
#> must.have              1  2.739    0.917
#> justified              1  2.279    0.598
#> deserved               1 12.414    2.474
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 
coef(mod.rho, simplify=TRUE, IRTpars=TRUE)  # discrimination-difficulty-rho
#> $items
#>                       a       b   rho1
#> hideous               1   0.918  1.095
#> state_teaching        1   3.266  3.783
#> deterrent             1   2.439  2.999
#> believe_not.necessary 1  -0.002  0.790
#> necessary_wish.not    1  -2.126  2.030
#> must.have             1  -2.739  2.502
#> justified             1  -2.279  1.819
#> deserved              1 -12.414 11.875
#> 
#> $means
#> F1 
#>  0 
#> 
#> $cov
#>    F1
#> F1  1
#> 
plot(mod.rho)

plot(mod.rho, type = 'trace')


# without estimating rho, and fixing to rho^2 = 1  (hence,
#   log_rho = -exp(1) = -2.718282 in order to obtain (exp(exp(log_rho))) = 1)
syntax <- "Theta = 1-8
           FIXED = (1-8, log_rho1)
           START = (1-8, log_rho1, -2.71828)"
mod <- mirt(df, syntax, itemtype = 'sslm')  # model found in Andrich (1988)
coef(mod)
#> $hideous
#>     a1      d log_rho1
#> par  1 -0.622   -2.718
#> 
#> $state_teaching
#>     a1      d log_rho1
#> par  1 -0.517   -2.718
#> 
#> $deterrent
#>     a1      d log_rho1
#> par  1 -0.504   -2.718
#> 
#> $believe_not.necessary
#>     a1     d log_rho1
#> par  1 -0.05   -2.718
#> 
#> $necessary_wish.not
#>     a1     d log_rho1
#> par  1 0.783   -2.718
#> 
#> $must.have
#>     a1     d log_rho1
#> par  1 0.893   -2.718
#> 
#> $justified
#>     a1     d log_rho1
#> par  1 1.031   -2.718
#> 
#> $deserved
#>     a1     d log_rho1
#> par  1 1.099   -2.718
#> 
#> $GroupPars
#>     MEAN_1 COV_11
#> par      0      1
#> 
coef(mod, simplify=TRUE)  # slope-intercept-log_rho
#> $items
#>                       a1      d log_rho1
#> hideous                1 -0.622   -2.718
#> state_teaching         1 -0.517   -2.718
#> deterrent              1 -0.504   -2.718
#> believe_not.necessary  1 -0.050   -2.718
#> necessary_wish.not     1  0.783   -2.718
#> must.have              1  0.893   -2.718
#> justified              1  1.031   -2.718
#> deserved               1  1.099   -2.718
#> 
#> $means
#> Theta 
#>     0 
#> 
#> $cov
#>       Theta
#> Theta     1
#> 
coef(mod, simplify=TRUE, IRTpars=TRUE)  # discrimination-difficulty-rho
#> $items
#>                       a      b  rho1
#> hideous               1  0.622 0.066
#> state_teaching        1  0.517 0.066
#> deterrent             1  0.504 0.066
#> believe_not.necessary 1  0.050 0.066
#> necessary_wish.not    1 -0.783 0.066
#> must.have             1 -0.893 0.066
#> justified             1 -1.031 0.066
#> deserved              1 -1.099 0.066
#> 
#> $means
#> Theta 
#>     0 
#> 
#> $cov
#>       Theta
#> Theta     1
#> 
plot(mod)

plot(mod, type = 'trace') # notice that all curves have a fixed height of .5


# goodness of fit (less constrained model fits better)
anova(mod, mod.rho) # original model fits much worse
#>             AIC   SABIC      HQ     BIC   logLik      X2 df p
#> mod     581.139 571.917 587.275 597.051 -282.569             
#> mod.rho 422.276 403.833 434.549 454.100 -195.138 174.863  8 0
M2(mod)
#>          X2 df p RMSEA RMSEA_5 RMSEA_95 SRMSR   TLI   CFI
#> M2* 271.095 28 0 0.405   0.358    0.445 0.423 0.359 0.359
M2(mod.rho)
#>         X2 df     p RMSEA RMSEA_5 RMSEA_95 SRMSR   TLI   CFI
#> M2* 35.667 20 0.017 0.122   0.051    0.184  0.08 0.942 0.959
itemfit(mod, p.adjust='fdr')
#>                    item   S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1               hideous  9.192       4      0.157  0.075
#> 2        state_teaching 37.650       4      0.398  0.000
#> 3             deterrent 23.745       4      0.305  0.000
#> 4 believe_not.necessary  6.454       3      0.147  0.105
#> 5    necessary_wish.not 14.371       3      0.267  0.007
#> 6             must.have  8.954       3      0.194  0.048
#> 7             justified  4.968       4      0.068  0.291
#> 8              deserved 11.061       3      0.225  0.023
itemfit(mod.rho, p.adjust='fdr')
#>                    item   S_X2 df.S_X2 RMSEA.S_X2 p.S_X2
#> 1               hideous  0.959       2      0.000  0.619
#> 2        state_teaching 12.870       2      0.320  0.013
#> 3             deterrent  1.842       1      0.126  0.311
#> 4 believe_not.necessary  0.344       1      0.000  0.619
#> 5    necessary_wish.not  2.768       1      0.183  0.256
#> 6             must.have  1.419       1      0.089  0.311
#> 7             justified  1.670       1      0.112  0.311
#> 8              deserved  6.760       2      0.212  0.136

# }

```
