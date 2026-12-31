# a missing or extra bracket at the start or end of a definition was ignored before 1.50
test_that('unbalanced brackets are corrected with a warning', {
    same <- function(typo, right, n = 1){
        w <- character()
        mod <- withCallingHandlers(mirt.model(typo), warning = function(e){
            w <<- c(w, conditionMessage(e))
            invokeRestart('muffleWarning')
        })
        expect_length(w, n)
        expect_match(w, 'Unbalanced brackets')
        expect_equal(mod, mirt.model(right))
    }
    right <- 'F = 1-5\nCONSTRAIN = (1-2, d)'
    same('F = 1-5\nCONSTRAIN = (1-2, d', right)
    same('F = 1-5\nCONSTRAIN = 1-2, d)', right)
    same('F = 1-5\nCONSTRAIN = (1-2, d))', right)
    same('F = 1-5\nCONSTRAIN = (1-2, d), (3-4, d', 'F = 1-5\nCONSTRAIN = (1-2, d), (3-4, d)')
    same('F = 1-5\nCONSTRAIN [male] = (1-2, d', 'F = 1-5\nCONSTRAIN [male] = (1-2, d)')
    same('F = 1-5\nCONSTRAIN = (items=c(1,2), parname=d', 'F = 1-5\nCONSTRAIN = (items=c(1,2), parname=d)')

    # the following statements are kept
    same('F = 1-5\nFIXED = (1, d\nSTART = (1, d, 0\nFREE [male] = (GROUP, COV_11)',
         'F = 1-5\nFIXED = (1, d)\nSTART = (1, d, 0)\nFREE [male] = (GROUP, COV_11)', n = 2)

    sv <- suppressWarnings(mirt(expand.table(LSAT7), 'F = 1-5\nCONSTRAIN = (1-2, d', pars = 'values'))
    expect_equal(sv, mirt(expand.table(LSAT7), right, pars = 'values'))
})

test_that('unclear brackets are still errors, and balanced definitions do not warn', {
    expect_error(mirt.model('F = 1-5\nCONSTRAIN = (1-2, d, (3-4, d)'), 'Unbalanced brackets')
    expect_error(mirt.model('F = 1-5\nCONSTRAIN = (1-2, d), 3-4, d)'), 'Unbalanced brackets')
    expect_error(mirt.model('F = 1-5\nCONSTRAIN = ((1-2, d'), 'Unbalanced brackets')
    expect_no_warning(mirt.model('F = 1-5\nCONSTRAIN = 1-2, d'))
    expect_no_warning(mirt.model('F = 1-5\nPRIOR = (1-5, a1, norm,\n    mean=0,\n    sd=1),\n  (1-5, d, norm, 0, 1)\nMEAN = F'))
})
