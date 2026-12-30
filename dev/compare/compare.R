#!/usr/bin/env Rscript
# Compares the results of two versions of mirt. Meant for changes that should not alter any
# result, such as moving or splitting internal code. Run from the package folder:
#
#   Rscript dev/compare/compare.R              # main versus the files currently in the folder
#   Rscript dev/compare/compare.R v1.49        # another branch, tag or commit versus the folder
#   Rscript dev/compare/compare.R main --new=mybranch
#
# Both versions are installed in a temporary folder, so your installed mirt is not touched.
# Every model in cases.R is then fitted with each version (one thread, same seeds) and
# everything is compared: parameters, SEs, scores, fit statistics, printed output, warnings and
# errors, and the contents of the fitted objects.
#
# Options
#   --new=REF         compare against this branch or commit instead of the current files
#   --only=REGEX      only run the cases whose name matches, e.g. --only=mhrm
#   --cores=N         number of cases to run at once (default: all cores but one, at most 8)
#   --tol=X           differences up to X (relative for values above 1) are listed as 'tiny' and
#                     do not count as a failure (default 0: results must be identical)
#   --results-only    do not compare the contents of the fitted objects. For changes that
#                     reorganize these on purpose
#   --old-lib=DIR, --new-lib=DIR   use a library that already contains that version of mirt
#   --show=N          number of differences to print per case (default 5)
#   --save=FILE       save all differences in an .rds file
#
# The exit status is 0 if nothing changed and 1 otherwise.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL){
    hit <- grep(paste0('^--', name, '='), args, value = TRUE)
    if(length(hit)) sub('^[^=]*=', '', hit[1L]) else default
}
known <- c('new', 'only', 'cores', 'tol', 'results-only', 'old-lib', 'new-lib', 'show', 'save',
           'worker', 'lib', 'out')
bad <- setdiff(sub('=.*', '', sub('^--', '', grep('^--', args, value = TRUE))), known)
if(length(bad)) stop('Unknown option: ', paste0('--', bad, collapse = ', '), call. = FALSE)

this_file <- normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE)[1L]),
                           winslash = '/')
here <- dirname(this_file)

#--------------------------------------------------------------------
# Running cases (in a separate R process)

# Fitted objects contain functions, environments and calls that differ between installations
# without meaning anything, so convert everything to plain lists and vectors
plain <- function(x){
    if(is.function(x)) return('<function>')
    if(is.environment(x)) return('<environment>')
    if(inherits(x, 'formula') || is.language(x)) return(paste(deparse(x), collapse = ' '))
    if(inherits(x, 'trellis'))
        return(plain(unclass(x)[c('panel.args', 'condlevels', 'x.limits', 'y.limits')]))
    if(isS4(x)){
        nms <- setdiff(methods::slotNames(x), c('Call', 'time', '.Data'))
        ret <- lapply(setNames(nms, nms), function(s) plain(methods::slot(x, s)))
        return(c(list(`<class>` = as.character(class(x))), ret))
    }
    at <- attributes(x)
    if(is.list(x)){
        nms <- names(x)
        x <- lapply(seq_along(x), function(i) plain(.subset2(x, i)))
        names(x) <- nms
        at <- at[setdiff(names(at), 'names')]
        if(length(at)) x <- c(x, list(`<attributes>` = lapply(at[order(names(at))], plain)))
        return(x)
    }
    if(!is.null(at)) attributes(x) <- lapply(at, function(a) if(is.atomic(a)) a else plain(a))
    x
}

run_cases <- function(cases, lib, dir){
    options(warn = 1, digits = 7, width = 100, mc.cores = 1L)
    RNGkind('Mersenne-Twister', 'Inversion', 'Rejection')
    suppressPackageStartupMessages(library(mirt, lib.loc = c(lib, .libPaths())))
    stopifnot(normalizePath(dirname(find.package('mirt'))) == normalizePath(lib))
    suppressMessages(mirtCluster(NULL, omp_threads = 1L))
    grDevices::pdf(NULL)
    results <- list()

    # evaluate expr with a fixed seed, and store the value, conditions and printed output
    keep <- function(name, expr){
        conds <- character()
        note <- function(type) function(cond){
            conds <<- c(conds, paste0(type, ': ', conditionMessage(cond)))
            invokeRestart(if(type == 'warning') 'muffleWarning' else 'muffleMessage')
        }
        set.seed(1)
        value <- NULL
        printed <- utils::capture.output(
            value <- tryCatch(withCallingHandlers(expr, warning = note('warning'),
                                                  message = note('message')),
                              error = function(e){
                                  conds <<- c(conds, paste0('error: ', conditionMessage(e)))
                                  NULL
                              }))
        if(name %in% names(results)) stop('result name used twice: ', name)
        results[[name]] <<- list(conditions = conds, value = plain(value), printed = printed)
        invisible(value)
    }
    # fit a model, and store the results that are available for all models
    fit <- function(expr, name = 'model'){
        mod <- keep(paste0(name, ' [object]'), expr)
        if(!isS4(mod)) return(invisible(mod))
        keep(paste0(name, ' coef()'), coef(mod))
        keep(paste0(name, ' coef(simplify)'), coef(mod, simplify = TRUE))
        keep(paste0(name, ' printed'), {print(mod); summary(mod, verbose = TRUE)})
        keep(paste0(name, ' vcov()'), vcov(mod))
        keep(paste0(name, ' fit'),
             sapply(c('logLik', 'logPrior', 'df', 'AIC', 'BIC', 'G2', 'nest', 'converged',
                      'iterations'), function(w) extract.mirt(mod, w)))
        keep(paste0(name, ' mod2values()'), mod2values(mod))
        invisible(mod)
    }
    all_cases <- load_cases(environment())
    for(case in cases){
        results <- list()
        time <- system.time(all_cases[[case]]())[[3L]]
        saveRDS(list(results = results, time = time), file.path(dir, paste0(case, '.rds')))
    }
}

load_cases <- function(env = globalenv()){
    env <- new.env(parent = env)
    sys.source(file.path(here, 'cases.R'), envir = env)
    env$cases
}

if(!is.null(opt('worker'))){
    run_cases(strsplit(opt('worker'), ',')[[1L]], lib = opt('lib'), dir = opt('out'))
    quit(status = 0L)
}

#--------------------------------------------------------------------
# Installing the two versions

git <- function(...){
    ret <- suppressWarnings(system2('git', c(...), stdout = TRUE, stderr = TRUE))
    if(!is.null(attr(ret, 'status'))) stop('git ', paste(c(...), collapse = ' '), ' failed: ',
                                           paste(ret, collapse = '\n'), call. = FALSE)
    ret
}
rscript <- file.path(R.home('bin'), 'Rscript')

# copy the source of a commit, or of the current files (ref = NULL)
copy_source <- function(ref, dir){
    dir.create(dir, recursive = TRUE)
    if(is.null(ref)){
        files <- git('-c', 'core.quotepath=off', 'ls-files', '-co', '--exclude-standard')
        files <- files[file.exists(files) &
                           grepl('^(R|src|data|inst)/|^(DESCRIPTION|NAMESPACE)$', files)]
        for(d in unique(dirname(files)))
            dir.create(file.path(dir, d), recursive = TRUE, showWarnings = FALSE)
        stopifnot(all(file.copy(files, file.path(dir, files))))
    } else {
        tar <- tempfile(fileext = '.tar')
        git('archive', '--format=tar', '-o', shQuote(tar), shQuote(ref),
            'R', 'src', 'data', 'inst', 'DESCRIPTION', 'NAMESPACE')
        suppressWarnings(utils::untar(tar, exdir = dir, tar = 'internal')) # git's extra header
    }
    dir
}

install <- function(src, lib, log){
    dir.create(lib, recursive = TRUE)
    status <- system2(file.path(R.home('bin'), 'R'),
                      c('CMD', 'INSTALL', '--no-docs', '--no-multiarch', '--no-test-load', '-l',
                        shQuote(lib), shQuote(src)), stdout = log, stderr = log)
    if(status != 0L) stop('Installation failed:\n',
                          paste(utils::tail(readLines(log), 20L), collapse = '\n'), call. = FALSE)
    lib
}

#--------------------------------------------------------------------
# Comparing results

# returns a data.frame with one row for each element that is not identical
differences <- function(old, new, path = '', tol = 0){
    row <- function(what, size = NA_real_, tiny = FALSE)
        data.frame(path = path, what = what, size = size, tiny = tiny)
    if(identical(old, new)) return(NULL)
    if(is.list(old) && is.list(new)){
        keys <- function(x){
            nms <- names(x)
            if(is.null(nms)) nms <- rep('', length(x))
            ifelse(nms == '' | duplicated(nms), paste0('[[', seq_along(x), ']]'), nms)
        }
        ko <- keys(old); kn <- keys(new)
        ret <- list()
        few <- function(x) paste(c(utils::head(x, 4L), if(length(x) > 4L)
            sprintf('and %d more', length(x) - 4L)), collapse = ', ')
        both <- intersect(ko, kn)
        for(k in both)
            ret <- c(ret, list(differences(old[[match(k, ko)]], new[[match(k, kn)]],
                                           path = paste0(path, if(nzchar(path)) '$', k), tol = tol)))
        if(length(gone <- setdiff(ko, kn))) ret <- c(ret, list(row(paste('removed:', few(gone)))))
        if(length(added <- setdiff(kn, ko))) ret <- c(ret, list(row(paste('added:', few(added)))))
        if(setequal(ko, kn) && !identical(ko, kn))
            ret <- c(ret, list(row('order of the elements changed')))
        ret <- do.call(rbind, ret)
        return(if(is.null(ret)) row('attributes changed') else ret)
    }
    if(is.numeric(old) && is.numeric(new)){
        if(length(old) != length(new) || !identical(dim(old), dim(new)))
            return(row(sprintf('size changed: %s to %s', shape(old), shape(new))))
        o <- as.vector(old); n <- as.vector(new)
        if(!identical(is.na(o), is.na(n))) return(row('missing values changed'))
        differ <- which(o != n)
        if(length(differ)){
            d <- abs(o[differ] - n[differ]) / pmax(1, abs(o[differ]))
            d[is.nan(d)] <- Inf # one of the values is infinite
            i <- differ[which.max(d)]
            size <- max(d)
            return(row(sprintf('%d of %d values, largest: %s to %s', length(differ), length(o),
                               format(o[i], digits = 8), format(n[i], digits = 8)),
                       size = size, tiny = isTRUE(size <= tol)))
        }
        if(typeof(old) != typeof(new))
            return(row(sprintf('type changed: %s to %s', typeof(old), typeof(new))))
        return(row('names or other attributes changed'))
    }
    if(is.character(old) && is.character(new)){
        o <- setdiff(old, new); n <- setdiff(new, old)
        first <- function(x) if(length(x)) encodeString(substr(x[1L], 1L, 90L), quote = '"') else 'nothing'
        if(length(o) || length(n)) return(row(paste(first(o), 'became', first(n))))
        return(row('order, number or names of the text elements changed'))
    }
    if(!identical(class(old), class(new)))
        return(row(sprintf('%s became %s', class(old)[1L], class(new)[1L])))
    row('changed')
}
shape <- function(x) paste(if(is.null(dim(x))) length(x) else dim(x), collapse = ' x ')

compare_case <- function(old, new, tol, results_only){
    if(is.null(old) || is.null(new)){
        what <- if(is.null(old) && is.null(new)) 'R stopped in both versions'
            else sprintf('R stopped in the %s version', if(is.null(old)) 'old' else 'new')
        return(data.frame(path = 'whole case', what = what, size = NA_real_, tiny = FALSE))
    }
    if(results_only){
        drop <- function(x) lapply(setNames(names(x), names(x)), function(nm){
            ret <- x[[nm]]
            if(is.list(ret$value) && !is.null(ret$value[['<class>']])) ret$value <- '<object>'
            ret
        })
        old <- drop(old)
        new <- drop(new)
    }
    differences(old, new, tol = tol)
}

#--------------------------------------------------------------------

main <- function(){
    start <- proc.time()[3L]
    if(!file.exists('DESCRIPTION') || read.dcf('DESCRIPTION', 'Package')[1L] != 'mirt')
        stop('Run this script from the mirt package folder', call. = FALSE)
    old_ref <- grep('^--', args, value = TRUE, invert = TRUE)
    if(length(old_ref) > 1L) stop('Only one version can be given; use --new= for the other one',
                                  call. = FALSE)
    if(!length(old_ref)) old_ref <- 'main'
    new_ref <- opt('new')
    tol <- as.numeric(opt('tol', '0'))
    show <- as.integer(opt('show', '5'))
    cores <- as.integer(opt('cores', max(1L, min(8L, parallel::detectCores() - 1L))))
    if(anyNA(c(tol, show, cores))) stop('--tol, --show and --cores must be numbers', call. = FALSE)
    results_only <- '--results-only' %in% args

    case_names <- names(load_cases())
    if(!is.null(opt('only'))) case_names <- grep(opt('only'), case_names, value = TRUE)
    if(!length(case_names)) stop('No case matches --only', call. = FALSE)

    dir <- tempfile('mirt-compare-')
    dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    libs <- list(old = opt('old-lib'), new = opt('new-lib'))
    label <- c(old = if(is.null(libs$old)) old_ref else libs$old,
               new = if(!is.null(libs$new)) libs$new
                   else if(is.null(new_ref)) 'current files' else new_ref)
    cat(sprintf('Old: %s\nNew: %s\n', label[['old']], label[['new']]))
    refs <- list(old = old_ref, new = new_ref)
    todo <- names(libs)[vapply(names(libs), function(v) is.null(libs[[v]]), TRUE)]
    # these are inherited by all of the R processes started below
    Sys.setenv(OMP_NUM_THREADS = '1', OPENBLAS_NUM_THREADS = '1', MKL_NUM_THREADS = '1',
               R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
    if(!nzchar(Sys.getenv('MAKEFLAGS')))
        Sys.setenv(MAKEFLAGS = paste0('-j', max(1L, cores %/% 2L)))
    cl <- parallel::makeCluster(max(cores, 2L), rscript_args = '--no-init-file')
    on.exit(parallel::stopCluster(cl), add = TRUE)
    if(length(todo)){
        cat('Installing ...\n')
        for(v in todo) copy_source(refs[[v]], file.path(dir, 'src', v, 'mirt'))
        libs[todo] <- parallel::parLapply(cl, todo, function(v, install, dir)
            install(file.path(dir, 'src', v, 'mirt'), file.path(dir, 'lib', v),
                    file.path(dir, paste0(v, '.log'))), install = install, dir = dir)
    }
    libs <- lapply(libs, normalizePath, winslash = '/')

    cat(sprintf('Running %d cases with each version ...\n', length(case_names)))
    # A few cases share an R process, which saves time. If R crashes, the cases that did not
    # finish are run again by themselves. Both versions use the same sets of cases
    run_jobs <- function(sets){
        jobs <- expand.grid(set = seq_along(sets), version = names(libs), stringsAsFactors = FALSE)
        run <- function(i, jobs, sets, libs, dir, rscript, script){
            out <- file.path(dir, 'results', jobs$version[i])
            log <- file.path(out, paste0(sets[[jobs$set[i]]][1L], '.log'))
            system2(rscript, c('--vanilla', shQuote(script),
                               shQuote(paste0('--worker=', paste(sets[[jobs$set[i]]], collapse = ','))),
                               shQuote(paste0('--lib=', libs[[jobs$version[i]]])),
                               shQuote(paste0('--out=', out))), stdout = log, stderr = log)
        }
        environment(run) <- globalenv()
        parallel::clusterApplyLB(cl, seq_len(nrow(jobs)), run, jobs = jobs, sets = sets, libs = libs,
                                 dir = dir, rscript = rscript, script = this_file)
    }
    result_file <- function(version, case) file.path(dir, 'results', version, paste0(case, '.rds'))
    for(v in names(libs)) dir.create(file.path(dir, 'results', v), recursive = TRUE)
    run_jobs(split(case_names, (seq_along(case_names) - 1L) %/% 4L))
    crashed <- Filter(function(case) !all(file.exists(result_file(names(libs), case))), case_names)
    if(length(crashed)){
        unlink(result_file(rep(names(libs), each = length(crashed)), crashed))
        run_jobs(as.list(crashed))
    }
    load_result <- function(version, case){
        file <- result_file(version, case)
        if(file.exists(file)) readRDS(file) else NULL
    }
    all_diffs <- list()
    nresults <- nerror <- 0L
    for(case in case_names){
        old <- load_result('old', case)
        new <- load_result('new', case)
        time <- sprintf('%.1f s, %.1f s', c(old$time, NA)[1L], c(new$time, NA)[1L])
        old <- old$results
        new <- new$results
        nresults <- nresults + length(old)
        diffs <- compare_case(old, new, tol = tol, results_only = results_only)
        failed <- names(Filter(function(x) any(startsWith(x$conditions, 'error: ')), old))
        nerror <- nerror + length(failed)
        if(is.null(diffs)){
            cat(sprintf('  same       %-28s (%s)\n', case, time))
        } else {
            cat(sprintf('  %s  %-28s (%s)\n', if(all(diffs$tiny)) 'tiny     ' else 'DIFFERENT', case, time))
            for(i in seq_len(min(show, nrow(diffs))))
                cat(sprintf('      %s: %s%s\n', if(nzchar(diffs$path[i])) diffs$path[i] else 'results',
                            diffs$what[i],
                            if(is.na(diffs$size[i])) '' else sprintf(' (%.1e)', diffs$size[i])))
            if(nrow(diffs) > show) cat(sprintf('      ... and %d more\n', nrow(diffs) - show))
            for(v in names(libs)) if(is.null(list(old = old, new = new)[[v]]))
                cat(paste0('      | ', utils::tail(readLines(sub('rds$', 'log', result_file(v, case))), 5L)),
                    sep = '\n')
            all_diffs[[case]] <- diffs
        }
    }
    if(!is.null(opt('save'))) saveRDS(all_diffs, opt('save'))
    # one change to the code often shows up in many cases
    common <- unlist(lapply(unname(all_diffs), function(x)
        unique(paste0(sub('^[^$]*\\$', '', x$path[nzchar(x$path)]), ': ',
                      ifelse(is.na(x$size), x$what, 'values')[nzchar(x$path)]))))
    common <- sort(table(common), decreasing = TRUE)
    if(length(common) && common[1L] > 3L){
        common <- utils::head(common[common > 3L], 5L)
        cat('\nDifferences found in the most cases:\n')
        cat(sprintf('  %3d cases  %s\n', as.integer(common), names(common)), sep = '')
    }
    ndiff <- sum(vapply(all_diffs, function(x) !all(x$tiny), TRUE))
    cat(sprintf('\n%d results in %d cases, %.0f seconds.', nresults, length(case_names),
                proc.time()[3L] - start))
    if(nerror) cat(sprintf(' %d of the old results are error messages (also compared).', nerror))
    cat(if(ndiff) sprintf('\n%d case(s) changed.\n', ndiff)
        else if(length(all_diffs)) '\nOnly differences within --tol.\n' else '\nNothing changed.\n')
    ndiff
}

if(main() > 0L) quit(status = 1L)
