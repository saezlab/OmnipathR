library(OmnipathR)

omnipath_set_console_loglevel(logger::FATAL)


purpose <- function(p) list(license = list(purpose = p))

metadata <- list(
    Com = purpose('commercial'),
    Aca = purpose('academic'),
    Npr = purpose('non_profit'),
    Ign = purpose('ignore'),
    Cpx = purpose('composite'),
    Aca_Com = purpose('commercial')
)

ev <- function(resource, via = NULL, refs = list()) {

    c(
        list(resource = resource, dataset = 'd', references = refs),
        if(!is.null(via)) list(via = via)
    )

}

enabled <- function(evs, license) {

    result <- OmnipathR:::license_enables(license, metadata)(evs)
    evs %in% result


}


test_that('Evidences are filtered by license level', {

    evs <- list(
        ev('Com'), ev('Aca'), ev('Npr'), ev('Ign'), ev('Unknown'),
        ev('Com', 'Aca'), ev('Aca', 'Npr'), ev('Aca', 'Com')
    )

    expect_identical(
        enabled(evs, 'commercial'),
        c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, TRUE)
    )
    expect_identical(
        enabled(evs, 'academic'),
        c(TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE)
    )
    expect_identical(
        OmnipathR:::license_enables('commercial', metadata)(list()),
        list()
    )
    expect_null(OmnipathR:::license_enables(NULL, metadata))

})


test_that('Composite resources need a component with suitable license', {

    only_aca <- list(ev('Cpx'), ev('Aca', 'Cpx'))
    both <- list(ev('Cpx'), ev('Aca', 'Cpx'), ev('Com', 'Cpx'))

    expect_identical(enabled(only_aca, 'commercial'), c(FALSE, FALSE))
    expect_identical(enabled(only_aca, 'academic'), c(TRUE, TRUE))
    expect_identical(enabled(both, 'commercial'), c(TRUE, FALSE, TRUE))

})


test_that('Attributes of disabled components are removed', {

    evs <- list(ev('Com', 'Cpx'))
    evs[[1L]]$attrs <- list(
        evidence = list(Aca = list(e = 1L), Com = list(e = 2L), other = 3L),
        listed = list(list(Aca = 1L, Com = 2L), 'x'),
        missing = NULL,
        plain = 'y'
    )

    metadata$Sec_Cpx <- purpose('academic')
    evs[[1L]]$attrs$evidence$Sec <- list(e = 4L)

    result <- OmnipathR:::license_enables('commercial', metadata)(evs)

    expect_identical(
        result[[1L]]$attrs,
        list(
            evidence = list(Com = list(e = 2L), other = 3L),
            listed = list(list(Com = 2L), 'x'),
            missing = NULL,
            plain = 'y'
        )
    )
    expect_identical(
        OmnipathR:::license_enables('academic', metadata)(evs),
        evs
    )

})


test_that('License levels and their synonyms', {

    withr::local_options(omnipathr.license = 'for-profit')

    expect_identical(OmnipathR:::license_level(), 'commercial')
    expect_identical(OmnipathR:::license_level('nonprofit'), 'academic')
    expect_null(OmnipathR:::license_level('ignore'))
    expect_error(OmnipathR:::license_level('foobar'), 'Unknown license')

})


test_that('Strict evidences remove attributes of disabled resources', {

    testthat::local_mocked_bindings(
        resources_metadata = function() metadata,
        .package = 'OmnipathR'
    )

    evidences <- function(positive = list(), negative = list()) {
        list(
            id_a = 'A',
            id_b = 'B',
            positive = positive,
            negative = negative,
            directed = list(),
            undirected = list()
        )
    }

    data <- tibble::tibble(
        source = c('A', 'A'),
        target = c('B', 'C'),
        is_directed = 1L,
        is_stimulation = 1L,
        is_inhibition = c(1L, 0L),
        sources = c('Aca;Com', 'Aca'),
        references = c('Aca:1;Com:2', 'Aca:1'),
        evidences = list(
            evidences(
                list(ev('Aca', refs = list('1'))),
                list(ev('Com', refs = list('2')))
            ),
            evidences(list(ev('Aca', refs = list('1'))))
        )
    )

    result <- only_from(data, license = 'commercial')

    expect_identical(result$target, 'B')
    expect_identical(result$sources, 'Com')
    expect_identical(result$references, 'Com:2')
    expect_identical(result$is_stimulation, 0L)
    expect_identical(result$is_inhibition, 1L)

    withr::local_options(omnipathr.license = 'academic')
    expect_identical(nrow(only_from(data)), 2L)
    expect_identical(only_from(data, license = 'ignore'), data)

})
