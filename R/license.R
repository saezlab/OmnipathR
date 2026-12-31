#!/usr/bin/env Rscript

#
#  This file is part of the `OmnipathR` R package
#
#  Copyright
#  2018-2026
#  Saez Lab, Uniklinik RWTH Aachen, Heidelberg University
#
#  File author(s): Alberto Valdeolivas
#                  Dénes Türei (turei.denes@gmail.com)
#                  Attila Gábor
#
#  Distributed under the MIT (Expat) License.
#  See accompanying file `LICENSE` or find a copy at
#      https://directory.fsf.org/wiki/License:Expat
#
#  Website: https://r.omnipathdb.org/
#  Git repo: https://github.com/saezlab/OmnipathR
#


# License levels and their synonyms, as used by the OmniPath web service
.license_levels <- c(
    academic = 'academic',
    non_profit = 'academic',
    nonprofit = 'academic',
    commercial = 'commercial',
    for_profit = 'commercial',
    forprofit = 'commercial'
)


#' The license level to apply
#'
#' @param license Character: name of a license level or `NULL` to use the
#'     current setting in options.
#'
#' @return Character: either "academic" or "commercial". `NULL` if license
#'     filtering is disabled by the value "ignore".
#'
#' @importFrom magrittr %>% %<>%
#' @noRd
license_level <- function(license = NULL) {

    license %<>%
        if_null(getOption('omnipathr.license')) %>%
        if_null('academic')

    if(identical(license, 'ignore')) {
        return(NULL)
    }

    # "for-profit" is accepted besides "for_profit"
    key <- gsub('-', '_', license, fixed = TRUE)

    if(length(key) != 1L || !key %in% names(.license_levels)) {

        msg <- sprintf(
            'Unknown license level: `%s`. Available levels: %s.',
            paste(license, collapse = ', '),
            paste(c(names(.license_levels), 'ignore'), collapse = ', ')
        )
        omnipath_error(msg)

    }

    .license_levels[[key]]

}


#' Create a function that filters evidences by license
#'
#' Evidences from resources without known license are never enabled. The
#' license of a secondary resource (e.g. "SIGNOR_ProtMapper") is the one of the
#' primary resource, unless the web service provides a license for it.
#'
#' @param license Character: license level. If `NULL`, no filtering is needed.
#' @param metadata List: resource metadata, by default from the OmniPath web
#'     service.
#'
#' @return `NULL` if no filtering is needed. Otherwise a function that takes a
#'     list of evidences of the same direction and sign, and returns the ones
#'     enabled. Attributes of composite resources might contain the attributes
#'     of their components, as lists with the resource names as names; the
#'     disabled resources are removed from these too.
#'
#' @importFrom magrittr %>% extract
#' @importFrom purrr map map_chr map_lgl
#' @importFrom rlang set_names
#' @noRd
license_enables <- function(license, metadata = resources_metadata()) {

    if(is.null(license)) {
        return(NULL)
    }

    purposes <- metadata %>% map_chr(~if_null(.x$license$purpose, 'ignore'))

    allowed <-
        .license_levels %>%
        extract(
            license_level(license) == 'academic' | . == 'commercial'
        ) %>%
        names

    purpose <- function(resource) {

        p <- purposes[resource]

        if(is.na(p) || p == 'ignore') {
            p <- purposes[sub('_.*$', '', resource)]
        }

        unname(p)

    }

    # looking up each resource only once
    known <- new.env(parent = emptyenv())

    lookup <- function(resource) {

        if(is.null(known[[resource]])) {
            known[[resource]] <- purpose(resource)
        }

        known[[resource]]

    }

    # Secondary resources, e.g. "GEREDB_CollecTRI", are mentioned in the
    # attributes by the name of the primary resource. Names without known
    # license are kept, these might not be resources at all.
    not_allowed <- function(p) names(p)[!p %in% c(allowed, 'composite')]
    primary <- purposes %>% set_names(sub('_.*$', '', names(.)))
    disabled <-
        not_allowed(primary) %>%
        setdiff(names(purposes)) %>%
        union(not_allowed(purposes))

    clean_attr <- function(value) {

        if(!is.list(value)) {
            return(value)
        }

        if(is.null(names(value))) {
            return(map(value, clean_attr))
        }

        value[!names(value) %in% disabled]

    }

    function(evs) {

        if(length(evs) == 0L) {
            return(evs)
        }

        ev_purposes <- map_chr(evs, ~lookup(resource_name(.x)))
        enabled <- ev_purposes %in% allowed
        composite <- ev_purposes %in% 'composite'
        components_of <- evs[enabled] %>% map(~.x$via) %>% unlist

        evs %>%
        extract(
            enabled |
            (composite & map_lgl(., ~.x$resource %in% components_of))
        ) %>%
        map(
            function(ev) {
                if(any(map_lgl(ev$attrs, is.list))) {
                    ev$attrs %<>% map(clean_attr)
                }
                ev
            }
        )

    }

}
