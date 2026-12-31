library(OmnipathR)

test_that('Paths between all combinations of start and end vertices', {

    graph <- igraph::graph_from_literal(A -+ B -+ C, A -+ C, D -+ C, B -+ E)

    paths <- expect_no_warning(find_all_paths(
        graph,
        start = c('A', 'D'),
        end = c('C', 'E'),
        attr = 'name',
        progress = FALSE
    ))

    expect_identical(
        paths,
        list(
            c('A', 'B', 'C'),
            c('A', 'C'),
            c('D', 'C'),
            c('A', 'B', 'E')
        )
    )

})
