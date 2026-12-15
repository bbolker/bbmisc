## Query design and count fetchers for glmm_litsearch.qmd
## Sources: OpenAlex (title/abstract, full text), Europe PMC (abstract, full text),
## GitHub code search (R files).

library(tidyverse)
library(httr2)

## ---- query design ----

glmm_term <- '("mixed model" OR "mixed-effects" OR "mixed effects" OR GLMM OR "random effect")'

## literature terms for each response family
families <- tribble(
    ~family,            ~lit_term,
    "logistic",         '(logistic OR Bernoulli OR "binary response")',
    "binomial (N>1)",   '((binomial NOT "negative binomial") AND (proportion OR "out of" OR "number of successes"))',
    "Poisson",          'Poisson',
    "negative binomial", '"negative binomial"',
    "Gamma",            '("Gamma distribution" OR "Gamma GLMM" OR "Gamma mixed" OR "Gamma regression" OR "Gamma family")',
    "Tweedie",          'Tweedie',
    "inverse Gaussian", '"inverse Gaussian"'
) |>
    mutate(family = factor(family, levels = family))

## stricter terms for the rarer families: the family name must appear in a phrase that
## ties it to a model ("Gamma GLMM", "inverse Gaussian family", ...), which excludes
## e.g. Gamma diversity, Tweedie's formula, and inverse Gaussian first-passage times
strict_phrases <- function(fam, extra = character()) {
    s <- c(paste(fam, c("GLMM", "mixed", "generalized linear", "generalised linear",
                        "regression", "family", "error", "errors")), extra)
    paste0("(", paste0('"', s, '"', collapse = " OR "), ")")
}
strict_families <- tribble(
    ~family,                     ~lit_term,
    "Gamma (strict)",            strict_phrases("Gamma", "family = Gamma"),
    "Tweedie (strict)",          strict_phrases("Tweedie", c("Tweedie distribution",
                                                             "Tweedie distributed")),
    "inverse Gaussian (strict)", strict_phrases("inverse Gaussian",
                                                "family = inverse.gaussian")
)
family_levels <- c(levels(families$family), strict_families$family)
is_strict <- function(family) grepl("(strict)", family, fixed = TRUE)

software_terms <- c(any = NA, lme4 = "(lme4 OR glmer)", glmmTMB = "glmmTMB")

lit_query <- function(lit_term, software) {
    sw <- software_terms[software]
    q <- paste(glmm_term, "AND", lit_term)
    ifelse(is.na(sw), q, paste(q, "AND", sw))
}

## GitHub code-search queries (language:R added at fetch time). Each entry is a
## vector of queries whose counts are summed; NA = family not available in that package.
## GitHub's OR handling is unreliable, so alternatives are separate queries.
## Tokens match anywhere in a file (not necessarily in the same model call).
gh_queries <- list(
    logistic            = list(lme4 = "glmer binomial NOT cbind",
                               glmmTMB = "glmmTMB binomial NOT cbind"),
    `binomial (N>1)`    = list(lme4 = "glmer binomial cbind",
                               glmmTMB = "glmmTMB binomial cbind"),
    Poisson             = list(lme4 = "glmer poisson",
                               glmmTMB = "glmmTMB poisson"),
    `negative binomial` = list(lme4 = '"glmer.nb"',
                               glmmTMB = c("glmmTMB nbinom2", "glmmTMB nbinom1")),
    Gamma               = list(lme4 = "glmer Gamma",
                               glmmTMB = "glmmTMB Gamma"),
    Tweedie             = list(lme4 = NA,
                               glmmTMB = "glmmTMB tweedie"),
    `inverse Gaussian`  = list(lme4 = '"inverse.gaussian" glmer',
                               glmmTMB = NA)
)

lit_sources <- c("OpenAlex (title/abstract)", "OpenAlex (full text)",
                 "Europe PMC (abstract)", "Europe PMC (full text)")

make_design <- function() {
    all_fams <- bind_rows(mutate(families, family = as.character(family)),
                          strict_families)
    lit <- crossing(all_fams, software = names(software_terms), source = lit_sources) |>
        mutate(query = lit_query(lit_term, software)) |>
        select(source, family, software, query)
    gh <- imap_dfr(gh_queries, function(x, fam) {
        imap_dfr(x, function(q, sw) {
            tibble(source = "GitHub (R code)", family = fam, software = sw,
                   query = if (all(is.na(q))) NA_character_ else paste(q, collapse = " ; "))
        })
    })
    bind_rows(lit, gh) |>
        mutate(family = factor(family, levels = family_levels),
               software = factor(software, levels = names(software_terms)),
               source = factor(source, levels = c(lit_sources, "GitHub (R code)")))
}

## ---- fetchers ----

## OpenAlex: returns list(count, years); with by_year = TRUE, years is a tibble of counts
## by publication year (group_by costs no more than a plain count query)
openalex_count <- function(query, field = c("title_and_abstract", "fulltext"),
                           by_year = FALSE) {
    field <- match.arg(field)
    req <- request("https://api.openalex.org/works") |>
        req_url_query(filter = sprintf("%s.search:%s", field, query))
    req <- if (by_year) req_url_query(req, group_by = "publication_year")
           else req_url_query(req, per_page = 1)
    key <- Sys.getenv("OPENALEX_API_KEY")
    if (nzchar(key)) req <- req_url_query(req, api_key = key)
    resp <- req |>
        ## 429 is either the per-second limit (>5 boolean operators: 1 query/s without
        ## a key), which a retry fixes, or an exhausted daily budget, which it doesn't
        req_retry(max_tries = 4, backoff = \(i) 2 * i,
                  is_transient = \(r) resp_status(r) %in% c(429, 500, 502, 503)) |>
        req_error(is_error = \(r) FALSE) |>
        req_perform()
    if (resp_status(resp) != 200) {
        stop("OpenAlex HTTP ", resp_status(resp), ": ",
             substr(resp_body_string(resp), 1, 300))
    }
    d <- resp_body_json(resp)
    years <- NULL
    if (by_year) {
        years <- map_dfr(d$group_by, \(g) tibble(year = as.integer(g$key),
                                                  count = g$count))
    }
    list(count = d$meta$count, years = years)
}

## Europe PMC: occasionally returns spuriously low hitCounts under rapid requests,
## so query twice and keep the larger value
epmc_count <- function(query, abstract = FALSE) {
    if (abstract) query <- sprintf("ABSTRACT:(%s)", query)
    get1 <- function() {
        request("https://www.ebi.ac.uk/europepmc/webservices/rest/search") |>
            req_url_query(query = query, format = "json", pageSize = 1) |>
            req_retry(max_tries = 5) |>
            req_perform() |>
            resp_body_json() |>
            pluck("hitCount")
    }
    n1 <- get1()
    Sys.sleep(1)
    n2 <- get1()
    max(n1, n2)
}

## GitHub code search, via the gh CLI (uses its stored authentication).
## The search API allows 10 requests/minute, hence the pause.
github_count <- function(query) {
    qs <- strsplit(query, " ; ", fixed = TRUE)[[1]]
    counts <- map_dbl(qs, function(q) {
        Sys.sleep(7)
        out <- system2("gh", c("api", "-X", "GET", "search/code",
                               "-f", shQuote(paste0("q=", q, " language:R")),
                               "-q", ".total_count"),
                       stdout = TRUE, stderr = TRUE)
        n <- suppressWarnings(as.numeric(out[1]))
        if (is.na(n)) stop("GitHub search failed: ", paste(out, collapse = " "))
        n
    })
    sum(counts)
}

## ---- driver ----

## Query every design row that isn't already in the cache, appending results as it
## goes, so an interrupted run (e.g. OpenAlex daily budget exhausted) resumes where
## it stopped. Year counts for OpenAlex queries go to years_file.
update_counts <- function(counts_file, years_file, refresh = FALSE) {
    design <- make_design()
    key_cols <- c("source", "family", "software")
    if (refresh) unlink(c(counts_file, years_file))
    cache <- if (file.exists(counts_file)) read_csv(counts_file, show_col_types = FALSE)
             else tibble(source = character(), family = character(),
                         software = character(), query = character(),
                         count = numeric(), date = as.Date(character()))
    todo <- design |>
        mutate(across(all_of(key_cols), as.character)) |>
        anti_join(cache, by = key_cols)
    if (nrow(todo) == 0) return(invisible(NULL))
    message(nrow(todo), " queries to run")
    failed_sources <- character()
    for (i in seq_len(nrow(todo))) {
        r <- todo[i, ]
        if (r$source %in% failed_sources) next
        years <- NULL
        res <- tryCatch({
            if (is.na(r$query)) {
                NA_real_
            } else switch(r$source,
               "OpenAlex (title/abstract)" = {
                   oa <- openalex_count(r$query, "title_and_abstract", by_year = TRUE)
                   years <- oa$years
                   Sys.sleep(1.5)
                   oa$count
               },
               "OpenAlex (full text)" = {
                   oa <- openalex_count(r$query, "fulltext", by_year = TRUE)
                   years <- oa$years
                   Sys.sleep(1.5)
                   oa$count
               },
               "Europe PMC (abstract)" = epmc_count(r$query, abstract = TRUE),
               "Europe PMC (full text)" = epmc_count(r$query, abstract = FALSE),
               "GitHub (R code)" = github_count(r$query))
        }, error = function(e) {
            message("stopping queries for ", r$source, ": ", conditionMessage(e))
            failed_sources <<- c(failed_sources, r$source)
            NULL
        })
        if (is.null(res)) next
        message(sprintf("%-26s %-18s %-8s %s", r$source, r$family, r$software, res))
        write_csv(mutate(r, count = res, date = Sys.Date()), counts_file,
                  append = file.exists(counts_file))
        if (!is.null(years) && nrow(years) > 0) {
            write_csv(mutate(years, source = r$source, family = r$family,
                             software = r$software, date = Sys.Date()) |>
                      relocate(source, family, software),
                      years_file, append = file.exists(years_file))
        }
    }
    invisible(NULL)
}

read_counts <- function(counts_file) {
    d <- make_design()
    read_csv(counts_file, show_col_types = FALSE) |>
        mutate(family = factor(family, levels = levels(d$family)),
               software = factor(software, levels = levels(d$software)),
               source = factor(source, levels = levels(d$source)))
}
